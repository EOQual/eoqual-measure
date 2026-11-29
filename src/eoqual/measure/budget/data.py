"""Lecture des données d'entrée.

Convention de champ, partout : une carte de champ est indexée
``[ligne, colonne]``. Les lignes suivent la direction le long de la trace
(ALT) et l'ordre de lecture de la matrice ; les colonnes suivent la
direction perpendiculaire à la trace (ACT). Les coordonnées de champ
normalisées vont de 0 à 1 sur les deux axes.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.interpolate import RegularGridInterpolator

from .config import AXES, Config
from .stats import lower_quantile


def read_table(path: Path) -> tuple[list[str], np.ndarray]:
    """CSV avec lignes de commentaire '#' et une ligne d'en-tête."""
    lines = [ln for ln in Path(path).read_text(encoding="utf-8").splitlines() if ln.strip() and not ln.lstrip().startswith("#")]
    header = [h.strip() for h in lines[0].split(",")]
    values = np.array([[float(v) for v in ln.split(",")] for ln in lines[1:]])
    return header, values


def read_map(path: Path) -> np.ndarray:
    """Matrice CSV avec lignes de commentaire '#' et sans en-tête."""
    return np.loadtxt(path, delimiter=",", comments="#", ndmin=2)


def resample_field(field: np.ndarray, n_lines: int, n_cols: int) -> np.ndarray:
    """Rééchantillonnage bilinéaire d'une carte de champ sur une grille normalisée uniforme."""
    src = RegularGridInterpolator(
        (np.linspace(0, 1, field.shape[0]), np.linspace(0, 1, field.shape[1])), field, method="linear"
    )
    L, C = np.meshgrid(np.linspace(0, 1, n_lines), np.linspace(0, 1, n_cols), indexing="ij")
    return src(np.stack([L, C], axis=-1))


@dataclass(frozen=True)
class DesyncData:
    """Vitesse résiduelle de l'image sur le détecteur (px/ms).

    ``rate[axe]`` a la forme (n_latitude, n_tangage, n_roulis, n_lignes, n_colonnes).
    """

    pitch_deg: np.ndarray
    roll_deg: np.ndarray
    latitude_deg: np.ndarray
    rate: dict[str, np.ndarray]

    @property
    def field_shape(self) -> tuple[int, int]:
        return self.rate["ACT"].shape[-2:]

    @classmethod
    def load(cls, path: Path) -> "DesyncData":
        with np.load(path) as z:
            rate = {"ACT": z["rate_act"].astype(float), "ALT": z["rate_alt"].astype(float)}
            d = cls(z["pitch_deg"].astype(float), z["roll_deg"].astype(float), z["latitude_deg"].astype(float), rate)
        expected = (d.latitude_deg.size, d.pitch_deg.size, d.roll_deg.size)
        for a in AXES:
            if d.rate[a].shape[:3] != expected or d.rate[a].ndim != 5:
                raise ValueError(f"désynchronisation rate_{a.lower()} de forme {d.rate[a].shape}, attendu {expected} + (lignes, colonnes)")
            if not np.all(np.isfinite(d.rate[a])):
                raise ValueError("les vitesses de désynchronisation contiennent des valeurs non finies")
        return d


@dataclass(frozen=True)
class StaticMTF:
    """MTF statique (optique + détecteur) par axe, sur la grille de champ de la désynchronisation."""

    maps: dict[str, np.ndarray]

    def worst(self, axis: str) -> float:
        return float(self.maps[axis].min())

    def quantile(self, axis: str, conf: float) -> float:
        return float(lower_quantile(self.maps[axis], conf))

    def non_uniformity(self, axis: str) -> float:
        m = self.maps[axis]
        return float((m.max() - m.min()) / (2.0 * m.mean()))


def load_static(cfg: Config, band: str, field_shape: tuple[int, int]) -> StaticMTF:
    """Lit, recale sur le minimum de référence, puis applique les facteurs de dégradation.

    Le recalage conserve la forme de champ de la carte simulée et impose sa
    pire valeur ; les facteurs de dégradation sont appliqués ensuite pour ne
    pas être annulés par le recalage.
    """
    b = cfg.bands[band]
    maps = {}
    for a in AXES:
        m = read_map(cfg.paths["static_mtf_dir"] / f"{band}_{a}.csv")
        if np.any(m <= 0) or np.any(m > 1):
            raise ValueError(f"MTF statique {band}_{a} hors de ]0, 1]")
        m = resample_field(m, *field_shape)
        if b.static_reference_min is not None:
            m = m * b.static_reference_min[a] / m.min()
        maps[a] = m * b.degradation[a]
    return StaticMTF(maps)


@dataclass(frozen=True)
class SnrTable:
    """SNR par bande en fonction du SZA, au temps d'intégration nominal."""

    sza_deg: np.ndarray
    snr: dict[str, np.ndarray]

    @classmethod
    def load(cls, path: Path) -> "SnrTable":
        header, v = read_table(path)
        if header[0] != "sza_deg":
            raise ValueError("table de SNR : la première colonne doit être sza_deg")
        return cls(v[:, 0], {h: v[:, k] for k, h in enumerate(header) if k})

    def __call__(self, band: str, sza_deg):
        if np.any(np.asarray(sza_deg) < self.sza_deg[0]) or np.any(np.asarray(sza_deg) > self.sza_deg[-1]):
            raise ValueError("SZA hors de la table de SNR")
        return np.interp(sza_deg, self.sza_deg, self.snr[band])


@dataclass(frozen=True)
class Occurrence:
    """Nombre d'acquisitions par cellule (SZA, tangage, roulis)."""

    sza_deg: np.ndarray
    pitch_deg: np.ndarray
    roll_deg: np.ndarray
    counts: np.ndarray

    @classmethod
    def load(cls, path: Path) -> "Occurrence":
        with np.load(path) as z:
            return cls(z["sza_deg"].astype(float), z["pitch_deg"].astype(float), z["roll_deg"].astype(float), z["counts"].astype(float))

    def weights(self, sza_deg: float, pitch_deg: np.ndarray, roll_deg: np.ndarray) -> np.ndarray:
        """Poids sur la grille demandée (ligne de SZA la plus proche, cellule d'attitude la plus proche)."""
        k = int(np.argmin(np.abs(self.sza_deg - sza_deg)))
        interp = RegularGridInterpolator(
            (self.pitch_deg, self.roll_deg), self.counts[k], method="nearest", bounds_error=False, fill_value=0.0
        )
        P, R = np.meshgrid(pitch_deg, roll_deg, indexing="ij")
        return interp(np.stack([P, R], axis=-1))
