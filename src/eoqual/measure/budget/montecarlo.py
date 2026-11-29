"""Simulation Monte-Carlo de la MTF dynamique sur le champ, pour chaque attitude.

Pour chaque tirage k, point de champ (ligne i, colonne j), attitude et
latitude, la longueur de filé selon un axe vaut ::

    d = v(i, j) · Ti                                   désynchronisation
      + R · Ti · sin(2π f_k t_i + φ_k)                 dérive de pointage (RPE)
      + sign(d) · d_BF                                 microvibration basse fréquence

où t_i est l'instant de lecture de la ligne i. Les longueurs sont additionnées
avant le sinc (hypothèse conservative). La MTF vaut ``|sinc(d f)|`` fois la carte
statique. La gigue haute fréquence est un facteur multiplicatif appliqué par
l'appelant.

Les tirages viennent d'un générateur à graine fixée, recréé à chaque appel :
toutes les attitudes, latitudes et temps d'intégration partagent les mêmes
tirages (nombres aléatoires communs), d'où des courbes lisses et des
résultats reproductibles.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .config import AXES
from .data import DesyncData
from .models import motion_mtf
from .stats import lower_quantile, upper_quantile


@dataclass(frozen=True)
class MCSettings:
    """Paramètres du Monte-Carlo."""

    readout_time_ms: float
    perturbation_freq_hz: dict[str, tuple[float, float]]
    n_realisations: int
    seed: int
    conf_field: float
    conf_realisations: float
    conf_latitude: float


@dataclass(frozen=True)
class MCResult:
    """Résultats par axe sur la grille d'attitude grossière ``[tangage, roulis]``.

    q_min   : borne basse du quantile de champ (``conf_field``) de la MTF
    q_mean  : borne basse de la MTF moyenne du champ
    nonunif : borne haute de (max - min) / (2 moyenne) sur le champ
    field   : borne basse par point de champ, forme (tangage, roulis, lignes, colonnes)
    """

    q_min: dict[str, np.ndarray]
    q_mean: dict[str, np.ndarray]
    nonunif: dict[str, np.ndarray]
    field: dict[str, np.ndarray]


def draw_pointing(settings: MCSettings) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Tirages (fréquence, phase) de la dérive de pointage, indépendants par axe."""
    rng = np.random.default_rng(settings.seed)
    out = {}
    for a in AXES:
        lo, hi = settings.perturbation_freq_hz[a]
        f = rng.uniform(lo, hi, settings.n_realisations)
        phi = rng.uniform(0.0, 2.0 * np.pi, settings.n_realisations)
        out[a] = (f, phi)
    return out


def simulate(
    desync: DesyncData,
    settings: MCSettings,
    ti_ms: float,
    freq: float,
    rpe_px_per_s: dict[str, float],
    lf_px: dict[str, float],
    static_maps: dict[str, np.ndarray] | None,
) -> MCResult:
    """MTF dynamique (× statique si ``static_maps``) réduite sur le champ, les tirages et les latitudes."""
    n_lines, n_cols = desync.field_shape
    n_lat, n_p, n_q = desync.rate["ACT"].shape[:3]
    t_ms = np.linspace(0.0, settings.readout_time_ms, n_lines)
    draws = draw_pointing(settings)
    cr, cl = settings.conf_realisations, settings.conf_latitude

    res: dict[str, dict[str, np.ndarray]] = {k: {} for k in ("q_min", "q_mean", "nonunif", "field")}
    for a in AXES:
        f_hz, phi = draws[a]
        # (K, lignes) -> diffusé en (1, K, lignes, 1)
        rpe = rpe_px_per_s[a] * ti_ms * 1e-3 * np.sin(2.0 * np.pi * f_hz[:, None] * t_ms[None, :] * 1e-3 + phi[:, None])
        rpe = rpe[None, :, :, None]
        static = 1.0 if static_maps is None else static_maps[a][None, None]
        q_min = np.empty((n_lat, n_p, n_q))
        q_mean = np.empty_like(q_min)
        nonunif = np.empty_like(q_min)
        field = np.empty((n_lat, n_p, n_q, n_lines, n_cols))
        for li in range(n_lat):
            for pi in range(n_p):
                d = desync.rate[a][li, pi][:, None] * ti_ms + rpe  # (Q, K, lignes, colonnes)
                d = d + np.where(d >= 0.0, lf_px[a], -lf_px[a])
                mtf = motion_mtf(d, freq) * static
                flat = mtf.reshape(n_q, settings.n_realisations, -1)
                f_min = lower_quantile(flat, settings.conf_field, axis=-1)  # (Q, K)
                f_mean = flat.mean(axis=-1)
                f_u = (flat.max(axis=-1) - flat.min(axis=-1)) / (2.0 * f_mean)
                q_min[li, pi] = lower_quantile(f_min, cr, axis=-1)
                q_mean[li, pi] = lower_quantile(f_mean, cr, axis=-1)
                nonunif[li, pi] = upper_quantile(f_u, cr, axis=-1)
                field[li, pi] = lower_quantile(mtf, cr, axis=1)
        res["q_min"][a] = lower_quantile(q_min, cl, axis=0)
        res["q_mean"][a] = lower_quantile(q_mean, cl, axis=0)
        res["nonunif"][a] = upper_quantile(nonunif, cl, axis=0)
        res["field"][a] = lower_quantile(field, cl, axis=0)
    return MCResult(**res)
