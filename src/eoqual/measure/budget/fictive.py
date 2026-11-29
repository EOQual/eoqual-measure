"""Jeu de données **fictif** mais réaliste du bilan de MTF.

Rien ici ne vient d'un instrument réel : chaque loi et chaque amplitude est
inventée pour avoir des ordres de grandeur plausibles. Le générateur a une
graine fixe : le jeu est reproductible à l'identique. Il sert aux tests, aux
exemples et aux figures de la documentation.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import numpy as np

HEADER = "# FICTIVE DATA - eoqual.measure.budget.write_fictive_dataset - no real instrument value\n"
BANDS = ("B1", "B2", "B3", "B4")
SEED = 20261125
EXAMPLE_CONFIG = Path(__file__).resolve().parent / "config_exemple.jsonc"


def _static_maps(out: Path, rng: np.random.Generator) -> None:
    """Cartes de MTF statique [ligne, colonne], sur une grille volontairement différente de celle de la désynchronisation."""
    n_lines, n_cols = 15, 21
    y, x = np.meshgrid(np.linspace(-1, 1, n_lines), np.linspace(-1, 1, n_cols), indexing="ij")
    rho2 = (x**2 + y**2) / 2.0  # 0 au centre, 1 aux coins
    theta = np.arctan2(y, x)
    level = {"B1": 0.27, "B2": 0.30, "B3": 0.32, "B4": 0.29}  # MTF au centre du champ, fréquence d'étude
    d = out / "static_mtf"
    d.mkdir(parents=True, exist_ok=True)
    for b in BANDS:
        for axis, sign in (("ACT", 1.0), ("ALT", -1.0)):
            m = level[b] * (1 - 0.16 * rho2 + sign * 0.03 * rho2 * np.cos(2 * theta))
            m *= 1 + 0.004 * rng.standard_normal(m.shape)
            np.savetxt(d / f"{b}_{axis}.csv", m, delimiter=",", fmt="%.5f",
                       header=HEADER.strip("# \n") + f"\nstatic MTF band {b} axis {axis}: rows = lines (ALT, readout order), columns = ACT")


def _desync(out: Path) -> None:
    """Vitesse résiduelle de l'image (px/ms) sur une grille d'attitude grossière, par latitude et point de champ."""
    pitch = np.arange(-35.0, 35.1, 5.0)
    roll = np.arange(-35.0, 35.1, 5.0)
    lat = np.array([-50.0, -25.0, 0.0, 25.0, 50.0])
    n = 13
    L, P, R, W, U = np.meshgrid(np.radians(lat), np.radians(pitch), np.radians(roll), np.linspace(0, 1, n), np.linspace(0, 1, n), indexing="ij")
    sref = np.sin(np.radians(35.0))
    g = 1 + 0.8 * (np.sin(P) ** 2 + np.sin(R) ** 2) / sref**2  # croît avec le dépointage
    # ACT : terme de type rotation terrestre (cos lat) + rotation de champ (roulis × position de ligne)
    rate_act = 0.0040 * np.cos(L) * g * (1 + 0.5 * (U - 0.5)) + 0.0060 * np.sin(R) / sref * (W - 0.5)
    # ALT : écart altitude/vitesse + courbure de champ + tangage × colonne + petit terme de latitude
    rate_alt = 0.0070 * g * (1 + 0.3 * (2 * U - 1) ** 2) + 0.0050 * np.sin(P) / sref * (U - 0.5) + 0.0015 * np.sin(L)
    np.savez_compressed(out / "desync.npz", pitch_deg=pitch, roll_deg=roll, latitude_deg=lat,
                        rate_act=rate_act.astype(np.float32), rate_alt=rate_alt.astype(np.float32),
                        note=np.array("FICTIVE. rate_* [lat, pitch, roll, line, column] in px/ms; lines = ALT readout order"))


def _snr_table(out: Path) -> None:
    sza = np.arange(0.0, 86.0, 1.0)
    s0 = {"B1": 115.0, "B2": 125.0, "B3": 105.0, "B4": 95.0}
    rows = np.column_stack([sza] + [s0[b] * (0.78 + 0.22 * np.cos(np.radians(sza))) for b in BANDS])
    np.savetxt(out / "snr_vs_sza.csv", rows, delimiter=",", fmt="%.3f", comments="",
               header=HEADER + "# SNR at the nominal (unlimited) integration time\nsza_deg," + ",".join(BANDS))


def _ti_table(out: Path) -> None:
    """Temps d'intégration nominal (saturation) par bande en fonction du SZA, en ms."""
    sza = np.arange(0.0, 86.0, 1.0)
    airmass = 1.0 / np.maximum(np.cos(np.radians(sza)), 0.05)
    t0 = {"B1": 3.4, "B2": 3.1, "B3": 3.7, "B4": 4.2}
    k = {"B1": 0.55, "B2": 0.60, "B3": 0.50, "B4": 0.45}
    rows = np.column_stack([sza] + [t0[b] * (1 + k[b] * (airmass - 1)) for b in BANDS])
    np.savetxt(out / "ti_vs_sza.csv", rows, delimiter=",", fmt="%.4f", comments="",
               header=HEADER + "# nominal integration time (ms) per band\nsza_deg," + ",".join(BANDS))


def _occurrence(out: Path, rng: np.random.Generator) -> None:
    """Nombre d'acquisitions par (SZA, tangage, roulis) : nuage centré au nadir plus deux lobes."""
    sza = np.arange(0.0, 86.0, 5.0)
    pitch = np.arange(-35.0, 35.01, 0.4)
    roll = np.arange(-35.0, 35.01, 0.4)
    P, R = np.meshgrid(pitch, roll, indexing="ij")
    dens = np.exp(-(P**2 + R**2) / (2 * 10.0**2)) + 0.6 * (np.exp(-((P - 18) ** 2 + R**2) / (2 * 4.0**2)) + np.exp(-((P + 18) ** 2 + R**2) / (2 * 4.0**2)))
    dens /= dens.max()
    counts = np.stack([rng.poisson(40 * dens * np.cos(np.radians(s)) ** 0.5) for s in sza]).astype(np.int32)
    np.savez_compressed(out / "occurrence.npz", sza_deg=sza, pitch_deg=pitch, roll_deg=roll, counts=counts,
                        note=np.array("FICTIVE acquisition counts [sza, pitch, roll]"))


def write_fictive_dataset(out_dir: str | Path) -> Path:
    """Écrit le jeu fictif et la configuration d'exemple dans ``out_dir``.

    Retourne le chemin de ``config.jsonc``, copie commentée de
    ``config_exemple.jsonc`` dont les chemins pointent vers les fichiers écrits.
    """
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    _static_maps(out, rng)
    _desync(out)
    _snr_table(out)
    _ti_table(out)
    _occurrence(out, rng)
    cfg = out / "config.jsonc"
    shutil.copyfile(EXAMPLE_CONFIG, cfg)
    return cfg
