"""Sorties tabulaires (CSV / JSON) et résumé console."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np

from .config import AXES

# Grandeurs du tableau de bilan ponctuel, dans l'ordre de lecture, avec leurs libellés.
QUANTITIES = [
    ("ti_nominal_ms", "Ti nominal (ms)"),
    ("ti_eff_ms", "Ti effectif (ms)"),
    ("freq_cy_per_px", "fréquence (cy/px)"),
    ("rpe_px_per_s", "RPE (px/s)"),
    ("blur_rpe_px", "filé RPE (px)"),
    ("blur_lf_px", "filé µvib BF (px)"),
    ("blur_desync_max_px", "filé désynchro max (px)"),
    ("blur_desync_equiv_px", "filé désynchro équivalent (px)"),
    ("hf_sigma_px", "σ µvib HF (px)"),
    ("static_wc", "MTF statique pire cas"),
    ("static_q", "MTF statique quantile"),
    ("static_nonunif_pct", "non-unif. statique (%)"),
    ("dynamic_wc", "MTF dynamique pire cas"),
    ("dynamic_q", "MTF dynamique quantile"),
    ("desync_q", "MTF désynchro seule quantile"),
    ("hf_mtf", "MTF µvib HF"),
    ("system_wc", "MTF système pire cas (sans marge)"),
    ("system_q", "MTF système quantile (sans marge)"),
    ("system_wc_margin", "MTF système pire cas"),
    ("system_q_margin", "MTF système quantile"),
    ("system_nonunif_pct", "non-unif. système (%)"),
    ("snr", "SNR"),
    ("fom_wc", "FoM pire cas"),
    ("fom_q", "FoM quantile"),
]
# Indicateurs globaux (section quality de la configuration), voies quantile et pire cas.
QUALITY_QUANTITIES = [
    (f"{k}_{p}", f"{label} {'quantile' if p == 'q' else 'pire cas'}")
    for k, label in (
        ("otf_sigma_static_px", "OTF : σ statique (px)"),
        ("otf_blur_equiv_px", "OTF : filé équivalent (px)"),
        ("rer", "RER"),
        ("rer_mtfc", "RER rehaussé"),
        ("h", "H (GIQE 4)"),
        ("req_ratio", "ratio aux exigences"),
        ("niirs_giqe5", "NIIRS GIQE 5"),
        ("niirs_giqe4", "NIIRS GIQE 4"),
        ("info_density_bits_per_px", "densité d'information (bit/px)"),
    )
    for p in ("q", "wc")
]


def _present(budget: dict) -> list[tuple[str, str]]:
    """Grandeurs présentes dans le bilan, dans l'ordre de lecture."""
    first = next(iter(next(iter(budget["bands"].values())).values()))
    return [(k, l) for k, l in QUANTITIES + QUALITY_QUANTITIES if k in first]


def _fmt(v) -> str:
    if isinstance(v, (str, bool, np.bool_)):
        return str(v)
    return f"{v:.4g}"


def write_point_budget_csv(budget: dict, path: Path) -> Path:
    """Tableau du bilan ponctuel : une ligne par grandeur, une colonne par (bande, axe)."""
    bands = list(budget["bands"])
    cols = [(b, a) for b in bands for a in AXES]
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["# cas", budget["case"], "domaine", budget["domain"], "scénario", budget["scenario"], "SZA", budget["sza_deg"]])
        w.writerow(["quantité"] + [f"{b}_{a}" for b, a in cols])
        for key, label in _present(budget):
            w.writerow([label] + [budget["bands"][b][a][key] for b, a in cols])
    return path


def write_sweep_csv(sweep: dict, path: Path) -> Path:
    """Balayage en SZA : une ligne par (bande, axe, SZA)."""
    keys = list(next(iter(next(iter(sweep["bands"].values())).values())).keys())
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["band", "axis", "sza_deg"] + keys)
        for b, r in sweep["bands"].items():
            for a in AXES:
                for i, s in enumerate(sweep["sza_deg"]):
                    w.writerow([b, a, s] + [float(r[a][k][i]) for k in keys])
    return path


def write_json(budgets: list[dict], path: Path) -> Path:
    """Bilans ponctuels complets, sans les cartes."""
    def clean(o):
        if isinstance(o, dict):
            return {k: clean(v) for k, v in o.items() if k != "maps"}
        if isinstance(o, (np.floating, np.integer, np.bool_)):
            return o.item()
        return o

    path.write_text(json.dumps([clean(b) for b in budgets], indent=2, ensure_ascii=False), encoding="utf-8")
    return path


def summary(budget: dict) -> str:
    """Résumé texte d'un bilan ponctuel."""
    bands = list(budget["bands"])
    cols = [(b, a) for b in bands for a in AXES]
    head = f"Cas {budget['case']} — domaine {budget['domain']}, scénario {budget['scenario']}, SZA {budget['sza_deg']:g}°"
    rows = _present(budget)
    width = max(len(l) for _, l in rows)
    lines = [head, "-" * len(head), " " * width + "".join(f"{b + ' ' + a:>11}" for b, a in cols)]
    for key, label in rows:
        lines.append(f"{label:<{width}}" + "".join(f"{_fmt(budget['bands'][b][a][key]):>11}" for b, a in cols))
    return "\n".join(lines)
