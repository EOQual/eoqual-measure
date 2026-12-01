"""Indicateurs globaux de qualité image branchés sur le bilan (:mod:`eoqual.measure.quality`).

Le bilan ne connaît la MTF qu'à la fréquence d'étude ``f0`` d'une bande. Les
indicateurs (RER, H, GIQE, densité d'information) demandent l'OTF sur toute
la bande : elle est reconstruite par un **modèle** séparable par axe ::

    OTF(f) = pixel(f) · diffraction(f, Q) · exp(-2π² σ_s² f²)     statique
           · sinc(d_eq f)                                      mouvement équivalent
           · exp(-2π² σ_HF² f²)                                gigue HF (exacte)

``σ_s`` est ajusté pour que la partie statique vaille la MTF statique du
bilan à ``f0`` ; ``d_eq`` pour que le produit vaille exactement la MTF
système du bilan (marge incluse) à ``f0``. En 2-D, la diffraction est
radiale et les autres facteurs sont séparables (ACT selon x, ALT selon y).
Choix de modélisation : voir ``docs/technique/bilan-ftm/figure-de-merite.md``, § 9.6.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass

import numpy as np

from .. import quality as qi
from .config import AXES, QualityConfig
from .models import equivalent_blur, jitter_mtf

# Points de quadrature de l'ESF et du RER sur [0, 1/Q] : l'OTF modèle est
# nulle au-delà de la coupure de diffraction, l'intégrale n'est pas tronquée.
N_QUAD = 4001
# Grille de la densité d'information (points par axe sur la bande d'échantillonnage).
N_INFO = 256


@dataclass(frozen=True)
class AxisModel:
    """Paramètres du modèle d'OTF d'un axe."""

    sigma_static_px: float
    blur_equiv_px: float
    sigma_hf_px: float
    clipped: bool  # MTF système > statique × HF à f0 : filé équivalent mis à zéro


def static_sigma(static_mtf: float, f0: float, q: float) -> float:
    """Écart-type (px) de la gaussienne statique telle que pixel · diffraction · gaussienne = ``static_mtf`` à ``f0``."""
    base = float(qi.pixel_otf(f0) * qi.diffraction_otf(f0, q))
    if static_mtf > base * (1.0 + 1e-12):
        raise ValueError(
            f"MTF statique {static_mtf:.4g} supérieure à la limite pixel × diffraction {base:.4g} "
            f"à f = {f0:g} cycle/pixel pour Q = {q:g} : Q incompatible avec la MTF statique"
        )
    return float(np.sqrt(max(np.log(base / static_mtf), 0.0) / (2.0 * np.pi**2 * f0**2)))


def fit_axis(static_mtf: float, system_mtf: float, sigma_hf: float, f0: float, q: float) -> AxisModel:
    """Ajuste le modèle d'un axe sur la MTF statique et la MTF système du bilan à ``f0``."""
    s = static_sigma(static_mtf, f0, q)
    hf = float(jitter_mtf(sigma_hf, f0))
    residual = system_mtf / (static_mtf * hf)
    return AxisModel(s, equivalent_blur(min(float(residual), 1.0), f0), float(sigma_hf), bool(residual > 1.0))


def otf_1d(m: AxisModel, q: float):
    """OTF modèle d'un axe, signée, fonction de la fréquence (cycles/pixel)."""

    def otf(f):
        f = np.asarray(f, dtype=float)
        return (qi.pixel_otf(f) * qi.diffraction_otf(f, q) * jitter_mtf(m.sigma_static_px, f)
                * np.sinc(m.blur_equiv_px * f) * jitter_mtf(m.sigma_hf_px, f))

    return otf


def otf_2d(models: dict[str, AxisModel], q: float):
    """OTF modèle 2-D : diffraction radiale, autres facteurs séparables (x = ACT, y = ALT)."""
    mx, my = models["ACT"], models["ALT"]

    def sep(m, f):
        return qi.pixel_otf(f) * jitter_mtf(m.sigma_static_px, f) * np.sinc(m.blur_equiv_px * f) * jitter_mtf(m.sigma_hf_px, f)

    def otf(fx, fy):
        fx, fy = np.asarray(fx, dtype=float), np.asarray(fy, dtype=float)
        return qi.diffraction_otf(np.hypot(fx, fy), q) * sep(mx, fx) * sep(my, fy)

    return otf


def band_indicators(qc: QualityConfig, band: str, f0: float, snr: float, models: dict[str, AxisModel],
                    system_mtf: dict[str, float], requirements: dict[str, float], info_density: bool) -> dict:
    """Indicateurs d'une bande pour un jeu de modèles d'axe.

    Retourne ``{"axes": {axe: {...}}, "band": {...}}`` : RER, H et ratio aux
    exigences par axe ; NIIRS (GIQE 4 et 5), domaine de validité et densité
    d'information pour la bande.
    """
    q = qc.q[band]
    f_max = 1.0 / q
    kernel = None if qc.mtfc_kernel is None else qi.kernel_otf(qc.mtfc_kernel)
    axes: dict[str, dict] = {}
    for a in AXES:
        otf = otf_1d(models[a], q)
        r = {"rer": qi.rer_from_otf(otf, f_max, N_QUAD)}
        if kernel is not None:
            proc = (lambda o: lambda f: o(f) * kernel(f))(otf)  # noqa: E731
            r["rer_mtfc"] = qi.rer_from_otf(proc, f_max, N_QUAD)
            r["h"] = qi.overshoot_h(proc, f_max, N_QUAD)
        else:
            r["rer_mtfc"] = r["rer"]
            r["h"] = qi.overshoot_h(otf, f_max, N_QUAD)
        if "mtf_min" in requirements and "snr_min" in requirements:
            r["req_ratio"] = float(qi.requirement_ratio(system_mtf[a], snr, requirements["mtf_min"], requirements["snr_min"]))
        axes[a] = r

    out: dict = {}
    if qc.gsd_m:
        gsd = qc.gsd_m[band]
        snr_g = snr * qc.giqe_snr_factor
        rer5 = float(qi.geometric_mean(axes["ACT"]["rer"], axes["ALT"]["rer"]))
        rer4 = float(qi.geometric_mean(axes["ACT"]["rer_mtfc"], axes["ALT"]["rer_mtfc"]))
        h4 = float(qi.geometric_mean(axes["ACT"]["h"], axes["ALT"]["h"]))
        g4 = 1.0 if qc.mtfc_kernel is None else qi.noise_gain(np.outer(qc.mtfc_kernel, qc.mtfc_kernel))
        out["niirs_giqe5"] = float(qi.giqe5(gsd, rer5, snr_g))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            out["niirs_giqe4"] = float(qi.giqe4(gsd, rer4, h4, g4, snr_g))
        out["giqe4_in_domain"] = not qi.giqe4_domain_violations(gsd, rer4, h4, g4, snr_g)
        out["q_in_giqe5_domain"] = 1.0 <= q <= 2.0
    if info_density and qc.scene is not None:
        psd = qi.power_law_scene_psd(*qc.scene)
        # OTF nulle au-delà de 1/Q : les bandes latérales d'ordre > 1/Q + 1/2 sont nulles.
        n_alias = int(np.ceil(1.0 / q + 0.5))
        out["info_density_bits_per_px"] = qi.information_density(otf_2d(models, q), psd, snr, N_INFO, n_alias)
    return {"axes": axes, "band": out}
