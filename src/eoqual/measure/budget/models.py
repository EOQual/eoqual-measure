"""MTF élémentaires. Fréquences en cycles/pixel (Nyquist = 0,5).

Formules de :mod:`eoqual.core.optics.mtf` ; l'ordre des arguments
(paramètre puis fréquence) est celui du moteur de budget.
"""

from __future__ import annotations

import numpy as np
from scipy.optimize import brentq

from eoqual.core.optics import mtf as core_mtf


def motion_mtf(blur_px, freq: float):
    """MTF d'un mouvement linéaire uniforme de longueur ``blur_px`` (pixels) : ``|sinc(d f)|``."""
    return core_mtf.motion_mtf(freq, blur_px)


def jitter_mtf(sigma_px, freq: float):
    """MTF d'une gigue gaussienne d'écart-type ``sigma_px`` : exp(-2 π² σ² f²)."""
    return core_mtf.jitter_mtf(freq, sigma_px)


def equivalent_blur(mtf: float, freq: float) -> float:
    """Longueur de filé ``d`` (premier lobe, 0 ≤ d ≤ 1/f) telle que ``|sinc(d f)| = mtf`` (méthode de Brent)."""
    if not 0.0 <= mtf <= 1.0:
        raise ValueError(f"mtf doit être dans [0, 1], reçu {mtf}")
    if mtf >= 1.0:
        return 0.0
    if mtf <= 0.0:
        return 1.0 / freq
    return brentq(lambda d: np.sinc(d * freq) - mtf, 0.0, 1.0 / freq, xtol=1e-12)
