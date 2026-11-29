"""MTF élémentaires. Fréquences en cycles/pixel (Nyquist = 0,5)."""

from __future__ import annotations

import numpy as np
from scipy.optimize import brentq


def motion_mtf(blur_px, freq: float):
    """MTF d'un mouvement linéaire uniforme de longueur ``blur_px`` (pixels) : ``|sinc(d f)|``."""
    return np.abs(np.sinc(np.asarray(blur_px, dtype=float) * freq))


def jitter_mtf(sigma_px, freq: float):
    """MTF d'une gigue gaussienne d'écart-type ``sigma_px`` : exp(-2 π² σ² f²)."""
    sigma = np.asarray(sigma_px, dtype=float)
    return np.exp(-2.0 * (np.pi * sigma * freq) ** 2)


def equivalent_blur(mtf: float, freq: float) -> float:
    """Longueur de filé ``d`` (premier lobe, 0 ≤ d ≤ 1/f) telle que ``|sinc(d f)| = mtf`` (méthode de Brent)."""
    if not 0.0 <= mtf <= 1.0:
        raise ValueError(f"mtf doit être dans [0, 1], reçu {mtf}")
    if mtf >= 1.0:
        return 0.0
    if mtf <= 0.0:
        return 1.0 / freq
    return brentq(lambda d: np.sinc(d * freq) - mtf, 0.0, 1.0 / freq, xtol=1e-12)
