"""Statistiques de confiance.

Toutes les statistiques de MTF sont des bornes **basses** de confiance : la
valeur ``v`` telle qu'au moins une fraction ``conf`` des échantillons soit
≥ ``v``. Elles reposent sur les rangs (statistiques d'ordre empiriques) et
ne dépendent donc pas du niveau absolu des valeurs.
"""

from __future__ import annotations

import numpy as np


def _quantile(x: np.ndarray, q: float, axis):
    f = np.nanquantile if np.isnan(x).any() else np.quantile
    return f(x, q, axis=axis, method="inverted_cdf")


def _check_conf(conf: float) -> None:
    if not 0.0 < conf <= 1.0:
        raise ValueError(f"conf doit être dans ]0, 1], reçu {conf}")


def lower_quantile(x, conf: float, axis=None):
    """Plus grand ``v`` tel qu'au moins ``conf`` des échantillons soient ≥ ``v``.

    ``conf = 1`` donne le minimum. Les NaN sont ignorés.
    """
    _check_conf(conf)
    x = np.asarray(x, dtype=float)
    return -_quantile(-x, conf, axis)


def upper_quantile(x, conf: float, axis=None):
    """Plus petit ``v`` tel qu'au moins ``conf`` des échantillons soient ≤ ``v``."""
    _check_conf(conf)
    x = np.asarray(x, dtype=float)
    return _quantile(x, conf, axis)


def weighted_lower_quantile(x, weights, conf: float) -> float:
    """Version pondérée (1-D) de :func:`lower_quantile`.

    Chaque échantillon compte ``weights[i]`` fois ; avec des poids unité, le
    résultat est identique à :func:`lower_quantile`.
    """
    _check_conf(conf)
    x = np.asarray(x, dtype=float).ravel()
    w = np.asarray(weights, dtype=float).ravel()
    keep = np.isfinite(x) & (w > 0)
    x, w = x[keep], w[keep]
    if x.size == 0:
        return float("nan")
    order = np.argsort(-x, kind="stable")  # décroissant
    cum = np.cumsum(w[order])
    k = np.searchsorted(cum, conf * cum[-1] * (1 - 1e-12), side="left")
    return float(x[order][min(k, x.size - 1)])
