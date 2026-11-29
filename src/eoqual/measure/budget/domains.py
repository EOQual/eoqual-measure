"""Géométrie d'attitude et domaines d'utilisation.

Les grilles d'attitude sont indexées ``[tangage, roulis]`` (degrés).
"""

from __future__ import annotations

import numpy as np

from .config import Domain


def depointing_deg(pitch_deg, roll_deg):
    """Angle entre la ligne de visée et le nadir : arccos(cos p cos r)."""
    c = np.cos(np.radians(pitch_deg)) * np.cos(np.radians(roll_deg))
    return np.degrees(np.arccos(np.clip(c, -1.0, 1.0)))


def projected_roll_deg(pitch_deg, roll_deg):
    """Roulis vu dans le repère tangué : arctan(tan r / cos p)."""
    return np.degrees(np.arctan2(np.tan(np.radians(roll_deg)), np.cos(np.radians(pitch_deg))))


def domain_mask(domain: Domain, pitch_deg, roll_deg) -> np.ndarray:
    """Masque booléen sur la grille ``meshgrid(pitch, roll, indexing='ij')``."""
    P, R = np.meshgrid(pitch_deg, roll_deg, indexing="ij")
    if domain.type == "cone":
        return depointing_deg(P, R) <= domain.max_depointing_deg
    if domain.type == "disks":
        Rp = projected_roll_deg(P, R)
        mask = np.zeros(P.shape, dtype=bool)
        for pc, rc in domain.centers_deg:
            mask |= (P - pc) ** 2 + (Rp - rc) ** 2 <= domain.radius_deg**2
        if domain.roll_abs_max_deg is not None:
            mask &= np.abs(R) <= domain.roll_abs_max_deg
        return mask
    raise ValueError(f"type de domaine inconnu : {domain.type}")
