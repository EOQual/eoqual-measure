"""Temps d'intégration en fonction du SZA : valeur nominale tabulée, plafonnement et facteur de SNR."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .data import read_table


@dataclass(frozen=True)
class IntegrationTime:
    """Temps d'intégration nominal par bande (ms), interpolé linéairement en SZA, plafonné."""

    sza_deg: np.ndarray
    nominal_ms: dict[str, np.ndarray]
    limit_ms: dict[str, float]

    @classmethod
    def load(cls, path: Path, limits: dict[str, float]) -> "IntegrationTime":
        header, v = read_table(path)
        if header[0] != "sza_deg":
            raise ValueError("table des temps d'intégration : la première colonne doit être sza_deg")
        table = {h: v[:, k] for k, h in enumerate(header) if k}
        missing = set(limits) - set(table)
        if missing:
            raise ValueError(f"table des temps d'intégration : pas de colonne pour les bandes {sorted(missing)}")
        if np.any(np.diff(v[:, 0]) <= 0) or np.any(v[:, 1:] <= 0):
            raise ValueError("table des temps d'intégration : le SZA doit croître et Ti être > 0")
        return cls(v[:, 0], table, dict(limits))

    def _check(self, sza_deg):
        s = np.asarray(sza_deg)
        if np.any(s < self.sza_deg[0]) or np.any(s > self.sza_deg[-1]):
            raise ValueError("SZA hors de la table des temps d'intégration")

    def nominal(self, band: str, sza_deg):
        """Ti demandé par la radiométrie, sans plafonnement."""
        self._check(sza_deg)
        return np.interp(sza_deg, self.sza_deg, self.nominal_ms[band])

    def effective(self, band: str, sza_deg):
        """Ti effectivement utilisé : la valeur nominale plafonnée à la limite de la bande."""
        return np.minimum(self.nominal(band, sza_deg), self.limit_ms[band])

    def snr_factor(self, band: str, sza_deg):
        """Réduction du SNR due au plafonnement : sqrt(Ti_eff / Ti_nominal) (SNR limité par le bruit de photons)."""
        return np.sqrt(self.effective(band, sza_deg) / self.nominal(band, sza_deg))
