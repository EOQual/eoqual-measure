"""Indicateurs globaux de qualité image : FoM, seuils, Q, RER, GIQE 4 et 5, densité d'information.

Voir :mod:`eoqual.measure.quality` pour les conventions (OTF signée,
fréquences en cycles/pixel, SNR).
"""

from __future__ import annotations

import warnings
from typing import Callable

import numpy as np

Otf1D = Callable[[np.ndarray], np.ndarray]
Otf2D = Callable[[np.ndarray, np.ndarray], np.ndarray]

INCH_PER_METRE = 1.0 / 0.0254

# np.trapezoid n'existe qu'à partir de numpy 2.0 (np.trapz avant).
_trapezoid = getattr(np, "trapezoid", None) or np.trapz


# ---------------------------------------------------------------- FoM et seuils
def fom(mtf, snr):
    """Figure de mérite MTF × SNR : SNR d'une modulation de contraste unité."""
    return np.asarray(mtf, dtype=float) * np.asarray(snr, dtype=float)


def requirement_ratio(mtf, snr, mtf_req: float, snr_req: float):
    """``min(MTF / MTF_req, SNR / SNR_req)``.

    Vaut au moins 1 si et seulement si les deux exigences sont tenues :
    aucun terme ne peut compenser l'autre.
    """
    if mtf_req <= 0 or snr_req <= 0:
        raise ValueError("les exigences doivent être > 0")
    return np.minimum(np.asarray(mtf, dtype=float) / mtf_req, np.asarray(snr, dtype=float) / snr_req)


def q_parameter(wavelength_m: float, f_number: float, pitch_m: float) -> float:
    """Q = λ F / p (Fiete, 1999). Q = 2 : coupure optique à Nyquist, pas de repliement."""
    if wavelength_m <= 0 or f_number <= 0 or pitch_m <= 0:
        raise ValueError("longueur d'onde, nombre d'ouverture et pas doivent être > 0")
    return wavelength_m * f_number / pitch_m


# ---------------------------------------------------------------- OTF élémentaires
def pixel_otf(f):
    """OTF d'un pixel carré à facteur de remplissage 1, le long d'un axe : sinc(f) (f en cycles/pixel)."""
    return np.sinc(np.asarray(f, dtype=float))


def diffraction_otf(f, q: float):
    """OTF de diffraction d'une pupille circulaire sans aberration (Goodman, ch. 7).

    ``(2/π)[arccos ν − ν √(1 − ν²)]`` pour ``ν = |f| / f_c ≤ 1``, 0 au-delà, avec
    la coupure f_c = 1/(λF) soit ``1/q`` cycles/pixel pour Q = λF/p.
    ``f`` est la fréquence radiale en cycles/pixel.
    """
    if q <= 0:
        raise ValueError("q doit être > 0")
    nu = np.minimum(np.abs(np.asarray(f, dtype=float)) * q, 1.0)
    return (2.0 / np.pi) * (np.arccos(nu) - nu * np.sqrt(1.0 - nu**2))


# ---------------------------------------------------------------- réponse à un bord
def _freq_grid(f_max: float, n: int) -> np.ndarray:
    if f_max <= 0 or n < 2:
        raise ValueError("f_max doit être > 0 et n ≥ 2")
    return np.linspace(0.0, f_max, n)


def esf_from_otf(x, otf: Otf1D, f_max: float = 8.0, n: int = 200_001):
    """Réponse à un bord (ESF) d'une PSF paire à partir de son OTF, normalisée dans [0, 1].

    ``ESF(x) = 1/2 + 2 x ∫_0^∞ OTF(f) sinc(2 x f) df`` (sinc(u) = sin(πu)/(πu)),
    intégrale de la LSF ``2 ∫_0^∞ OTF(f) cos(2πfx) df``. L'intégrale est
    tronquée à ``f_max`` : l'OTF doit y être négligeable (l'intégration
    pixel seule ne décroît qu'en 1/f, d'où 8 cycles/pixel par défaut).
    """
    f = _freq_grid(f_max, n)
    t = np.asarray(otf(f), dtype=float)
    x = np.atleast_1d(np.asarray(x, dtype=float))
    vals = 0.5 + 2.0 * x * _trapezoid(t[None, :] * np.sinc(2.0 * x[:, None] * f[None, :]), f, axis=1)
    return vals if vals.size > 1 else float(vals[0])


def rer_from_otf(otf: Otf1D, f_max: float = 8.0, n: int = 200_001) -> float:
    """Relative Edge Response ESF(+0,5) − ESF(−0,5) (GIQE).

    Forme close pour une PSF paire : ``RER = 2 ∫_0^∞ OTF(f) sinc(f) df``.
    Même définition que ``eoqual.core.edge.rer``, qui travaille sur une ESF
    mesurée.
    """
    f = _freq_grid(f_max, n)
    return float(2.0 * _trapezoid(np.asarray(otf(f), dtype=float) * np.sinc(f), f))


def overshoot_h(otf: Otf1D, f_max: float = 8.0, n: int = 200_001) -> float:
    """Dépassement H de la GIQE 4 (Leachtenauer et al., 1997).

    La réponse au bord est échantillonnée de 1,0 à 3,0 pixels du bord, par
    pas de 0,25 pixel. Si elle croît de façon monotone sur cet intervalle,
    H est sa valeur à 1,25 pixel ; sinon, son maximum sur l'intervalle.
    """
    x = np.arange(1.0, 3.0 + 1e-9, 0.25)
    e = esf_from_otf(x, otf, f_max, n)
    if np.all(np.diff(e) >= 0.0):
        return float(e[1])
    return float(np.max(e))


def noise_gain(kernel) -> float:
    """Gain en bruit G de la GIQE 4 : racine de la somme des carrés du noyau de rehaussement (1 sans rehaussement)."""
    k = np.asarray(kernel, dtype=float)
    if k.size == 0:
        raise ValueError("noyau vide")
    return float(np.sqrt(np.sum(k**2)))


def kernel_otf(kernel) -> Otf1D:
    """Fonction de transfert d'un noyau 1-D symétrique de longueur impaire, centré sur son coefficient médian."""
    k = np.asarray(kernel, dtype=float)
    if k.ndim != 1 or k.size % 2 == 0 or not np.allclose(k, k[::-1]):
        raise ValueError("le noyau doit être 1-D, de longueur impaire et symétrique")
    offsets = np.arange(k.size) - k.size // 2

    def response(f):
        f = np.asarray(f, dtype=float)
        return np.tensordot(np.cos(2.0 * np.pi * np.multiply.outer(f, offsets)), k, axes=([-1], [0]))

    return response


def geometric_mean(a, b):
    """Moyenne géométrique des valeurs des deux axes (GSD, RER et H dans la GIQE)."""
    return np.sqrt(np.asarray(a, dtype=float) * np.asarray(b, dtype=float))


# ---------------------------------------------------------------- GIQE
# Domaine des données de régression de la GIQE 4 (Leachtenauer et al., 1997, tableau 3).
GIQE4_DOMAIN = {"gsd_in": (3.0, 80.0), "rer": (0.2, 1.3), "h": (0.9, 1.9), "g": (1.0, 19.0), "snr": (2.0, 130.0)}
# Coefficients de la GIQE 5, GSD en pouces (Han et al., 2018, tableau 5).
GIQE5_COEFFS = (9.57, -3.32, 3.32, -1.9, -2.0, -1.8)


def giqe4_domain_violations(gsd_m: float, rer: float, h: float, g: float, snr: float) -> list[str]:
    """Grandeurs hors du domaine des données de régression de la GIQE 4 (liste vide si toutes y sont)."""
    values = {"gsd_in": gsd_m * INCH_PER_METRE, "rer": rer, "h": h, "g": g, "snr": snr}
    return [f"{k}={v:.3g} hors de [{GIQE4_DOMAIN[k][0]}, {GIQE4_DOMAIN[k][1]}]" for k, v in values.items()
            if not GIQE4_DOMAIN[k][0] <= v <= GIQE4_DOMAIN[k][1]]


def giqe4(gsd_m: float, rer: float, h: float, g: float, snr: float, g_coeff: float = 0.344) -> float:
    """NIIRS prédit par la GIQE 4 (Leachtenauer et al., 1997).

    ``NIIRS = 10,251 − a log10 GSD + b log10 RER − 0,656 H − 0,344 G/SNR``,
    GSD en pouces, (a, b) = (3,32 ; 1,559) si RER ≥ 0,9, sinon (3,16 ; 2,817).
    ``gsd_m`` (mètres), ``rer`` et ``h`` sont les moyennes géométriques des
    deux axes ; RER et H décrivent l'image rehaussée, G le gain en bruit du
    rehaussement. Une partie de la littérature ultérieure cite 0,334 pour le
    coefficient de G/SNR (``g_coeff``). Avertit hors du domaine de régression.
    """
    if gsd_m <= 0 or rer <= 0 or snr <= 0:
        raise ValueError("gsd, rer et snr doivent être > 0")
    gsd_in = gsd_m * INCH_PER_METRE
    out = giqe4_domain_violations(gsd_m, rer, h, g, snr)
    if out:
        warnings.warn("GIQE 4 hors de son domaine de régression : " + " ; ".join(out), stacklevel=2)
    a, b = (3.32, 1.559) if rer >= 0.9 else (3.16, 2.817)
    return 10.251 - a * np.log10(gsd_in) + b * np.log10(rer) - 0.656 * h - g_coeff * g / snr


def giqe5(gsd_m: float, rer: float, snr: float) -> float:
    """NIIRS prédit par la GIQE 5 (Harrington et al., 2015).

    ``NIIRS = A0 + A1 log10 GSD + A2 [1 − exp(A3/SNR)] log10 RER
    + A4 (log10 RER)^4 + A5/SNR``, coefficients ``GIQE5_COEFFS`` avec le GSD
    en pouces (A0 = 4,274 avec le GSD en mètres). ``gsd_m`` en mètres. RER
    est la réponse au bord non rehaussée ; la GIQE 5 suppose 1 ≤ Q ≤ 2 et
    aucun rehaussement générique.
    """
    if gsd_m <= 0 or rer <= 0 or snr <= 0:
        raise ValueError("gsd, rer et snr doivent être > 0")
    a0, a1, a2, a3, a4, a5 = GIQE5_COEFFS
    lr = np.log10(rer)
    return (a0 + a1 * np.log10(gsd_m * INCH_PER_METRE) + a2 * (1.0 - np.exp(a3 / snr)) * lr
            + a4 * lr**4 + a5 / snr)


# ---------------------------------------------------------------- densité d'information
def power_law_scene_psd(variance: float, rho0: float, exponent: float) -> Otf2D:
    """Spectre de scène isotrope ``C / (1 + (ρ/ρ0)²)^(exponent/2)``.

    Normalisé pour que son intégrale sur tout le plan vaille ``variance``
    (variance de contraste de la scène rapportée au carré de la moyenne) :
    ``C = variance (exponent/2 − 1) / (π ρ0²)``, exponent > 2. C'est un choix
    de modélisation laissé à l'utilisateur, non une forme reprise d'une
    référence.
    """
    if variance <= 0 or rho0 <= 0 or exponent <= 2:
        raise ValueError("variance > 0, rho0 > 0 et exponent > 2 requis")
    c = variance * (exponent / 2.0 - 1.0) / (np.pi * rho0**2)

    def psd(fx, fy):
        rho2 = np.asarray(fx, dtype=float) ** 2 + np.asarray(fy, dtype=float) ** 2
        return c / (1.0 + rho2 / rho0**2) ** (exponent / 2.0)

    return psd


def information_density(otf: Otf2D, scene_psd: Otf2D, snr: float, n: int = 256, n_alias: int = 3) -> float:
    """Densité d'information de Shannon de l'image échantillonnée, en bits/pixel.

    ``h = 1/2 ∫∫_B log2(1 + Φ_L τ² / (Σ_{(m,n)≠0} Φ_L τ²|_(f−(m,n)) + Φ_N))``
    sur la bande d'échantillonnage B = [−1/2, 1/2]² (aire 1, un échantillon
    réel par pixel). Le dénominateur contient les bandes latérales repliées
    (Huck et al.) et un bruit blanc de variance 1/SNR² (signal moyen normalisé
    à 1), soit ``Φ_N = 1/SNR²``. ``n_alias`` bandes latérales sont sommées
    dans chaque direction : le produit Φ_L τ² doit être négligeable au-delà
    de ``n_alias + 1/2``.
    """
    if snr <= 0 or n < 2 or n_alias < 0:
        raise ValueError("snr > 0, n ≥ 2 et n_alias ≥ 0 requis")
    f = (np.arange(n) + 0.5) / n - 0.5
    fx, fy = np.meshgrid(f, f, indexing="ij")

    def spectrum(ux, uy):
        return np.asarray(scene_psd(ux, uy), dtype=float) * np.asarray(otf(ux, uy), dtype=float) ** 2

    signal = spectrum(fx, fy)
    alias = np.zeros_like(signal)
    for m in range(-n_alias, n_alias + 1):
        for k in range(-n_alias, n_alias + 1):
            if m or k:
                alias += spectrum(fx - m, fy - k)
    noise = 1.0 / snr**2
    return float(0.5 * np.mean(np.log2(1.0 + signal / (alias + noise))))
