"""
eoqual.measure.quality — Indicateurs globaux de qualité image combinant netteté et bruit.

Ce sont des **modèles** calculés à partir de grandeurs physiques (OTF, GSD,
SNR), pas des mesures sur image : figure de mérite MTF × SNR et seuils
séparés, paramètre Q = λF/p, OTF de pixel et de diffraction, réponse à un bord et RER à partir de l'OTF,
termes H et G et NIIRS prédit par la GIQE 4 et la GIQE 5, densité
d'information de Shannon avec repliement. Les grandeurs d'entrée peuvent
venir des mesures du paquet (RER de :mod:`eoqual.measure.mtf`, SNR de
:mod:`eoqual.measure.noise`) ou du bilan :mod:`eoqual.measure.budget`.

Méthodes, sources et limites : ``docs/technique/bilan-ftm/figure-de-merite.md``.

Conventions
-----------
- Fréquences spatiales en cycles/pixel (Nyquist = 0,5), distances en pixels.
- Une OTF est un appelable ``otf(f)`` (1-D) ou ``otf(fx, fy)`` (2-D) qui
  renvoie la fonction de transfert réelle **signée** d'une PSF paire,
  normalisée à ``otf(0) = 1``. Le signe compte (lobes négatifs d'un filé) :
  passer l'OTF et non son module quand elle est connue.
- Le SNR est le rapport signal moyen / écart-type du bruit à la luminance
  de référence.
"""

from .indicators import (
    GIQE4_DOMAIN,
    GIQE5_COEFFS,
    INCH_PER_METRE,
    diffraction_otf,
    esf_from_otf,
    fom,
    geometric_mean,
    giqe4,
    giqe4_domain_violations,
    giqe5,
    information_density,
    kernel_otf,
    noise_gain,
    overshoot_h,
    pixel_otf,
    power_law_scene_psd,
    q_parameter,
    requirement_ratio,
    rer_from_otf,
)

__all__ = [
    "GIQE4_DOMAIN",
    "GIQE5_COEFFS",
    "INCH_PER_METRE",
    "diffraction_otf",
    "esf_from_otf",
    "fom",
    "geometric_mean",
    "giqe4",
    "giqe4_domain_violations",
    "giqe5",
    "information_density",
    "kernel_otf",
    "noise_gain",
    "overshoot_h",
    "pixel_otf",
    "power_law_scene_psd",
    "q_parameter",
    "requirement_ratio",
    "rer_from_otf",
]
