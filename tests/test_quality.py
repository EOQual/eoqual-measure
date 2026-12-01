"""Indicateurs globaux de qualité (eoqual.measure.quality) : formes closes et bornes exactes.

Ces fonctions sont déterministes : les tolérances sont des erreurs de
quadrature ou d'arrondi, justifiées au cas par cas.
"""

import math
import warnings

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import erf
from scipy.stats import norm

from eoqual.measure import quality as q


def gauss_otf(sigma):
    return lambda f: np.exp(-2.0 * (np.pi * sigma * np.asarray(f)) ** 2)


def gauss2(sigma):
    return lambda fx, fy: np.exp(-2.0 * np.pi**2 * sigma**2 * (np.asarray(fx) ** 2 + np.asarray(fy) ** 2))


# Quadrature de esf_from_otf / rer_from_otf (pas 4e-5, f_max = 8) sur une FTO
# gaussienne σ ≥ 0,45 : troncature exp(-2π²σ²·64) < 1e-100, erreur des
# trapèzes O(h²) < 1e-9. 1e-6 laisse une marge de trois ordres de grandeur.
QUAD = 1e-6


# ------------------------------------------------------------------ FoM, seuils, Q
def test_fom_and_requirement_ratio():
    assert q.fom(0.1, 100.0) == pytest.approx(10.0)
    # même FoM, une exigence manquée -> ratio < 1
    assert q.fom(0.05, 200.0) == pytest.approx(10.0)
    assert q.requirement_ratio(0.05, 200.0, 0.07, 90.0) == pytest.approx(0.05 / 0.07)
    assert q.requirement_ratio(0.10, 100.0, 0.07, 90.0) >= 1.0
    with pytest.raises(ValueError):
        q.requirement_ratio(0.1, 100.0, 0.0, 90.0)


def test_q_parameter():
    assert q.q_parameter(0.5e-6, 20.0, 5e-6) == pytest.approx(2.0)


# ------------------------------------------------------------------ réponse à un bord
def test_esf_gaussian_matches_normal_cdf():
    sigma = 0.6
    x = np.array([-1.0, -0.3, 0.0, 0.4, 1.5])
    np.testing.assert_allclose(q.esf_from_otf(x, gauss_otf(sigma)), norm.cdf(x / sigma), atol=QUAD)


def test_rer_gaussian_closed_form():
    sigma = 0.6
    assert q.rer_from_otf(gauss_otf(sigma)) == pytest.approx(erf(0.5 / (sigma * math.sqrt(2.0))), abs=QUAD)


def test_rer_pixel_box_is_one():
    """Intégration pixel seule (porte de largeur 1) : ESF(±0,5) = 0 et 1.

    La FTO sinc ne décroît qu'en 1/f : la troncature à F = 200 laisse
    |2 ∫_F^∞ sinc(f)² df| ≤ 2/(π² F) = 1,0e-3 ; tolérance 2e-3.
    """
    assert q.rer_from_otf(np.sinc, f_max=200.0, n=2_000_001) == pytest.approx(1.0, abs=2e-3)


def test_rer_consistent_with_esf():
    otf = gauss_otf(0.45)
    e = q.esf_from_otf(np.array([-0.5, 0.5]), otf)
    assert q.rer_from_otf(otf) == pytest.approx(e[1] - e[0], abs=1e-12)  # même quadrature


def test_overshoot_monotonic_and_sharpened():
    otf = gauss_otf(0.5)
    assert q.overshoot_h(otf) == pytest.approx(norm.cdf(1.25 / 0.5), abs=QUAD)
    kernel = [-0.3, 1.6, -0.3]
    k = q.kernel_otf(kernel)
    assert q.overshoot_h(lambda f: otf(f) * k(f)) > 1.0
    assert q.noise_gain(kernel) == pytest.approx(math.sqrt(0.09 + 2.56 + 0.09))
    assert q.noise_gain([1.0]) == 1.0


def test_kernel_otf():
    k = q.kernel_otf([0.25, 0.5, 0.25])
    assert k(0.0) == pytest.approx(1.0)
    assert k(0.5) == pytest.approx(0.0, abs=1e-12)
    with pytest.raises(ValueError):
        q.kernel_otf([0.2, 0.8])


# ------------------------------------------------------------------ GIQE
def test_giqe4_formula_and_branches():
    gsd_m = 20.0 / q.INCH_PER_METRE  # 20 pouces
    expected = 10.251 - 3.32 * math.log10(20.0) + 1.559 * math.log10(0.95) - 0.656 * 1.0 - 0.344 * 1.0 / 50.0
    assert q.giqe4(gsd_m, 0.95, 1.0, 1.0, 50.0) == pytest.approx(expected, rel=1e-14)
    expected_low = 10.251 - 3.16 * math.log10(20.0) + 2.817 * math.log10(0.5) - 0.656 * 1.0 - 0.344 * 1.0 / 50.0
    assert q.giqe4(gsd_m, 0.5, 1.0, 1.0, 50.0) == pytest.approx(expected_low, rel=1e-14)


def test_giqe4_sharpness_penalty_independent_of_snr():
    d = [q.giqe4(0.5, 0.5, 1.0, 1.0, s) - q.giqe4(0.5, 0.8, 1.0, 1.0, s) for s in (5.0, 50.0, 120.0)]
    np.testing.assert_allclose(d, d[0], rtol=1e-12)


def test_giqe4_warns_outside_domain():
    with pytest.warns(UserWarning, match="GIQE 4"):
        q.giqe4(5.0, 0.9, 1.0, 1.0, 50.0)  # 5 m = 197 pouces > 80 pouces
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        q.giqe4(0.5, 0.9, 1.0, 1.0, 50.0)


def test_giqe5_metre_constant():
    """A0 = 9,57 avec le GSD en pouces correspond à A0 = 4,274 avec le GSD en mètres (arrondi à 1e-3)."""
    a0_m = 9.57 - 3.32 * math.log10(q.INCH_PER_METRE)
    assert a0_m == pytest.approx(4.274, abs=5e-4)
    assert q.giqe5(1.0, 1.0, 1e12) == pytest.approx(a0_m, abs=1e-9)


def test_giqe5_rer_penalty_decreases_with_snr():
    """Valeurs citées dans la documentation (arrondies à 0,01) : RER 0,9 -> 0,3 coûte 0,65 NIIRS à SNR 5, 0,18 à SNR 100."""
    def cost(snr):
        return q.giqe5(0.5, 0.9, snr) - q.giqe5(0.5, 0.3, snr)

    assert cost(5.0) == pytest.approx(0.65, abs=0.005)
    assert cost(100.0) == pytest.approx(0.18, abs=0.005)
    assert cost(5.0) > cost(20.0) > cost(100.0) > 0.0


# ------------------------------------------------------------------ densité d'information
def test_information_density_white_band_limited():
    """Scène blanche, FTO idéale limitée à la bande, pas de repliement : h = ½ log2(1 + s SNR²)."""
    s, snr = 0.01, 50.0

    def otf(fx, fy):
        return ((np.abs(fx) <= 0.5) & (np.abs(fy) <= 0.5)).astype(float)

    def psd(fx, fy):
        return np.full(np.broadcast(fx, fy).shape, s)

    h = q.information_density(otf, psd, snr, n=64, n_alias=2)
    assert h == pytest.approx(0.5 * math.log2(1.0 + s * snr**2), rel=1e-12)


def test_information_density_aliasing_and_snr():
    """Bornes exactes : le repliement réduit h ; doubler le SNR augmente h d'au plus 1 bit/pixel.

    ½ log2(1 + S/(A + N/4)) − ½ log2(1 + S/(A + N)) ≤ ½ log2(4) = 1 pour
    tout S, A ≥ 0, N > 0.
    """
    psd = q.power_law_scene_psd(variance=0.04, rho0=0.05, exponent=3.0)
    sharp = gauss2(0.3)
    h_sharp = q.information_density(sharp, psd, 100.0)
    assert q.information_density(sharp, psd, 100.0, n_alias=0) > h_sharp
    h1, h2, h3 = (q.information_density(sharp, psd, s) for s in (25.0, 50.0, 100.0))
    assert h1 < h2 < h3
    assert h2 - h1 <= 1.0 and h3 - h2 <= 1.0


def test_power_law_psd_normalisation():
    """Intégrale radiale ∫ Φ(ρ) 2πρ dρ = variance (quad, erreur estimée < 1e-9)."""
    psd = q.power_law_scene_psd(variance=0.04, rho0=0.05, exponent=4.0)
    total, err = quad(lambda r: psd(r, 0.0) * 2.0 * np.pi * r, 0.0, np.inf, epsabs=1e-12)
    assert err < 1e-9
    assert total == pytest.approx(0.04, abs=1e-9)
    with pytest.raises(ValueError):
        q.power_law_scene_psd(0.04, 0.05, 2.0)


# ------------------------------------------------------------------ OTF élémentaires
def test_diffraction_otf_matches_pupil_autocorrelation():
    """L'OTF incohérente est l'autocorrélation normalisée de la pupille (Goodman, ch. 7).

    Disque de rayon R = 200 px : la pixellisation du bord change l'aire de
    recouvrement d'au plus ~ périmètre × 1 px, soit une erreur relative
    ≤ 4/(πR) = 6,4e-3, prise comme tolérance.
    """
    R, N = 200, 1024
    y, x = np.mgrid[-N // 2:N // 2, -N // 2:N // 2]
    pupil = (x**2 + y**2 <= R**2).astype(float)
    auto = np.real(np.fft.ifft2(np.abs(np.fft.fft2(pupil)) ** 2))
    auto /= auto[0, 0]
    shifts = np.arange(0, 2 * R + 1, 10)
    # décalage s px <-> ν = s / (2R) ; Q = 1 : coupure à 1 cycle/pixel
    np.testing.assert_allclose(auto[0, shifts], q.diffraction_otf(shifts / (2 * R), 1.0), atol=4 / (np.pi * R))


def test_diffraction_otf_cutoff_and_pixel_otf():
    assert q.diffraction_otf(0.0, 0.8) == pytest.approx(1.0)
    assert q.diffraction_otf(1.0 / 0.8, 0.8) == pytest.approx(0.0, abs=1e-15)
    assert q.diffraction_otf(2.0, 0.8) == 0.0
    assert q.pixel_otf(0.5) == pytest.approx(2.0 / np.pi)
    with pytest.raises(ValueError):
        q.diffraction_otf(0.1, 0.0)


def test_giqe4_domain_violations():
    assert q.giqe4_domain_violations(0.5, 0.9, 1.0, 1.0, 50.0) == []
    out = q.giqe4_domain_violations(5.0, 0.9, 1.0, 1.0, 200.0)
    assert len(out) == 2 and out[0].startswith("gsd_in") and out[1].startswith("snr")
