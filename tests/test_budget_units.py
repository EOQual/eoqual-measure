"""Bilan de MTF : briques élémentaires (JSONC, statistiques de rang, FTM élémentaires, domaines, Ti)."""

import numpy as np
import pytest

from eoqual.measure.budget import jsonc
from eoqual.measure.budget.config import Domain
from eoqual.measure.budget.domains import depointing_deg, domain_mask, projected_roll_deg
from eoqual.measure.budget.integration import IntegrationTime
from eoqual.measure.budget.models import equivalent_blur, jitter_mtf, motion_mtf
from eoqual.measure.budget.stats import lower_quantile, upper_quantile, weighted_lower_quantile

from conftest import SEED_OFFSET


# ------------------------------------------------------------------ JSONC
def test_jsonc_comments_and_trailing_commas():
    text = """
    // en-tête
    {"url": "http://x//y", /* bloc */ "a": [1, 2,], "s": "a /* pas un commentaire */",}
    """
    assert jsonc.loads(text) == {"url": "http://x//y", "a": [1, 2], "s": "a /* pas un commentaire */"}


def test_jsonc_escaped_quote_in_string():
    assert jsonc.loads('{"q": "a \\" // b"}') == {"q": 'a " // b'}


# ------------------------------------------------------------------ statistiques de rang
def test_lower_quantile_is_rank_based():
    x = np.arange(1.0, 101.0)  # 1..100
    # au moins 99 des 100 échantillons doivent être >= v -> v = 2
    assert lower_quantile(x, 0.99) == 2.0
    assert lower_quantile(x, 1.0) == 1.0
    assert upper_quantile(x, 0.99) == 99.0
    assert np.mean(x >= lower_quantile(x, 0.9)) >= 0.9


def test_lower_quantile_scale_equivariant():
    """Une statistique de rang ne dépend pas du niveau absolu des valeurs."""
    rng = np.random.default_rng(SEED_OFFSET)
    x = rng.uniform(0.1, 0.3, 1000)
    for a in (0.5, 2.0, 10.0):
        assert lower_quantile(a * x, 0.99) == pytest.approx(a * lower_quantile(x, 0.99))


def test_lower_quantile_axis_and_nan():
    x = np.array([[1.0, 2.0, np.nan], [3.0, 4.0, 5.0]])
    np.testing.assert_allclose(lower_quantile(x, 1.0, axis=1), [1.0, 3.0])


def test_weighted_quantile_matches_unweighted_and_replicates():
    rng = np.random.default_rng(1 + SEED_OFFSET)
    x = rng.normal(size=200)
    assert weighted_lower_quantile(x, np.ones_like(x), 0.95) == lower_quantile(x, 0.95)
    w = rng.integers(1, 5, size=x.size)
    assert weighted_lower_quantile(x, w, 0.9) == lower_quantile(np.repeat(x, w), 0.9)
    assert weighted_lower_quantile(x, np.where(x < 0, 0, 1), 1.0) == x[x >= 0].min()


# ------------------------------------------------------------------ FTM élémentaires
@pytest.mark.parametrize("f", [0.5, 0.25])
def test_motion_mtf_uses_the_frequency(f):
    assert motion_mtf(0.0, f) == 1.0
    assert motion_mtf(1.0 / f, f) == pytest.approx(0.0, abs=1e-12)
    d = 0.4
    assert motion_mtf(d, f) == pytest.approx(abs(np.sin(np.pi * d * f) / (np.pi * d * f)))


@pytest.mark.parametrize("f", [0.5, 0.25])
@pytest.mark.parametrize("d", [0.0, 0.05, 0.3, 0.9])
def test_equivalent_blur_inverts_motion_mtf(f, d):
    # xtol de brentq = 1e-12
    assert equivalent_blur(float(motion_mtf(d, f)), f) == pytest.approx(d, abs=1e-9)


def test_jitter_mtf_matches_closed_form():
    """exp(-2π²σ²f²) est la transformée de Fourier normalisée d'une gaussienne (forme close)."""
    sigma, f = 0.1, 0.5
    assert jitter_mtf(sigma, f) == pytest.approx(np.exp(-2 * np.pi**2 * sigma**2 * f**2), rel=1e-15)
    assert jitter_mtf(0.0, f) == 1.0


# ------------------------------------------------------------------ domaines
def test_depointing_and_projected_roll():
    assert depointing_deg(0, 0) == 0
    assert depointing_deg(20, 0) == pytest.approx(20)
    assert depointing_deg(0, -15) == pytest.approx(15)
    assert projected_roll_deg(0, 12) == pytest.approx(12)
    assert abs(projected_roll_deg(30, 12)) > 12


def test_domain_masks():
    p = r = np.arange(-35, 35.2, 0.4)
    cone = domain_mask(Domain("n", "cone", max_depointing_deg=20), p, r)
    i0 = np.searchsorted(p, 0)
    assert cone[i0, i0] and not cone[0, 0]
    disks = domain_mask(Domain("s", "disks", centers_deg=((-15, 0), (15, 0)), radius_deg=5, roll_abs_max_deg=4), p, r)
    assert disks[np.searchsorted(p, 15), i0] and not disks[i0, i0]
    assert not disks[np.searchsorted(p, 15), np.searchsorted(r, 4.5)]


# ------------------------------------------------------------------ temps d'intégration
def _ti_table(tmp_path):
    path = tmp_path / "ti.csv"
    path.write_text("# test\nsza_deg,X\n0,3.0\n40,4.0\n80,12.0\n", encoding="utf-8")
    return IntegrationTime.load(path, {"X": 6.0})


def test_integration_time_interpolation_and_limit(tmp_path):
    ti = _ti_table(tmp_path)
    assert ti.nominal("X", 20) == pytest.approx(3.5)
    assert ti.effective("X", 20) == pytest.approx(3.5)
    assert ti.effective("X", 70) == 6.0
    assert ti.snr_factor("X", 20) == 1.0
    assert ti.snr_factor("X", 70) == pytest.approx(np.sqrt(6.0 / ti.nominal("X", 70)))


def test_integration_time_rejects_out_of_table(tmp_path):
    with pytest.raises(ValueError):
        _ti_table(tmp_path).nominal("X", 85)
