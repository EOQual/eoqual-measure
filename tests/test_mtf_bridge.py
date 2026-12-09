"""
MTF sur pont : validation contre la vérité du simulateur SyntheticBridge.

Tolérances à 5 u, u étant l'incertitude-type annoncée par le bootstrap
(vérifiée par Monte-Carlo : examples/bridge_study.py,
docs/technique/mtf/pont.md, §13.4). Les tests sans bruit portent sur le
biais propre de la méthode et prennent pour tolérance le biais mesuré dans
l'étude, majoré.
"""
import os

import numpy as np
import pytest

from eoqual.measure.mtf import measure_mtf_bridge
from eoqual.measure.mtf.bridge import MIN_WIDTH_PX, bridge_feasibility, combine_bridge_mtf
from eoqual.measure.synthetic import SyntheticBridge

SEED = int(os.environ.get("EOQUAL_TEST_SEED", "0"))


def _check(res, sb, freqs=(0.25, 0.5), k=5.0):
    for f in freqs:
        v, u = res.value_at(f), res.uncertainty_at(f)
        assert np.isfinite(v), f"MTF non mesurable à {f}"
        assert abs(v - float(sb.mtf_true(f))) < k * u, (f, v, u, float(sb.mtf_true(f)))


@pytest.mark.parametrize("width,shape", [(3.0, (128, 48)), (10.0, (128, 64)), (30.0, (160, 96))])
def test_mtf_matches_truth(width, shape):
    sb = SyntheticBridge(shape=shape, width=width, angle_deg=8, noise_sigma=1.0, seed=10 + SEED)
    res = measure_mtf_bridge(sb.generate(), n_boot=40, seed=SEED)
    _check(res, sb)
    assert abs(res.width - width) < 5 * res.u_width + 0.02
    assert res.regime == ("pulse" if width < 5 else "bords séparés")


def test_regime_and_edges():
    sb = SyntheticBridge(shape=(128, 64), width=10.0, angle_deg=8, noise_sigma=1.0, seed=11 + SEED)
    res = measure_mtf_bridge(sb.generate(), n_boot=20, seed=SEED)
    assert set(res.edges_used) == {"gauche", "droite"}
    assert res.valid_edge[np.argmin(abs(res.frequency - 0.5))]


def test_pulse_zero_excluded():
    """Tablier de 2 pixels : sinc(2 f) s'annule à Nyquist, la voie pulse s'y retire."""
    sb = SyntheticBridge(shape=(128, 48), width=2.0, angle_deg=8, noise_sigma=1.0, seed=12 + SEED)
    res = measure_mtf_bridge(sb.generate(), n_boot=20, seed=SEED)
    assert not res.valid[np.argmin(abs(res.frequency - 0.5))]
    _check(res, sb, freqs=(0.25,))


def test_dark_deck_and_horizontal_bridge():
    for kw in (dict(water=200.0, deck=100.0, angle_deg=8), dict(angle_deg=95)):
        sb = SyntheticBridge(shape=(128, 128), width=3.0, noise_sigma=1.0, seed=13 + SEED, **kw)
        res = measure_mtf_bridge(sb.generate(), n_boot=30, seed=SEED)
        _check(res, sb)
    assert res.contrast > 0


def test_shadow_detected_and_handled():
    sb = SyntheticBridge(shape=(128, 48), width=3.0, angle_deg=8, shadow_offset=3.5, shadow_width=2.0,
                         shadow_depth=30.0, noise_sigma=1.0, seed=14 + SEED)
    res = measure_mtf_bridge(sb.generate(), n_boot=40, seed=SEED)
    assert res.shadow is not None
    assert abs(abs(res.shadow["offset"]) - 3.5) < 0.3
    _check(res, sb)


def test_sharpened_product():
    """Produit rehaussé : la MTF combinée suit la vérité, le modèle ajuste a > 0."""
    sb = SyntheticBridge(shape=(128, 48), width=3.0, angle_deg=8, sharpening=0.15, noise_sigma=1.0,
                         seed=15 + SEED)
    res = measure_mtf_bridge(sb.generate(), n_boot=40, seed=SEED)
    _check(res, sb)
    assert res.ring > 0.05
    assert res.shadow is None


def test_combination_fills_zeros():
    """Tabliers de 2 et 3 pixels : la combinaison couvre Nyquist et 0,35."""
    res = []
    for w, s in ((2.0, 16), (3.0, 17)):
        sb = SyntheticBridge(shape=(128, 48), width=w, angle_deg=8, noise_sigma=1.0, seed=s + SEED)
        res.append(measure_mtf_bridge(sb.generate(), n_boot=30, seed=SEED))
    f, m, u, ok = combine_bridge_mtf(res)
    for f0 in (0.25, 0.35, 0.5):
        i = np.argmin(abs(f - f0))
        assert ok[i]
        assert abs(m[i] - float(sb.mtf_true(f[i]))) < 5 * u[i]


def test_angle_robustness_of_median_profile():
    """Erreur d'orientation de 0,5° sur 128 lignes : effet < 5 % à 0,25 (le bord incliné perd 13 %)."""
    sb = SyntheticBridge(shape=(128, 64), width=10.0, angle_deg=6, noise_sigma=0.0, seed=1)
    img = sb.generate() + 1e-3 * np.random.default_rng(1).standard_normal(sb.shape)
    res = measure_mtf_bridge(img, angle_bias_deg=0.5, n_boot=3)
    assert abs(res.value_at(0.25) / float(sb.mtf_true(0.25)) - 1) < 0.05


def test_line_regime_warns():
    sb = SyntheticBridge(shape=(128, 48), width=0.8, angle_deg=8, noise_sigma=1.0, seed=18 + SEED)
    res = measure_mtf_bridge(sb.generate(), n_boot=10, seed=SEED)
    assert res.regime == "ligne"
    assert any("largeur et flou" in w for w in res.warnings)


def test_grid_aligned_bridge_warns():
    sb = SyntheticBridge(shape=(128, 48), width=3.0, angle_deg=0, noise_sigma=1.0, seed=19 + SEED)
    res = measure_mtf_bridge(sb.generate(), n_boot=5, seed=SEED)
    assert any("suréchantillonné" in w for w in res.warnings)


def test_feasibility_by_gsd():
    assert bridge_feasibility(15, 5)["regime"] == "pulse"
    assert bridge_feasibility(15, 5)["nyquist"]
    assert bridge_feasibility(20, 5)["nyquist"] is False          # 4 px : zéro du sinc à Nyquist
    assert bridge_feasibility(8, 10)["regime"] == "ligne"
    assert not bridge_feasibility(8, 10)["usable"]
    assert bridge_feasibility(15, 0.5)["regime"] == "bords séparés"
    assert bridge_feasibility(MIN_WIDTH_PX * 5, 5)["usable"]


def test_errors():
    with pytest.raises(ValueError):
        measure_mtf_bridge(np.zeros((8, 8)))
    with pytest.raises(ValueError):
        measure_mtf_bridge(np.random.default_rng(0).standard_normal((64, 64)))
    with pytest.raises(ValueError):
        bridge_feasibility(-1, 5)
