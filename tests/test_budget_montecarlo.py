"""Bilan de MTF : noyau Monte-Carlo sur des entrées synthétiques à solution analytique."""

import numpy as np
import pytest

from eoqual.measure.budget.data import DesyncData
from eoqual.measure.budget.models import motion_mtf
from eoqual.measure.budget.montecarlo import MCSettings, simulate

from conftest import SEED_OFFSET

ZERO = {"ACT": 0.0, "ALT": 0.0}


def _desync(act=0.0, alt=0.0, n=5):
    shape = (2, 3, 3, n, n)
    return DesyncData(np.array([-10.0, 0, 10]), np.array([-10.0, 0, 10]), np.array([0.0, 45.0]),
                      {"ACT": np.full(shape, act), "ALT": np.full(shape, alt)})


def _settings(k=50, conf=1.0):
    return MCSettings(100.0, {"ACT": (8.0, 13.0), "ALT": (8.0, 13.0)}, k, 7 + SEED_OFFSET, conf, conf, conf)


def test_no_motion_returns_static_map():
    d = _desync()
    static = {"ACT": np.linspace(0.2, 0.3, 25).reshape(5, 5), "ALT": np.full((5, 5), 0.25)}
    r = simulate(d, _settings(), 5.0, 0.5, ZERO, ZERO, static)
    np.testing.assert_allclose(r.q_min["ACT"], 0.2)
    np.testing.assert_allclose(r.field["ACT"][1, 1], static["ACT"])
    np.testing.assert_allclose(r.q_min["ALT"], 0.25)


@pytest.mark.parametrize("freq", [0.5, 0.25])
def test_constant_desync_gives_sinc_at_band_frequency(freq):
    d = _desync(act=0.02, alt=0.0)
    r = simulate(d, _settings(), 5.0, freq, ZERO, ZERO, None)
    np.testing.assert_allclose(r.q_min["ACT"], motion_mtf(0.1, freq))
    np.testing.assert_allclose(r.q_min["ALT"], 1.0)


def test_axis_convention_desync_act_only_affects_act():
    d = _desync(act=0.03, alt=0.0)
    r = simulate(d, _settings(), 4.0, 0.5, ZERO, ZERO, None)
    assert np.all(r.q_min["ACT"] < 1.0) and np.all(r.q_min["ALT"] == 1.0)


def test_low_frequency_vibration_adds_in_the_direction_of_motion():
    d = _desync(act=-0.02)  # vitesse négative : |d| doit croître, pas décroître
    r = simulate(d, _settings(), 5.0, 0.5, ZERO, {"ACT": 0.05, "ALT": 0.0}, None)
    np.testing.assert_allclose(r.q_min["ACT"], motion_mtf(0.15, 0.5))


def test_rpe_bounded_by_its_amplitude_and_reproducible():
    """Le filé de dérive ne dépasse jamais R·Ti : la MTF reste au-dessus de sinc(R·Ti·f) (borne exacte)."""
    d = _desync()
    rpe = {"ACT": 40.0, "ALT": 0.0}
    r1 = simulate(d, _settings(k=200, conf=0.99), 5.0, 0.5, rpe, ZERO, None)
    r2 = simulate(d, _settings(k=200, conf=0.99), 5.0, 0.5, rpe, ZERO, None)
    np.testing.assert_array_equal(r1.q_min["ACT"], r2.q_min["ACT"])
    amplitude = 40.0 * 5.0e-3
    assert np.all(r1.q_min["ACT"] >= motion_mtf(amplitude, 0.5) - 1e-12)
    assert np.all(r1.q_min["ACT"] < 1.0)


def test_mtf_decreases_with_integration_time():
    """Nombres aléatoires communs : à tirages égaux, chaque filé croît strictement avec Ti."""
    d = _desync(act=0.01, alt=0.015)
    rpe = {"ACT": 30.0, "ALT": 40.0}
    vals = [simulate(d, _settings(k=100, conf=0.99), ti, 0.5, rpe, ZERO, None).q_min["ALT"].min() for ti in (3, 6, 9)]
    assert vals[0] > vals[1] > vals[2]


def test_latitude_confidence_takes_worst_latitude_at_conf_1():
    rate = np.zeros((2, 3, 3, 5, 5))
    rate[1] = 0.04  # seconde latitude seulement
    d = DesyncData(np.array([-10.0, 0, 10]), np.array([-10.0, 0, 10]), np.array([0.0, 45.0]), {"ACT": rate, "ALT": np.zeros_like(rate)})
    r = simulate(d, _settings(), 5.0, 0.5, ZERO, ZERO, None)
    np.testing.assert_allclose(r.q_min["ACT"], motion_mtf(0.2, 0.5))
