"""Indicateurs globaux branchés sur le bilan (eoqual.measure.budget.image_quality).

Relations exactes : le modèle d'OTF reproduit la MTF du bilan à la fréquence
d'étude, les grandeurs de bande sont celles de eoqual.measure.quality
appliquées aux moyennes géométriques des axes.
"""

from dataclasses import replace

import numpy as np
import pytest

from eoqual.measure import quality as qi
from eoqual.measure.budget import AXES, BudgetEngine, load_config, write_fictive_dataset
from eoqual.measure.budget.image_quality import N_QUAD, fit_axis, otf_1d, otf_2d, static_sigma

from conftest import SEED_OFFSET

K = 40


@pytest.fixture(scope="module")
def cfg(tmp_path_factory):
    c = load_config(write_fictive_dataset(tmp_path_factory.mktemp("bq")))
    return replace(c, seed=c.seed + SEED_OFFSET)


@pytest.fixture(scope="module")
def budget(cfg):
    return BudgetEngine(cfg, n_realisations=K).point_budget(cfg.study_cases[0])


# ------------------------------------------------------------------ modèle d'OTF
def test_static_sigma_reproduces_static_mtf():
    f0, qv, s = 0.5, 0.85, 0.25
    sig = static_sigma(s, f0, qv)
    model = qi.pixel_otf(f0) * qi.diffraction_otf(f0, qv) * np.exp(-2 * np.pi**2 * sig**2 * f0**2)
    assert model == pytest.approx(s, rel=1e-12)


def test_static_sigma_rejects_incompatible_q():
    base = float(qi.pixel_otf(0.5) * qi.diffraction_otf(0.5, 1.2))
    with pytest.raises(ValueError, match="Q incompatible"):
        static_sigma(base * 1.01, 0.5, 1.2)


def test_fit_axis_reproduces_system_mtf_and_2d_matches_1d():
    f0, qv = 0.5, 0.85
    m = fit_axis(0.25, 0.18, 0.08, f0, qv)
    assert not m.clipped
    # brentq, xtol = 1e-12 sur le filé : erreur relative sur la MTF < 1e-10
    assert otf_1d(m, qv)(f0) == pytest.approx(0.18, rel=1e-10)
    m2 = fit_axis(0.27, 0.15, 0.05, f0, qv)
    o2 = otf_2d({"ACT": m, "ALT": m2}, qv)
    f = np.linspace(0, 1.2, 50)
    np.testing.assert_allclose(o2(f, 0.0), otf_1d(m, qv)(f), rtol=0, atol=1e-15)
    np.testing.assert_allclose(o2(0.0, f), otf_1d(m2, qv)(f), rtol=0, atol=1e-15)


def test_fit_axis_clips_when_system_exceeds_static():
    m = fit_axis(0.25, 0.26, 0.0, 0.5, 0.85)
    assert m.clipped and m.blur_equiv_px == 0.0


def test_quadrature_on_band_limited_otf():
    """L'OTF modèle est nulle au-delà de 1/Q : N_QUAD points sur [0, 1/Q] suffisent (écart < 1e-6 à 200 001 points)."""
    qv = 0.85
    otf = otf_1d(fit_axis(0.25, 0.18, 0.08, 0.5, qv), qv)
    assert qi.rer_from_otf(otf, 1 / qv, N_QUAD) == pytest.approx(qi.rer_from_otf(otf, 1 / qv, 200_001), abs=1e-6)


# ------------------------------------------------------------------ branchement sur le bilan
def test_model_reproduces_budget_values_at_study_frequency(budget, cfg):
    for band, rb in budget["bands"].items():
        qv = cfg.quality.q[band]
        for a, r in rb.items():
            for p in ("q", "wc"):
                m = fit_axis(r[f"static_{p}"], r[f"system_{p}_margin"], r["hf_sigma_px"], r["freq_cy_per_px"], qv)
                assert m.sigma_static_px == r[f"otf_sigma_static_px_{p}"]
                assert m.blur_equiv_px == r[f"otf_blur_equiv_px_{p}"]
                if not m.clipped:
                    assert otf_1d(m, qv)(r["freq_cy_per_px"]) == pytest.approx(r[f"system_{p}_margin"], rel=1e-10)


def test_band_values_follow_quality_functions(budget, cfg):
    qc = cfg.quality
    g = qi.noise_gain(np.outer(qc.mtfc_kernel, qc.mtfc_kernel))
    for band, rb in budget["bands"].items():
        for p in ("q", "wc"):
            act, alt = rb["ACT"], rb["ALT"]
            for k in ("niirs_giqe5", "niirs_giqe4", "info_density_bits_per_px"):
                assert act[f"{k}_{p}"] == alt[f"{k}_{p}"]
            snr_g = act["snr"] * qc.giqe_snr_factor
            rer5 = np.sqrt(act[f"rer_{p}"] * alt[f"rer_{p}"])
            assert act[f"niirs_giqe5_{p}"] == pytest.approx(qi.giqe5(qc.gsd_m[band], rer5, snr_g), rel=1e-14)
            rer4 = np.sqrt(act[f"rer_mtfc_{p}"] * alt[f"rer_mtfc_{p}"])
            h4 = np.sqrt(act[f"h_{p}"] * alt[f"h_{p}"])
            assert act[f"niirs_giqe4_{p}"] == pytest.approx(
                10.251 - (3.32 if rer4 >= 0.9 else 3.16) * np.log10(qc.gsd_m[band] * qi.INCH_PER_METRE)
                + (1.559 if rer4 >= 0.9 else 2.817) * np.log10(rer4) - 0.656 * h4 - 0.344 * g / snr_g, rel=1e-12)
            assert act[f"q_in_giqe5_domain_{p}"] == (1.0 <= qc.q[band] <= 2.0)
            assert act[f"info_density_bits_per_px_{p}"] > 0.0
            for a in AXES:
                r = rb[a]
                assert 0.0 < r[f"rer_{p}"] < r[f"rer_mtfc_{p}"]  # noyau de somme 1 à lobes négatifs : rehausse le bord
                ratio = min(r[f"system_{p}_margin"] / cfg.requirements["mtf_min"], r["snr"] / cfg.requirements["snr_min"])
                assert r[f"req_ratio_{p}"] == pytest.approx(ratio, rel=1e-14)


def test_no_quality_section_leaves_budget_unchanged(cfg):
    plain = BudgetEngine(replace(cfg, quality=None), n_realisations=K).point_budget(cfg.study_cases[0])
    full = BudgetEngine(cfg, n_realisations=K).point_budget(cfg.study_cases[0])
    for band, rb in plain["bands"].items():
        for a, r in rb.items():
            assert not any(k.endswith(("_q", "_wc")) and k.startswith(("rer", "niirs", "otf_")) for k in r)
            for k, v in r.items():
                assert full["bands"][band][a][k] == v


def test_sweep_quality_equals_point_budget_on_a_monte_carlo_node(cfg):
    case = cfg.study_cases[1]
    s = case.sza_deg
    c = replace(cfg, bands={"B3": cfg.bands["B3"]}, sweep_sza_deg=(s - 2.0, s, s + 2.0), sweep_mc_step_deg=2.0)
    eng = BudgetEngine(c, n_realisations=K)
    pb = eng.point_budget(case)["bands"]["B3"]
    sw = eng.sweep(case.domain, case.scenario)["bands"]["B3"]
    for a in AXES:
        for k in ("rer_q", "h_wc", "req_ratio_q", "niirs_giqe5_q", "niirs_giqe4_wc"):
            assert sw[a][k][1] == pytest.approx(pb[a][k], rel=1e-12)


@pytest.mark.parametrize("old, new, match", [
    ('"q": {"B1": 0.80, ', '"q": {', "bandes sans Q"),
    ('"giqe_snr_factor": 0.53,', '', "giqe_snr_factor"),
    ('"mtfc_kernel": [-0.15, 1.3, -0.15]', '"mtfc_kernel": [-0.15, 1.2, -0.15]', "somme 1"),
    ('"exponent": 3.0}', '"exponent": 2.0}', "exponent > 2"),
])
def test_quality_config_validation(tmp_path, old, new, match):
    path = write_fictive_dataset(tmp_path)
    text = path.read_text(encoding="utf-8")
    assert old in text
    path.write_text(text.replace(old, new), encoding="utf-8")
    with pytest.raises(ValueError, match=match):
        load_config(path)
