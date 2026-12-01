"""Bilan de MTF de bout en bout sur le jeu de données fictif.

Les assertions sont des relations exactes (bornes démontrables, égalités),
pas des comparaisons à tolérance : elles doivent tenir pour toute graine
(``EOQUAL_TEST_SEED`` décale la graine du Monte-Carlo).
"""

from dataclasses import replace

import numpy as np
import pytest

from eoqual.measure.budget import AXES, BudgetEngine, load_config, write_fictive_dataset
from eoqual.measure.budget.cli import main
from eoqual.measure.budget.engine import BudgetEngine as _Engine

from conftest import SEED_OFFSET

K = 60
EPS = 1e-12


@pytest.fixture(scope="module")
def cfg_path(tmp_path_factory):
    return write_fictive_dataset(tmp_path_factory.mktemp("budget"))


@pytest.fixture(scope="module")
def cfg(cfg_path):
    c = load_config(cfg_path)
    return replace(c, seed=c.seed + SEED_OFFSET)


@pytest.fixture(scope="module")
def engine(cfg):
    return BudgetEngine(cfg, n_realisations=K)


@pytest.fixture(scope="module")
def budgets(engine, cfg):
    return {c.name: engine.point_budget(c) for c in cfg.study_cases}


def test_config_loads_and_degradation_is_a_product(cfg):
    assert cfg.bands["B1"].degradation["ACT"] == pytest.approx(0.985 * 0.995)
    assert cfg.bands["B4"].degradation["ALT"] == pytest.approx(0.995)


def test_microvibration_band_override(cfg):
    s1 = cfg.scenarios["S1"]
    assert s1.microvib("B4").hf_sigma_px != s1.microvib("B1").hf_sigma_px
    assert cfg.scenarios["S2"].microvib("B4") == cfg.scenarios["S2"].microvib_default


def test_static_rescaled_then_degraded(engine, cfg):
    b = cfg.bands["B2"]
    for a in AXES:
        assert engine.static["B2"].worst(a) == pytest.approx(b.static_reference_min[a] * b.degradation[a])


def test_values_physical_and_bounds(budgets, engine):
    """Bornes exactes du produit statique × dynamique × HF.

    En chaque pixel, statique_min · dyn ≤ système ≤ statique_max · dyn. Les
    quantiles de rang, l'interpolation bilinéaire (poids positifs) et la
    réduction sur le domaine sont monotones et commutent avec un facteur
    positif : les bornes passent aux valeurs réduites.
    """
    for b in budgets.values():
        for band, rb in b["bands"].items():
            for a, r in rb.items():
                for k in ("static_wc", "dynamic_q", "hf_mtf", "system_q", "system_wc"):
                    assert 0.0 < r[k] <= 1.0, k
                smax = float(engine.static[band].maps[a].max())
                assert r["system_wc"] <= r["system_q"] + EPS
                assert r["static_wc"] * r["dynamic_q"] * r["hf_mtf"] <= r["system_q"] * (1 + EPS)
                assert r["system_q"] <= smax * r["dynamic_q"] * r["hf_mtf"] * (1 + EPS)
                assert r["dynamic_wc"] <= r["dynamic_q"] + EPS


def test_margin_factor(budgets, cfg):
    for b in budgets.values():
        for band in b["bands"].values():
            for r in band.values():
                assert r["system_q_margin"] == pytest.approx(r["system_q"] * (1 - cfg.margin), rel=1e-14)
                assert r["system_wc_margin"] == pytest.approx(r["system_wc"] * (1 - cfg.margin), rel=1e-14)
                assert r["fom_q"] == pytest.approx(r["system_q_margin"] * r["snr"], rel=1e-14)


def test_ti_limitation_reduces_snr(budgets):
    r = budgets["cas_1"]["bands"]["B1"]["ACT"]
    assert r["ti_eff_ms"] <= r["ti_nominal_ms"]
    t = budgets["cas_2"]["bands"]["B1"]["ACT"]
    assert t["ti_eff_ms"] == pytest.approx(t["ti_nominal_ms"])


def test_rpe_follows_the_scenario_table(budgets, cfg):
    for case in cfg.study_cases:
        r = budgets[case.name]["bands"]["B1"]
        for a in AXES:
            assert r[a]["rpe_px_per_s"] == pytest.approx(cfg.scenarios[case.scenario].rpe(case.sza_deg)[a])


def test_equivalent_desync_blur_bounded_by_max(budgets):
    for b in budgets.values():
        for band in b["bands"].values():
            for r in band.values():
                assert r["blur_desync_equiv_px"] <= r["blur_desync_max_px"] + 1e-9


def test_sweep_degrades_as_integration_time_grows(cfg):
    engine = BudgetEngine(replace(cfg, bands={"B2": cfg.bands["B2"]}), n_realisations=K)
    sw = engine.sweep("domaine_B", "S1")
    r = sw["bands"]["B2"]["ALT"]
    limited = r["ti_eff_ms"] >= engine.cfg.bands["B2"].ti_limit_ms - 1e-9
    assert limited.any() and not limited[0]
    assert r["system_q_margin"][limited].max() < r["system_q_margin"][0]
    assert np.all(np.diff(r["ti_eff_ms"]) >= -EPS)
    assert np.all(r["system_wc_margin"] <= r["system_q_margin"] + EPS)


def test_sweep_equals_point_budget_on_a_monte_carlo_node(cfg):
    """Sur un nœud de SZA, le balayage refait exactement le Monte-Carlo du bilan ponctuel."""
    case = cfg.study_cases[1]
    s = case.sza_deg
    c = replace(cfg, bands={"B3": cfg.bands["B3"]}, sweep_sza_deg=(s - 2.0, s, s + 2.0), sweep_mc_step_deg=2.0)
    eng = BudgetEngine(c, n_realisations=K)
    assert case.sza_deg in eng.mc_nodes()
    pb = eng.point_budget(case)
    sw = eng.sweep(case.domain, case.scenario)
    i = int(np.argmin(np.abs(sw["sza_deg"] - case.sza_deg)))
    for a in AXES:
        assert sw["bands"]["B3"][a]["system_q_margin"][i] == pytest.approx(pb["bands"]["B3"][a]["system_q_margin"], rel=1e-12)


def test_node_interpolation_is_linear():
    nodes = np.array([0.0, 4.0, 8.0])
    stack = np.array([[1.0], [3.0], [11.0]])
    np.testing.assert_allclose(_Engine._interp_nodes(nodes, stack, 2.0), [2.0])
    np.testing.assert_allclose(_Engine._interp_nodes(nodes, stack, 6.0), [7.0])
    with pytest.raises(ValueError):
        _Engine._interp_nodes(nodes, stack, 9.0)


def test_depointing_map_bins(engine):
    dm = engine.depointing_map("domaine_A", "S1", "B4", step_deg=2.0)
    m = dm["mtf"]["ACT"]
    assert m.shape == (len(dm["sza_deg"]), len(dm["depointing_deg"]))
    assert np.nanmax(dm["depointing_deg"]) <= engine.cfg.domains["domaine_A"].max_depointing_deg + 2.0


def test_weighted_reduction_is_less_severe_than_min(cfg):
    """Un quantile pondéré du domaine est toujours ≥ son minimum."""
    weighted = replace(cfg, domain_reduction="weighted_quantile", domain_confidence=0.95)
    e_min, e_w = BudgetEngine(cfg, n_realisations=K), BudgetEngine(weighted, n_realisations=K)
    case = cfg.study_cases[0]
    a, b = e_min.point_budget(case), e_w.point_budget(case)
    for band in cfg.bands:
        for ax in AXES:
            assert b["bands"][band][ax]["system_q"] >= a["bands"][band][ax]["system_q"] - EPS


def test_cli_end_to_end(tmp_path):
    pytest.importorskip("plotly")
    main(["demo", "--out", str(tmp_path / "demo")])
    conf = tmp_path / "demo" / "config.jsonc"
    text = conf.read_text(encoding="utf-8")
    assert '"stop": 80.0' in text
    conf.write_text(text.replace('"stop": 80.0', '"stop": 8.0'), encoding="utf-8")  # balayage court
    out = tmp_path / "sorties"
    main(["run", "--config", str(conf), "--realisations", "30", "--out", str(out)])
    names = {p.name for p in out.iterdir()}
    assert {"budgets.json", "budget_cas_2.csv", "sweep_domaine_B_S1.csv", "sweep_domaine_B_S1.html",
            "case_cas_2_attitude.html", "case_cas_2_field.html", "depointing_domaine_A_S2_B4.html", "plotly.min.js",
            "quality_domaine_B_S1.html"} <= names


def test_cli_without_plots(tmp_path):
    main(["demo", "--out", str(tmp_path)])
    main(["run", "--config", str(tmp_path / "config.jsonc"), "--realisations", "10", "--no-sweep", "--no-plots",
          "--out", str(tmp_path / "o")])
    assert {p.name for p in (tmp_path / "o").iterdir()} == {"budgets.json", "budget_cas_1.csv", "budget_cas_2.csv"}
