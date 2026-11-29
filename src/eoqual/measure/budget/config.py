"""Vue typée de la configuration JSONC (chaque champ est documenté dans ``config_exemple.jsonc``)."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

from . import jsonc

AXES = ("ACT", "ALT")


def _axes(d: dict[str, Any], what: str) -> dict[str, float]:
    missing = [a for a in AXES if a not in d]
    if missing:
        raise ValueError(f"{what} : axe manquant {missing}")
    return {a: float(d[a]) for a in AXES}


@dataclass(frozen=True)
class Band:
    """Bande spectrale : fréquence d'étude, plafond de Ti et MTF statique."""

    name: str
    scale: float  # fréquence d'étude, cycles/pixel
    ti_limit_ms: float
    static_reference_min: dict[str, float] | None
    degradation: dict[str, float]  # produit de tous les facteurs, par axe


@dataclass(frozen=True)
class Microvib:
    """Microvibrations : gigue haute fréquence (écart-type) et filé basse fréquence (amplitude), en pixels."""

    hf_sigma_px: dict[str, float]
    lf_amplitude_px: dict[str, float]


@dataclass(frozen=True)
class Scenario:
    """Scénario de niveau : dérive de pointage en fonction du SZA et microvibrations."""

    name: str
    rpe_sza_deg: np.ndarray  # abscisse de la table
    rpe_table: dict[str, np.ndarray]  # px/s par axe, interpolation linéaire en SZA
    microvib_default: Microvib
    microvib_bands: dict[str, Microvib]

    def rpe(self, sza_deg: float) -> dict[str, float]:
        """Dérive de pointage (px/s) par axe au SZA donné."""
        return {a: float(np.interp(sza_deg, self.rpe_sza_deg, self.rpe_table[a])) for a in AXES}

    def microvib(self, band: str) -> Microvib:
        """Microvibrations de la bande (valeur par défaut si la bande n'a pas d'entrée propre)."""
        return self.microvib_bands.get(band, self.microvib_default)


@dataclass(frozen=True)
class Domain:
    """Domaine d'attitudes : cône de dépointage ou union de disques."""

    name: str
    type: str
    max_depointing_deg: float | None = None
    centers_deg: tuple[tuple[float, float], ...] = ()
    radius_deg: float | None = None
    roll_abs_max_deg: float | None = None


@dataclass(frozen=True)
class StudyCase:
    """Cas d'étude d'un bilan ponctuel."""

    name: str
    domain: str
    sza_deg: float
    scenario: str


@dataclass(frozen=True)
class Config:
    """Configuration complète du bilan."""

    root: Path
    paths: dict[str, Path | None]
    readout_time_ms: float
    bands: dict[str, Band]
    perturbation_freq_hz: dict[str, tuple[float, float]]
    scenarios: dict[str, Scenario]
    fine_step_deg: float
    domains: dict[str, Domain]
    conf_field: float
    conf_realisations: float
    conf_latitude: float
    n_realisations: int
    seed: int
    domain_reduction: str
    domain_confidence: float
    margin: float
    study_cases: tuple[StudyCase, ...]
    sweep_sza_deg: tuple[float, ...]
    sweep_mc_step_deg: float
    sweep_domains: tuple[str, ...]
    sweep_scenarios: tuple[str, ...]
    requirements: dict[str, float] = field(default_factory=dict)
    output_dir: Path | None = None
    raw: dict[str, Any] = field(default_factory=dict, repr=False)


def _microvib(d: dict, what: str) -> Microvib:
    return Microvib(_axes(d["hf_sigma_px"], f"{what}.hf_sigma_px"), _axes(d["lf_amplitude_px"], f"{what}.lf_amplitude_px"))


def load_config(path: str | Path) -> Config:
    """Lit et valide un fichier de configuration JSONC ; les chemins sont relatifs à son dossier."""
    path = Path(path).resolve()
    raw = jsonc.load(path)
    root = path.parent

    def p(key: str) -> Path | None:
        v = raw["paths"].get(key)
        return None if v is None else (root / v).resolve()

    paths = {k: p(k) for k in ("static_mtf_dir", "desync", "snr_table", "ti_table", "occurrence")}

    bands = {}
    for name, b in raw["bands"].items():
        deg = {a: 1.0 for a in AXES}
        for fname, f in b.get("degradation", {}).items():
            fa = _axes(f, f"bands.{name}.degradation.{fname}")
            deg = {a: deg[a] * fa[a] for a in AXES}
        ref = b.get("static_reference_min")
        bands[name] = Band(
            name=name,
            scale=float(b["scale"]),
            ti_limit_ms=float(b["ti_limit_ms"]),
            static_reference_min=None if ref is None else _axes(ref, f"bands.{name}.static_reference_min"),
            degradation=deg,
        )

    pt = raw["pointing"]
    mv = raw["microvibrations"]
    scenarios = {}
    for s, sc in pt["scenarios"].items():
        t = sc["rpe_px_per_s"]
        sza = np.asarray(t["sza_deg"], dtype=float)
        if sza.size < 1 or np.any(np.diff(sza) <= 0):
            raise ValueError(f"scénario {s} : rpe_px_per_s.sza_deg doit être strictement croissant")
        table = {a: np.asarray(t[a], dtype=float) for a in AXES}
        if any(v.shape != sza.shape for v in table.values()):
            raise ValueError(f"scénario {s} : tailles de table RPE différentes")
        m = mv[s]
        scenarios[s] = Scenario(
            name=s,
            rpe_sza_deg=sza,
            rpe_table=table,
            microvib_default=_microvib(m["default"], f"microvibrations.{s}.default"),
            microvib_bands={b: _microvib(v, f"microvibrations.{s}.{b}") for b, v in m.items() if b != "default"},
        )

    domains = {}
    for n, d in raw["domains"].items():
        domains[n] = Domain(
            name=n,
            type=d["type"],
            max_depointing_deg=d.get("max_depointing_deg"),
            centers_deg=tuple(tuple(map(float, c)) for c in d.get("centers_deg", ())),
            radius_deg=d.get("radius_deg"),
            roll_abs_max_deg=d.get("roll_abs_max_deg"),
        )

    st = raw["statistics"]
    conf = st["confidence"]
    sw = raw["sweep"]
    sza = sw["sza_deg"]

    cfg = Config(
        root=root,
        paths=paths,
        readout_time_ms=float(raw["detector"]["readout_time_ms"]),
        bands=bands,
        perturbation_freq_hz={a: tuple(map(float, pt["perturbation_frequency_hz"][a])) for a in AXES},
        scenarios=scenarios,
        fine_step_deg=float(raw["attitude"]["fine_step_deg"]),
        domains=domains,
        conf_field=float(conf["field"]),
        conf_realisations=float(conf["realisations"]),
        conf_latitude=float(conf["latitude"]),
        n_realisations=int(st["n_realisations"]),
        seed=int(st["seed"]),
        domain_reduction=st["domain_reduction"],
        domain_confidence=float(st.get("domain_confidence", 1.0)),
        margin=float(raw["margin"]),
        study_cases=tuple(StudyCase(c["name"], c["domain"], float(c["sza_deg"]), c["scenario"]) for c in raw["study_cases"]),
        sweep_sza_deg=tuple(float(x) for x in np.arange(sza["start"], sza["stop"] + 1e-9, sza["step"])),
        sweep_mc_step_deg=float(sw["mc_step_deg"]),
        sweep_domains=tuple(sw["domains"]),
        sweep_scenarios=tuple(sw["scenarios"]),
        requirements={k: float(v) for k, v in raw.get("requirements", {}).items()},
        output_dir=(root / raw["output"]["dir"]).resolve() if raw.get("output") else None,
        raw=raw,
    )
    _validate(cfg)
    return cfg


def _validate(cfg: Config) -> None:
    if cfg.domain_reduction not in ("min", "weighted_quantile"):
        raise ValueError("statistics.domain_reduction doit valoir 'min' ou 'weighted_quantile'")
    if cfg.domain_reduction == "weighted_quantile" and cfg.paths["occurrence"] is None:
        raise ValueError("la réduction weighted_quantile demande paths.occurrence")
    if not 0.0 <= cfg.margin < 1.0:
        raise ValueError("margin doit être dans [0, 1[")
    if cfg.paths["ti_table"] is None:
        raise ValueError("paths.ti_table est obligatoire")
    if cfg.sweep_mc_step_deg <= 0:
        raise ValueError("sweep.mc_step_deg doit être > 0")
    for b in cfg.bands.values():
        if not 0.0 < b.scale <= 0.5:
            raise ValueError(f"bande {b.name} : scale doit être dans ]0, 0,5]")
    for s in cfg.scenarios.values():
        unknown = set(s.microvib_bands) - set(cfg.bands)
        if unknown:
            raise ValueError(f"microvibrations.{s.name} : bandes inconnues {sorted(unknown)}")
    for d in cfg.domains.values():
        if d.type == "cone" and d.max_depointing_deg is None:
            raise ValueError(f"domaine {d.name} : un cône demande max_depointing_deg")
        if d.type == "disks" and (not d.centers_deg or d.radius_deg is None):
            raise ValueError(f"domaine {d.name} : des disques demandent centers_deg et radius_deg")
        if d.type not in ("cone", "disks"):
            raise ValueError(f"domaine {d.name} : type inconnu {d.type}")
    for c in cfg.study_cases:
        if c.domain not in cfg.domains or c.scenario not in cfg.scenarios:
            raise ValueError(f"cas d'étude {c.name} : domaine ou scénario inconnu")
    for d in cfg.sweep_domains:
        if d not in cfg.domains:
            raise ValueError(f"sweep : domaine inconnu {d}")
    for s in cfg.sweep_scenarios:
        if s not in cfg.scenarios:
            raise ValueError(f"sweep : scénario inconnu {s}")
