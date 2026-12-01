"""Moteur du bilan de MTF : bilans ponctuels, balayages en SZA et cartes SZA × dépointage.

Conventions
-----------
* Les MTF sans suffixe excluent la marge ; les valeurs ``*_margin`` l'incluent.
  La marge est appliquée ici, comme un facteur (1 - m), sur les valeurs
  système finales.
* Les grandeurs ``q`` sont des bornes de confiance issues du Monte-Carlo
  (``conf_field`` sur le champ, ``conf_realisations`` sur les tirages,
  ``conf_latitude`` sur les latitudes, puis réduction sur le domaine).
* Les grandeurs ``wc`` sont des pires cas analytiques : produit de la pire
  valeur de chaque contributeur, borné par la valeur Monte-Carlo.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.interpolate import RegularGridInterpolator

from .config import AXES, Config
from .data import DesyncData, Occurrence, SnrTable, StaticMTF, load_static
from .domains import depointing_deg, domain_mask
from .models import equivalent_blur, jitter_mtf, motion_mtf
from .montecarlo import MCResult, MCSettings, simulate
from .image_quality import band_indicators, fit_axis
from .integration import IntegrationTime
from .stats import weighted_lower_quantile


@dataclass(frozen=True)
class Context:
    """Point de fonctionnement d'une bande à un SZA pour un scénario."""

    band: str
    sza_deg: float
    ti_nominal_ms: float
    ti_eff_ms: float
    snr_factor: float
    freq: float
    rpe: dict[str, float]
    lf: dict[str, float]
    hf_sigma: dict[str, float]


class BudgetEngine:
    """Bilan de MTF : charge les données de la configuration et calcule bilans, balayages et cartes."""

    def __init__(self, cfg: Config, n_realisations: int | None = None):
        self.cfg = cfg
        self.desync = DesyncData.load(cfg.paths["desync"])
        self.snr = SnrTable.load(cfg.paths["snr_table"])
        occ_path = cfg.paths["occurrence"]
        self.occurrence = Occurrence.load(occ_path) if (occ_path and cfg.domain_reduction == "weighted_quantile") else None
        self.static: dict[str, StaticMTF] = {b: load_static(cfg, b, self.desync.field_shape) for b in cfg.bands}
        self.ti = IntegrationTime.load(cfg.paths["ti_table"], {b: v.ti_limit_ms for b, v in cfg.bands.items()})
        for b in cfg.bands:
            if b not in self.snr.snr:
                raise ValueError(f"table de SNR : pas de colonne pour la bande {b}")
        step = cfg.fine_step_deg
        d = self.desync
        self.pitch = np.arange(d.pitch_deg[0], d.pitch_deg[-1] + step / 2, step)
        self.roll = np.arange(d.roll_deg[0], d.roll_deg[-1] + step / 2, step)
        self.masks = {n: domain_mask(dom, self.pitch, self.roll) for n, dom in cfg.domains.items()}
        for n, m in self.masks.items():
            if not m.any():
                raise ValueError(f"domaine {n} vide sur la grille d'attitude")
        P, R = np.meshgrid(self.pitch, self.roll, indexing="ij")
        self._fine_points = np.stack([P, R], axis=-1)
        self.depointing = depointing_deg(P, R)
        self.settings = MCSettings(
            readout_time_ms=cfg.readout_time_ms,
            perturbation_freq_hz=cfg.perturbation_freq_hz,
            n_realisations=n_realisations or cfg.n_realisations,
            seed=cfg.seed,
            conf_field=cfg.conf_field,
            conf_realisations=cfg.conf_realisations,
            conf_latitude=cfg.conf_latitude,
        )
        self._cache: dict[tuple, MCResult] = {}
        # pire |vitesse de désynchronisation| par attitude grossière et par axe (sur latitudes et champ)
        self._vmax_coarse = {a: np.abs(d.rate[a]).max(axis=(0, 3, 4)) for a in AXES}

    # ------------------------------------------------------------------ outils
    def context(self, band: str, scenario: str, sza_deg: float) -> Context:
        sc = self.cfg.scenarios[scenario]
        mv = sc.microvib(band)
        return Context(
            band=band,
            sza_deg=float(sza_deg),
            ti_nominal_ms=float(self.ti.nominal(band, sza_deg)),
            ti_eff_ms=float(self.ti.effective(band, sza_deg)),
            snr_factor=float(self.ti.snr_factor(band, sza_deg)),
            freq=self.cfg.bands[band].scale,
            rpe=sc.rpe(sza_deg),
            lf=mv.lf_amplitude_px,
            hf_sigma=mv.hf_sigma_px,
        )

    def mc(self, band: str, ti_ms: float, rpe: dict, lf: dict, with_static: bool) -> MCResult:
        key = (band, round(ti_ms, 9), tuple(rpe[a] for a in AXES), tuple(lf[a] for a in AXES), with_static)
        if key not in self._cache:
            static = self.static[band].maps if with_static else None
            self._cache[key] = simulate(self.desync, self.settings, ti_ms, self.cfg.bands[band].scale, rpe, lf, static)
        return self._cache[key]

    def to_fine(self, coarse: np.ndarray) -> np.ndarray:
        """Interpolation bilinéaire depuis la grille d'attitude grossière (dimensions finales admises)."""
        f = RegularGridInterpolator((self.desync.pitch_deg, self.desync.roll_deg), coarse, method="linear")
        return f(self._fine_points)

    def _weights(self, domain: str, sza_deg: float) -> np.ndarray:
        w = self.masks[domain].astype(float)
        if self.occurrence is not None:
            w = w * self.occurrence.weights(sza_deg, self.pitch, self.roll)
            if not (w > 0).any():
                raise ValueError(f"aucune occurrence dans le domaine {domain} au SZA {sza_deg}")
        return w

    def reduce(self, domain: str, sza_deg: float, values: np.ndarray, worst: str = "low") -> float:
        """Réduit une carte d'attitude fine sur un domaine.

        ``worst='low'`` pour les grandeurs de type MTF, ``'high'`` pour les dégradations.
        """
        sign = 1.0 if worst == "low" else -1.0
        if self.occurrence is None:
            v = values[self.masks[domain]]
            return float(sign * np.nanmin(sign * v))
        w = self._weights(domain, sza_deg)
        return float(sign * weighted_lower_quantile(sign * values, w, self.cfg.domain_confidence))

    def reduce_field(self, domain: str, sza_deg: float, field_coarse: np.ndarray) -> np.ndarray:
        fine = self.to_fine(field_coarse)  # (Pf, Qf, lines, cols)
        out = np.empty(fine.shape[2:])
        for i in range(out.shape[0]):
            for j in range(out.shape[1]):
                out[i, j] = self.reduce(domain, sza_deg, fine[..., i, j])
        return out

    def _coarse_nodes(self, domain: str) -> np.ndarray:
        """Nœuds d'attitude grossiers de chaque maille contenant un point fin du domaine.

        Le pire cas sur ces nœuds majore toute valeur interpolée
        bilinéairement dans le domaine : le pire cas analytique reste
        conservatif par rapport aux cartes Monte-Carlo.
        """
        cp, cr = self.desync.pitch_deg, self.desync.roll_deg
        ip, ir = np.nonzero(self.masks[domain])
        i = np.clip(np.searchsorted(cp, self.pitch[ip], side="right") - 1, 0, cp.size - 2)
        j = np.clip(np.searchsorted(cr, self.roll[ir], side="right") - 1, 0, cr.size - 2)
        nodes = np.zeros((cp.size, cr.size), dtype=bool)
        for di in (0, 1):
            for dj in (0, 1):
                nodes[i + di, j + dj] = True
        return nodes

    def vmax(self, domain: str, axis: str) -> float:
        """Pire valeur absolue de la vitesse de désynchronisation (px/ms) sur les mailles du domaine, toutes latitudes et points de champ."""
        return float(self._vmax_coarse[axis][self._coarse_nodes(domain)].max())

    def _apply_margin(self, x):
        return x * (1.0 - self.cfg.margin)

    # ------------------------------------------------------------- bilan ponctuel
    def point_budget(self, case) -> dict:
        """Bilan complet d'un cas d'étude : ``{bande: {axe: {grandeur: valeur}}}`` et cartes."""
        cfg = self.cfg
        out: dict = {"case": case.name, "domain": case.domain, "scenario": case.scenario, "sza_deg": case.sza_deg, "bands": {}, "maps": {}}
        for band in cfg.bands:
            c = self.context(band, case.scenario, case.sza_deg)
            st = self.static[band]
            sys_mc = self.mc(band, c.ti_eff_ms, c.rpe, c.lf, True)
            dyn_mc = self.mc(band, c.ti_eff_ms, c.rpe, c.lf, False)
            zero = {a: 0.0 for a in AXES}
            des_mc = self.mc(band, c.ti_eff_ms, zero, zero, False)
            snr = float(self.snr(band, case.sza_deg)) * c.snr_factor
            res, maps = {}, {}
            for a in AXES:
                hf = float(jitter_mtf(c.hf_sigma[a], c.freq))
                sys_fine = self.to_fine(sys_mc.q_min[a]) * hf
                system_q = self.reduce(case.domain, case.sza_deg, sys_fine)
                dynamic_q = self.reduce(case.domain, case.sza_deg, self.to_fine(dyn_mc.q_min[a]))
                desync_q = self.reduce(case.domain, case.sza_deg, self.to_fine(des_mc.q_min[a]))
                nonunif = self.reduce(case.domain, case.sza_deg, self.to_fine(sys_mc.nonunif[a]), worst="high")
                blur_rpe = abs(c.rpe[a]) * c.ti_eff_ms * 1e-3
                blur_des = self.vmax(case.domain, a) * c.ti_eff_ms
                dynamic_wc = float(motion_mtf(blur_rpe + c.lf[a] + blur_des, c.freq))
                system_wc = min(st.worst(a) * dynamic_wc * hf, system_q)
                res[a] = {
                    "ti_nominal_ms": c.ti_nominal_ms,
                    "ti_eff_ms": c.ti_eff_ms,
                    "freq_cy_per_px": c.freq,
                    "rpe_px_per_s": c.rpe[a],
                    "blur_rpe_px": blur_rpe,
                    "blur_lf_px": c.lf[a],
                    "blur_desync_max_px": blur_des,
                    "blur_desync_equiv_px": equivalent_blur(desync_q, c.freq),
                    "hf_sigma_px": c.hf_sigma[a],
                    "static_wc": st.worst(a),
                    "static_q": st.quantile(a, cfg.conf_field),
                    "static_nonunif_pct": 100 * st.non_uniformity(a),
                    "dynamic_wc": dynamic_wc,
                    "dynamic_q": dynamic_q,
                    "desync_q": desync_q,
                    "hf_mtf": hf,
                    "system_wc": system_wc,
                    "system_q": system_q,
                    "system_wc_margin": self._apply_margin(system_wc),
                    "system_q_margin": self._apply_margin(system_q),
                    "system_nonunif_pct": 100 * nonunif,
                    "snr": snr,
                    "fom_wc": self._apply_margin(system_wc) * snr,
                    "fom_q": self._apply_margin(system_q) * snr,
                }
                attitude = np.where(self.masks[case.domain], self._apply_margin(sys_fine), np.nan)
                field = self._apply_margin(self.reduce_field(case.domain, case.sza_deg, sys_mc.field[a]) * hf)
                maps[a] = {"attitude": attitude, "field": field}
            if cfg.quality is not None:
                self._add_quality(band, c, res, snr, st, info_density=True)
            out["bands"][band] = res
            out["maps"][band] = maps
        return out

    # ------------------------------------------------------- indicateurs globaux
    def _sweep_quality_keys(self) -> list[str]:
        qc = self.cfg.quality
        keys = ["rer", "h"]
        if "mtf_min" in self.cfg.requirements and "snr_min" in self.cfg.requirements:
            keys.append("req_ratio")
        if qc.gsd_m:
            keys += ["niirs_giqe5", "niirs_giqe4"]
        return keys

    def _add_quality(self, band: str, c: Context, res: dict, snr: float, st: StaticMTF, info_density: bool) -> None:
        """Ajoute à ``res[axe]`` les indicateurs globaux des voies quantile (``_q``) et pire cas (``_wc``).

        Les grandeurs de bande (NIIRS, densité d'information) sont recopiées
        sur les deux axes.
        """
        cfg = self.cfg
        q = cfg.quality.q[band]
        for p in ("q", "wc"):
            models = {}
            for a in AXES:
                static = res[a].get(f"static_{p}")
                if static is None:
                    static = st.quantile(a, cfg.conf_field) if p == "q" else st.worst(a)
                models[a] = fit_axis(static, res[a][f"system_{p}_margin"], c.hf_sigma[a], c.freq, q)
            ind = band_indicators(cfg.quality, band, c.freq, snr, models,
                                  {a: res[a][f"system_{p}_margin"] for a in AXES}, cfg.requirements, info_density)
            for a in AXES:
                m = models[a]
                res[a][f"otf_sigma_static_px_{p}"] = m.sigma_static_px
                res[a][f"otf_blur_equiv_px_{p}"] = m.blur_equiv_px
                res[a][f"otf_clipped_{p}"] = m.clipped
                for k, v in ind["axes"][a].items():
                    res[a][f"{k}_{p}"] = v
                for k, v in ind["band"].items():
                    res[a][f"{k}_{p}"] = v

    # -------------------------------------------------------------------- balayage
    def mc_nodes(self) -> np.ndarray:
        """Nœuds de SZA où le Monte-Carlo tourne pour les balayages (Ti et RPE exacts à chaque nœud)."""
        cfg = self.cfg
        lo, hi = cfg.sweep_sza_deg[0], cfg.sweep_sza_deg[-1]
        nodes = np.arange(lo, hi, cfg.sweep_mc_step_deg)
        return np.unique(np.append(nodes, hi))

    def _sza_stack(self, band: str, scenario: str):
        """MTF système (avec HF, sans marge) et non-uniformité sur la grille d'attitude fine, à chaque nœud de SZA."""
        nodes = self.mc_nodes()
        q = {a: [] for a in AXES}
        u = {a: [] for a in AXES}
        for s in nodes:
            c = self.context(band, scenario, s)
            r = self.mc(band, c.ti_eff_ms, c.rpe, c.lf, True)
            for a in AXES:
                q[a].append(self.to_fine(r.q_min[a]) * float(jitter_mtf(c.hf_sigma[a], c.freq)))
                u[a].append(self.to_fine(r.nonunif[a]))
        return nodes, {a: np.array(q[a]) for a in AXES}, {a: np.array(u[a]) for a in AXES}

    @staticmethod
    def _interp_nodes(nodes: np.ndarray, stack: np.ndarray, x: float) -> np.ndarray:
        if x < nodes[0] - 1e-9 or x > nodes[-1] + 1e-9:
            raise ValueError(f"SZA {x} hors des nœuds Monte-Carlo [{nodes[0]}, {nodes[-1]}]")
        if nodes.size == 1:
            return stack[0]
        k = int(np.clip(np.searchsorted(nodes, x) - 1, 0, len(nodes) - 2))
        w = (x - nodes[k]) / (nodes[k + 1] - nodes[k])
        return (1 - w) * stack[k] + w * stack[k + 1]

    def sweep(self, domain: str, scenario: str) -> dict:
        """MTF et FoM en fonction du SZA : ``{bande: {axe: {grandeur: tableau}}}``."""
        cfg = self.cfg
        sza = np.array(cfg.sweep_sza_deg)
        out = {"sza_deg": sza, "bands": {}}
        for band in cfg.bands:
            nodes, q, u = self._sza_stack(band, scenario)
            keys = ["ti_eff_ms", "system_q_margin", "system_wc_margin", "nonunif_pct", "snr", "fom_q", "fom_wc"]
            if cfg.quality is not None:
                keys += [f"{k}_{p}" for p in ("q", "wc") for k in self._sweep_quality_keys()]
            res = {a: {k: np.full(sza.size, np.nan) for k in keys} for a in AXES}
            for i, s in enumerate(sza):
                c = self.context(band, scenario, s)
                snr = float(self.snr(band, s)) * c.snr_factor
                for a in AXES:
                    sys_q = self.reduce(domain, s, self._interp_nodes(nodes, q[a], s))
                    nonunif = self.reduce(domain, s, self._interp_nodes(nodes, u[a], s), worst="high")
                    blur = abs(c.rpe[a]) * c.ti_eff_ms * 1e-3 + c.lf[a] + self.vmax(domain, a) * c.ti_eff_ms
                    hf = float(jitter_mtf(c.hf_sigma[a], c.freq))
                    sys_wc = min(self.static[band].worst(a) * float(motion_mtf(blur, c.freq)) * hf, sys_q)
                    r = res[a]
                    r["ti_eff_ms"][i] = c.ti_eff_ms
                    r["system_q_margin"][i] = self._apply_margin(sys_q)
                    r["system_wc_margin"][i] = self._apply_margin(sys_wc)
                    r["nonunif_pct"][i] = 100 * nonunif
                    r["snr"][i] = snr
                    r["fom_q"][i] = self._apply_margin(sys_q) * snr
                    r["fom_wc"][i] = self._apply_margin(sys_wc) * snr
                if cfg.quality is not None:
                    point = {a: {"static_q": self.static[band].quantile(a, cfg.conf_field), "static_wc": self.static[band].worst(a),
                                 "system_q_margin": res[a]["system_q_margin"][i], "system_wc_margin": res[a]["system_wc_margin"][i],
                                 "hf_sigma_px": c.hf_sigma[a]} for a in AXES}
                    self._add_quality(band, c, point, snr, self.static[band], info_density=False)
                    for a in AXES:
                        for k in keys:
                            if k in point[a] and k in res[a]:
                                res[a][k][i] = point[a][k]
            out["bands"][band] = res
        return out

    # ------------------------------------------------------ carte SZA × dépointage
    def depointing_map(self, domain: str, scenario: str, band: str, step_deg: float = 1.0) -> dict:
        """Pire MTF (marge incluse) par (SZA, classe de dépointage) sur le domaine.

        Chaque attitude du domaine est rangée dans sa propre classe de
        dépointage ; la valeur d'une classe est le minimum sur ses attitudes.
        """
        cfg = self.cfg
        sza = np.array(cfg.sweep_sza_deg)
        mask = self.masks[domain]
        edges = np.arange(0.0, self.depointing[mask].max() + step_deg, step_deg)
        centers = 0.5 * (edges[1:] + edges[:-1])
        idx = np.digitize(self.depointing, edges) - 1
        nodes, q, _ = self._sza_stack(band, scenario)
        mtf = {a: np.full((sza.size, centers.size), np.nan) for a in AXES}
        fom = {a: np.full((sza.size, centers.size), np.nan) for a in AXES}
        for i, s in enumerate(sza):
            snr = float(self.snr(band, s)) * float(self.ti.snr_factor(band, s))
            for a in AXES:
                m = self._apply_margin(self._interp_nodes(nodes, q[a], s))
                for k in range(centers.size):
                    sel = mask & (idx == k)
                    if sel.any():
                        mtf[a][i, k] = m[sel].min()
                fom[a][i] = mtf[a][i] * snr
        return {"sza_deg": sza, "depointing_deg": centers, "mtf": mtf, "fom": fom}
