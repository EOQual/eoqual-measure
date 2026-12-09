"""
Figures de docs/technique/mtf/pont.md (données simulées, graines fixées).

Usage : python examples/bridge_figures.py  →  docs/technique/figures/pont_*.png
"""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from eoqual.measure.mtf.bridge import bridge_feasibility, measure_mtf_bridge  # noqa: E402
from eoqual.measure.mtf.slanted_edge import EsfLsfMTFEstimator, SlantedEdgePreprocessor  # noqa: E402
from eoqual.measure.synthetic import SyntheticSlantedEdge  # noqa: E402
from eoqual.measure.synthetic.bridge import SyntheticBridge  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "docs" / "technique" / "figures"
plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.3})


def fig_principe() -> None:
    sb = SyntheticBridge(shape=(128, 48), width=3.0, angle_deg=8, shadow_offset=3.5, shadow_width=2.0,
                         shadow_depth=30, vehicles_per_100px=6, noise_sigma=1.0, seed=3)
    img = sb.generate()
    r = measure_mtf_bridge(img, n_boot=30)
    fig, ax = plt.subplots(1, 3, figsize=(10, 3.4), gridspec_kw={"width_ratios": [0.6, 1.4, 1.4]})
    ax[0].imshow(img, cmap="gray")
    ax[0].set_title("① image :\ntablier 3 px,\nombre, véhicules", fontsize=8)
    ax[0].grid(False)
    ax[0].set_xticks([])
    ax[0].set_yticks([])
    ax[1].plot(r.profile_x, r.profile_y, ".", ms=3, label="médiane par classe de ¼ px")
    ax[1].plot(r.profile_x, r.model_y, "-", lw=1.2, label="modèle : tablier − ombre, ⊗ LSF")
    ax[1].set_xlabel("distance à l'axe du pont (pixels)")
    ax[1].set_ylabel("DN (fond retiré)")
    ax[1].set_title(f"② profil projeté : largeur estimée {r.width:.2f} px\nombre à {r.shadow['offset']:+.1f} px")
    ax[1].legend(fontsize=7)
    f = r.frequency
    ax[2].plot(f, sb.mtf_true(f), "k-", lw=1, label="MTF vraie")
    ax[2].fill_between(f, r.mtf - 2 * r.u_mtf, r.mtf + 2 * r.u_mtf, alpha=0.3, label="mesure ± 2u")
    ax[2].plot(f, r.mtf, "-", lw=1.2, label="MTF mesurée")
    tgt = np.abs(np.sinc(r.width * f))
    ax[2].plot(f, tgt, ":", lw=1, label="|spectre du tablier| (sinc)")
    ax[2].axvline(0.5, color="gray", lw=0.8)
    ax[2].set_xlim(0, 1)
    ax[2].set_ylim(0, 1.05)
    ax[2].set_xlabel("fréquence (cycles par pixel)")
    ax[2].set_title("③ MTF : profil ÷ spectre du tablier,\nhors des zéros du sinc")
    ax[2].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(OUT / "pont_principe.png", dpi=150)
    plt.close(fig)


def fig_voies() -> None:
    fig, ax = plt.subplots(1, 3, figsize=(10, 3.2), sharey=True)
    for a, (w, shape, titre) in zip(ax, [(1.6, (128, 48), "tablier 1,6 px (GSD 5 m, 8 m)"),
                                         (3.0, (128, 48), "tablier 3 px (GSD 5 m, 15 m)"),
                                         (10.0, (128, 64), "tablier 10 px (GSD 2 m, 20 m)")]):
        sb = SyntheticBridge(shape=shape, width=w, angle_deg=8, noise_sigma=1.0, seed=5)
        r = measure_mtf_bridge(sb.generate(), n_boot=40)
        f = r.frequency
        a.plot(f, sb.mtf_true(f), "k-", lw=1, label="vraie")
        a.plot(f, r.mtf_pulse, "-", lw=1, label="voie pulse")
        if r.edges_used:
            a.plot(f, r.mtf_edge, "-", lw=1, label="voie bords")
        a.fill_between(f, r.mtf - 2 * r.u_mtf, r.mtf + 2 * r.u_mtf, alpha=0.25, label="combinée ± 2u")
        a.axvline(0.5, color="gray", lw=0.8)
        a.set_xlim(0, 1)
        a.set_ylim(0, 1.05)
        a.set_title(f"{titre}\nrégime : {r.regime}")
        a.set_xlabel("fréquence (cycles par pixel)")
        a.legend(fontsize=7)
    ax[0].set_ylabel("MTF")
    fig.tight_layout()
    fig.savefig(OUT / "pont_voies.png", dpi=150)
    plt.close(fig)


def fig_faisabilite() -> None:
    gsd = np.linspace(0.3, 10, 200)
    widths = np.linspace(5, 40, 200)
    G, W = np.meshgrid(gsd, widths)
    code = np.zeros_like(G)
    for i in range(G.shape[0]):
        for j in range(G.shape[1]):
            r = bridge_feasibility(W[i, j], G[i, j])
            code[i, j] = {"ligne": 0, "pulse": 1, "bords séparés": 3}[r["regime"]] + (r["regime"] == "pulse" and r["nyquist"])
    fig, ax = plt.subplots(figsize=(6.5, 3.6))
    cmap = matplotlib.colors.ListedColormap(["#d9d9d9", "#fdd49e", "#a1d99b", "#6baed6"])
    ax.pcolormesh(G, W, code, cmap=cmap, vmin=-0.5, vmax=3.5, shading="auto")
    for k, lab in enumerate(["ligne : non fiable (< 1,5 px)", "pulse, Nyquist dans un zéro du sinc",
                             "pulse, Nyquist mesurable", "bords séparés : toute la bande"]):
        ax.plot([], [], "s", color=cmap(k), ms=8, label=lab)
    ax.set_xscale("log")
    ax.set_xlabel("GSD (m)")
    ax.set_ylabel("largeur du tablier (m)")
    ax.set_title("Régime de mesure selon la GSD (LSF de FWHM 1,3 pixel)")
    ax.legend(fontsize=7, loc="upper right", framealpha=0.9)
    ax.grid(False)
    fig.tight_layout()
    fig.savefig(OUT / "pont_faisabilite.png", dpi=150)
    plt.close(fig)


def fig_angle() -> None:
    biases = np.array([0, 0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0])
    rows = 128
    edge = SyntheticSlantedEdge(nx=64, ny=rows, angle_deg=6, psf_type="gaussian", sigma_psf=0.5, noise_type="none", seed=0)
    img_e = edge.generate_image()
    frame = SlantedEdgePreprocessor().preprocess(img_e)
    curves = {}
    for name, w in (("pont 3 px", 3.0), ("pont 10 px", 10.0)):
        sb = SyntheticBridge(shape=(rows, 48 if w < 5 else 64), width=w, angle_deg=6, sigma_optics=0.5,
                             noise_sigma=0.0, seed=0)
        img = sb.generate() + 1e-3 * np.random.default_rng(1).standard_normal(sb.shape)
        curves[name] = [measure_mtf_bridge(img, angle_bias_deg=b, n_boot=2).value_at(0.5) / float(sb.mtf_true(0.5)) - 1
                        for b in biases]
    ve = []
    for b in biases:
        est = EsfLsfMTFEstimator(esf_model="numeric")
        est._builder.angle_bias_deg = b
        ve.append(est.estimate(frame, oversample_factor=4).value_at(0.5) / float(edge.mtf_theoretical(0.5)) - 1)
    fine = np.linspace(0, 1, 100)
    fig, ax = plt.subplots(figsize=(6.5, 3.6))
    ax.plot(fine, (np.abs(np.sinc(0.5 * rows * np.tan(np.radians(fine)))) - 1) * 100, "k--", lw=1,
            label="prédiction |sinc(f·L·tan δ)| − 1")
    ax.plot(biases, np.array(ve) * 100, "o-", label="bord incliné (ESF : moyenne par classe)")
    for name, v in curves.items():
        ax.plot(biases, np.array(v) * 100, "s-", label=f"{name} (médiane par classe)")
    ax.set_xlabel("erreur d'angle δ (degrés)")
    ax.set_ylabel("erreur relative de la MTF à Nyquist (%)")
    ax.set_title(f"Sensibilité à l'erreur d'angle, cible de L = {rows} pixels, sans bruit")
    ax.set_ylim(-100, 20)
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(OUT / "pont_angle.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    fig_principe()
    fig_voies()
    fig_faisabilite()
    fig_angle()
    print("figures écrites dans", OUT)
