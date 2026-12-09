"""
Étude de la MTF sur pont : produit les tableaux de docs/technique/mtf/pont.md.

1. Faisabilité selon la GSD et la largeur du tablier (régime, Nyquist
   mesurable) : ``bridge_feasibility``.
2. Biais sans bruit selon la largeur du tablier en pixels et le
   rehaussement (domaine de validité de l'estimation de largeur).
3. Biais sans bruit selon l'orientation du pont.
4. Vérification Monte-Carlo (SNR 100) : biais et calibration des
   incertitudes du bootstrap sur des cas types, du satellite à 5 m au
   satellite métrique.

Usage : python examples/bridge_study.py [--quick]
"""
from __future__ import annotations

import argparse

import numpy as np

from eoqual.measure.mtf.bridge import bridge_feasibility, measure_mtf_bridge
from eoqual.measure.synthetic.bridge import SyntheticBridge

F = (0.25, 0.5)


def fmt(x: float) -> str:
    return "n. m." if not np.isfinite(x) else f"{x:+.1%}"


def table_feasibility() -> None:
    print("\n### Faisabilité selon la GSD (LSF de FWHM 1,3 pixel)\n")
    widths = (8, 12, 20, 30)
    print("| GSD (m) | " + " | ".join(f"tablier {w} m" for w in widths) + " |")
    print("|---|" + "---|" * len(widths))
    for gsd in (0.3, 0.5, 1.0, 2.0, 5.0, 10.0):
        cells = []
        for w in widths:
            r = bridge_feasibility(w, gsd)
            nyq = "Nyquist oui" if r["nyquist"] else "Nyquist non"
            cells.append(f"{r['width_px']:.1f} px, {r['regime']}, {nyq}")
        print(f"| {gsd:g} | " + " | ".join(cells) + " |")


def noiseless(sb: SyntheticBridge, **kw):
    img = sb.generate() + 1e-3 * np.random.default_rng(1).standard_normal(sb.shape)
    r = measure_mtf_bridge(img, n_boot=3, **kw)
    return r, [r.value_at(f) / float(sb.mtf_true(f)) - 1 for f in F]


def table_width() -> None:
    print("\n### Biais sans bruit selon la largeur du tablier (orientation 15°)\n")
    print("| Largeur (px) | sans rehaussement : 0,25 / Nyquist | largeur estimée | rehaussement a = 0,15 : 0,25 / Nyquist | largeur estimée | régime |")
    print("|---|---|---|---|---|---|")
    for w in (0.4, 0.8, 1.2, 1.5, 2.0, 3.0, 5.0, 10.0, 30.0):
        shape = (128, 48 if w < 5 else (64 if w < 20 else 96))
        out = []
        for sh in (0.0, 0.15):
            r, v = noiseless(SyntheticBridge(shape=shape, width=w, angle_deg=15, sharpening=sh, noise_sigma=0, seed=1))
            out += [f"{fmt(v[0])} / {fmt(v[1])}", f"{r.width:.2f}"]
        print(f"| {w:g} | {out[0]} | {out[1]} | {out[2]} | {out[3]} | {r.regime} |")


def table_angle() -> None:
    print("\n### Biais sans bruit selon l'orientation du pont\n")
    print("| Orientation (°) | tablier 3 px : 0,25 / Nyquist | tablier 10 px : 0,25 / Nyquist | avertissement |")
    print("|---|---|---|---|")
    for ang in (0, 3, 15, 30, 40, 45):
        out, warn = [], False
        for w in (3.0, 10.0):
            r, v = noiseless(SyntheticBridge(shape=(128, 128), width=w, angle_deg=ang, noise_sigma=0, seed=1))
            out.append(f"{fmt(v[0])} / {fmt(v[1])}")
            warn = warn or bool(r.warnings)
        print(f"| {ang} | {out[0]} | {out[1]} | {'oui' if warn else 'non'} |")


CASES = {
    "GSD 5 m, tablier 15 m (3 px)": dict(shape=(128, 48), width=3.0),
    "GSD 5 m, tablier 8 m (1,6 px)": dict(shape=(128, 48), width=1.6),
    "GSD 2 m, tablier 20 m (10 px)": dict(shape=(128, 64), width=10.0),
    "GSD 0,5 m, tablier 15 m (30 px), marquages, véhicules": dict(shape=(160, 96), width=30.0, lane_markings=3,
                                                                  vehicles_per_100px=10),
    "GSD 5 m, tablier 15 m, ombre, produit rehaussé": dict(shape=(128, 48), width=3.0, shadow_offset=3.5,
                                                          shadow_width=2.0, shadow_depth=30, sharpening=0.1),
}


def table_montecarlo(draws: int) -> None:
    print(f"\n### Vérification Monte-Carlo (SNR 100, {draws} tirages, orientation 8°)\n")
    print("| Cas | MTF vraie 0,25 / Nyquist | biais / u (0,25 ; Nyquist) | dispersion / u moyen (0,25 ; Nyquist) | largeur (moyenne ; dispersion / u) |")
    print("|---|---|---|---|---|")
    for name, kw in CASES.items():
        rows = []
        for k in range(draws):
            sb = SyntheticBridge(angle_deg=8, noise_sigma=1.0, seed=1000 + k, **kw)
            r = measure_mtf_bridge(sb.generate(), n_boot=50, seed=k)
            rows.append([r.value_at(0.25), r.uncertainty_at(0.25), r.value_at(0.5), r.uncertainty_at(0.5),
                         r.width, r.u_width])
        a = np.array(rows)
        truth = [float(sb.mtf_true(f)) for f in F]
        b, s = [], []
        for j, tr in ((0, truth[0]), (2, truth[1])):
            ok = np.isfinite(a[:, j])
            b.append((a[ok, j].mean() - tr) / a[ok, j + 1].mean())
            s.append(a[ok, j].std(ddof=1) / a[ok, j + 1].mean())
        wd = a[:, 4].std(ddof=1) / a[:, 5].mean()
        print(f"| {name} | {truth[0]:.3f} / {truth[1]:.3f} | {b[0]:+.2f} ; {b[1]:+.2f} | {s[0]:.2f} ; {s[1]:.2f} "
              f"| {a[:, 4].mean():.3f} ; {wd:.2f} |")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args()
    table_feasibility()
    table_width()
    table_angle()
    table_montecarlo(10 if a.quick else 60)


if __name__ == "__main__":
    main()
