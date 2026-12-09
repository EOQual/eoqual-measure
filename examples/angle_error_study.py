"""
Erreur de MTF en fonction de la précision de l'angle : bord incliné et pont.

Produit les tableaux de docs/technique/mtf/choix.md (§9.16) et
docs/technique/mtf/pont.md (§13.5) :

1. erreur relative de la MTF à 0,25 cycle/pixel et à Nyquist quand l'angle
   estimé est faussé de δ (paramètre ``angle_bias_deg``), pour deux
   longueurs de cible, comparée à la prédiction sinc(f·L·tan δ) ;
2. précision de l'angle réellement atteinte par chaque méthode (écart-type
   sur des tirages bruités, SNR 100), et erreur de MTF qui en résulte.

Usage : python examples/angle_error_study.py [--quick]
"""
from __future__ import annotations

import argparse

import numpy as np

from eoqual.measure.mtf import measure_mtf
from eoqual.measure.mtf.bridge import measure_mtf_bridge
from eoqual.measure.synthetic import SyntheticSlantedEdge
from eoqual.measure.synthetic.bridge import SyntheticBridge

SIGMA = 0.5        # PSF optique gaussienne (pixels)
ANGLE = 6.0        # orientation des cibles (degrés)
F = (0.25, 0.5)


def edge_image(rows: int, noise: float, seed: int):
    edge = SyntheticSlantedEdge(nx=64, ny=rows, angle_deg=ANGLE, psf_type="gaussian", sigma_psf=SIGMA,
                                noise_type="gaussian" if noise else "none", noise_level=noise, seed=seed)
    img = edge.generate_image()
    return img, edge


def edge_mtf(img, bias: float):
    from eoqual.measure.mtf.slanted_edge import EsfLsfMTFEstimator, SlantedEdgePreprocessor
    est = EsfLsfMTFEstimator(esf_model="numeric")
    est._builder.angle_bias_deg = bias
    res = est.estimate(SlantedEdgePreprocessor().preprocess(img), oversample_factor=4)
    return res


def bridge(rows: int, noise: float, seed: int) -> SyntheticBridge:
    return SyntheticBridge(shape=(rows, 48), width=3.0, angle_deg=ANGLE, sigma_optics=SIGMA,
                           noise_sigma=noise, seed=seed)


def table_bias(lengths, biases) -> None:
    print("\n### Erreur relative de la MTF selon l'erreur d'angle δ (sans bruit)\n")
    print("| Longueur L (px) | δ (°) | L·tan δ (px) | prédiction à 0,25 / Nyquist | bord : 0,25 / Nyquist | pont : 0,25 / Nyquist |")
    print("|---|---|---|---|---|---|")
    for rows in lengths:
        img_e, edge = edge_image(rows, 0.0, 0)
        sb = bridge(rows, 0.0, 0)
        img_b = sb.generate()
        for b in biases:
            spread = rows * np.tan(np.radians(b))
            pred = [abs(np.sinc(f * spread)) - 1 for f in F]
            re = edge_mtf(img_e, b)
            ev = [re.value_at(f) / float(edge.mtf_theoretical(f)) - 1 for f in F]
            rb = measure_mtf_bridge(img_b + 1e-3 * np.random.default_rng(1).standard_normal(img_b.shape),
                                    angle_bias_deg=b, n_boot=3)
            bv = [rb.value_at(f) / float(sb.mtf_true(f)) - 1 for f in F]

            def fmt(v):
                return " / ".join("n. m." if not np.isfinite(x) else f"{x:+.1%}" for x in v)
            print(f"| {rows} | {b:g} | {spread:.2f} | {fmt(pred)} | {fmt(ev)} | {fmt(bv)} |")


def table_precision(lengths, draws) -> None:
    print("\n### Précision de l'angle atteinte (SNR 100, tirages bruités)\n")
    print("| Longueur L (px) | méthode | écart-type de l'angle (°) | L·tan(σ_θ) (px) | erreur attendue à Nyquist |")
    print("|---|---|---|---|---|")
    for rows in lengths:
        for name in ("bord", "pont"):
            ang = []
            for k in range(draws):
                if name == "bord":
                    img, _ = edge_image(rows, 0.01, 100 + k)  # contraste 1, bruit 0,01
                    r = measure_mtf(img, "esf_lsf", esf_model="numeric")
                    ang.append(np.degrees(r.theta_rad))
                else:
                    sb = bridge(rows, 1.0, 100 + k)          # contraste 100, bruit 1
                    ang.append(measure_mtf_bridge(sb.generate(), n_boot=3).angle_deg)
            s = float(np.std(ang, ddof=1))
            spread = rows * np.tan(np.radians(s))
            print(f"| {rows} | {name} | {s:.4f} | {spread:.3f} | {abs(np.sinc(0.5 * spread)) - 1:+.2%} |")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args()
    lengths = (64, 128)
    biases = (0, 0.05, 0.1, 0.2, 0.5) if a.quick else (0, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0)
    table_bias(lengths, biases)
    table_precision(lengths, 10 if a.quick else 40)


if __name__ == "__main__":
    main()
