"""Figures SVG du bilan de MTF (docs/technique/bilan-ftm/), sans dépendance de tracé.

    python examples/budget_figures.py [--out docs/technique/figures]

Valeurs illustratives, sauf budget_domaines (configuration d'exemple du
paquet) et budget_tirages_histogramme (noyau Monte-Carlo du paquet).
"""

from __future__ import annotations

import argparse
from pathlib import Path
from xml.sax.saxutils import escape

import numpy as np

from eoqual.measure.budget.config import load_config
from eoqual.measure.budget.data import DesyncData
from eoqual.measure.budget.fictive import write_fictive_dataset
from eoqual.measure.budget.models import jitter_mtf, motion_mtf
from eoqual.measure.budget.montecarlo import MCSettings, draw_pointing
from eoqual.measure.budget.stats import lower_quantile

ROOT = Path(__file__).resolve().parent.parent

S1, S2, S3, S4 = "#2a78d6", "#eb6834", "#1baf7a", "#eda100"
TEXT, MUTED, GRID, SURFACE, LIGHT = "#0b0b0b", "#52514e", "#e4e3df", "#fcfcfb", "#cde2fb"
FONT = "Helvetica, Arial, sans-serif"


class Svg:
    def __init__(self, w: int, h: int):
        self.w, self.h, self.items = w, h, []

    def add(self, s: str):
        self.items.append(s)

    def text(self, x, y, s, size=13, color=TEXT, anchor="start", weight="normal", rotate=None):
        tr = f' transform="rotate({rotate} {x:.1f} {y:.1f})"' if rotate else ""
        self.add(f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{color}" text-anchor="{anchor}" '
                 f'font-weight="{weight}" font-family="{FONT}"{tr}>{escape(s)}</text>')

    def line(self, x1, y1, x2, y2, color=MUTED, width=1.0, dash=None):
        d = f' stroke-dasharray="{dash}"' if dash else ""
        self.add(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{color}" stroke-width="{width}"{d}/>')

    def rect(self, x, y, w, h, fill, stroke="none", rx=4, opacity=1.0):
        self.add(f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="{rx}" fill="{fill}" '
                 f'stroke="{stroke}" fill-opacity="{opacity}"/>')

    def path(self, pts, color, width=2.0, dash=None, fill="none", opacity=1.0):
        d = " ".join(("M" if i == 0 else "L") + f"{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        close = " Z" if fill != "none" else ""
        self.add(f'<path d="{d}{close}" fill="{fill}" fill-opacity="{opacity}" stroke="{color}" stroke-width="{width}" '
                 f'stroke-linejoin="round"{da}/>')

    def arrow(self, x1, y1, x2, y2):
        self.line(x1, y1, x2, y2, MUTED, 1.5)
        a = np.arctan2(y2 - y1, x2 - x1)
        p = [(x2, y2), (x2 - 9 * np.cos(a - 0.4), y2 - 9 * np.sin(a - 0.4)), (x2 - 9 * np.cos(a + 0.4), y2 - 9 * np.sin(a + 0.4))]
        self.path(p, MUTED, 1, fill=MUTED)

    def save(self, path: Path):
        body = "\n".join(self.items)
        path.write_text(f'<svg xmlns="http://www.w3.org/2000/svg" width="{self.w}" height="{self.h}" '
                        f'viewBox="0 0 {self.w} {self.h}">\n<rect width="100%" height="100%" fill="{SURFACE}"/>\n{body}\n</svg>\n',
                        encoding="utf-8")


class Axes:
    """Axes linéaires dans un cadre en pixels."""

    def __init__(self, svg: Svg, x0, y0, w, h, xlim, ylim):
        self.s, self.x0, self.y0, self.w, self.h, self.xlim, self.ylim = svg, x0, y0, w, h, xlim, ylim

    def X(self, x):
        return self.x0 + (x - self.xlim[0]) / (self.xlim[1] - self.xlim[0]) * self.w

    def Y(self, y):
        return self.y0 + self.h - (y - self.ylim[0]) / (self.ylim[1] - self.ylim[0]) * self.h

    def frame(self, xticks, yticks, xlabel, ylabel, fmt_x="{:g}", fmt_y="{:g}"):
        s = self.s
        for t in yticks:
            s.line(self.x0, self.Y(t), self.x0 + self.w, self.Y(t), GRID)
            s.text(self.x0 - 8, self.Y(t) + 4, fmt_y.format(t), 11, MUTED, "end")
        for t in xticks:
            s.text(self.X(t), self.y0 + self.h + 18, fmt_x.format(t), 11, MUTED, "middle")
        s.line(self.x0, self.y0 + self.h, self.x0 + self.w, self.y0 + self.h, MUTED)
        s.text(self.x0 + self.w / 2, self.y0 + self.h + 40, xlabel, 12, MUTED, "middle")
        s.text(self.x0 - 48, self.y0 + self.h / 2, ylabel, 12, MUTED, "middle", rotate=-90)

    def curve(self, x, y, color, width=2.0, dash=None):
        self.s.path([(self.X(a), self.Y(b)) for a, b in zip(x, y)], color, width, dash)

    def label(self, x, y, text, color=TEXT, anchor="start", dy=-6):
        self.s.text(self.X(x), self.Y(y) + dy, text, 12, color, anchor)


# ----------------------------------------------------------------------------- figures
def fig_chaine(out: Path):
    """Chaîne de calcul."""
    s = Svg(900, 330)
    s.text(20, 28, "Chaîne de calcul du bilan", 16, TEXT, weight="bold")
    inputs = ["MTF statique (cartes de champ)", "Vitesses de désynchronisation", "Dérive de pointage (niveau)",
              "Microvibrations BF / HF", "Lois Ti(SZA), SNR(SZA)"]
    for i, t in enumerate(inputs):
        y = 50 + i * 52
        s.rect(20, y, 230, 40, "#f0efec", GRID)
        s.text(135, y + 25, t, 12, TEXT, "middle")
        s.arrow(250, y + 20, 300, 160)
    steps = [("Monte-Carlo", "par attitude et latitude :", "tirages de la dérive"),
             ("Réductions", "champ → tirages →", "latitudes (quantiles)"),
             ("Domaine", "interpolation attitude,", "pire cas ou pondéré"),
             ("Bilan", "marge, SNR, FoM,", "pire cas / quantile")]
    for i, (t1, t2, t3) in enumerate(steps):
        x = 305 + i * 150
        s.rect(x, 120, 130, 84, LIGHT, S1)
        s.text(x + 65, 145, t1, 13, TEXT, "middle", "bold")
        s.text(x + 65, 166, t2, 11, MUTED, "middle")
        s.text(x + 65, 182, t3, 11, MUTED, "middle")
        if i:
            s.arrow(x - 20, 162, x, 162)
    s.save(out / "budget_chaine.svg")


def fig_cascade(out: Path):
    """Cascade multiplicative (facteurs illustratifs)."""
    stages = [("MTF statique", 0.300), ("× désynchronisation", 0.985), ("× dérive de pointage", 0.93),
              ("× microvibrations BF", 0.975), ("× microvibrations HF", 0.97), ("× marge", 0.96)]
    s = Svg(900, 360)
    s.text(20, 28, "Le bilan est un produit : chaque contributeur retire une fraction de la MTF", 16, TEXT, weight="bold")
    s.text(20, 48, "Valeurs illustratives à la fréquence de Nyquist", 12, MUTED)
    ax = Axes(s, 230, 70, 470, 240, (0, 0.32), (0, 1))
    for t in (0, 0.1, 0.2, 0.3):
        s.line(ax.X(t), 70, ax.X(t), 310, GRID)
        s.text(ax.X(t), 328, f"{t:.1f}", 11, MUTED, "middle")
    s.text(ax.X(0.16), 350, "MTF cumulée", 12, MUTED, "middle")
    v = 1.0
    bh = 240 / len(stages)
    for i, (name, f) in enumerate(stages):
        prev = v if i else 0.0
        v = f if i == 0 else v * f
        y = 70 + i * bh + 6
        s.rect(ax.X(0), y, ax.X(v) - ax.X(0), bh - 12, S1 if i < len(stages) - 1 else "#0d366b", rx=3)
        if i:
            s.rect(ax.X(v) + 2, y, max(ax.X(prev) - ax.X(v) - 2, 1), bh - 12, S2, rx=3, opacity=0.35)
        s.text(220, y + bh / 2, name, 12, TEXT, "end")
        s.text(ax.X(prev if i else v) + 8, y + bh / 2, f"{v:.3f}" + ("" if i == 0 else f"   (facteur {f:.3f})"), 11, MUTED)
    s.save(out / "budget_cascade.svg")


def fig_modeles(out: Path):
    """MTF élémentaires en fonction de la fréquence."""
    s = Svg(900, 420)
    s.text(20, 28, "MTF élémentaires en fonction de la fréquence spatiale", 16, TEXT, weight="bold")
    ax = Axes(s, 80, 60, 600, 290, (0, 0.5), (0, 1.02))
    ax.frame([0, 0.1, 0.2, 0.3, 0.4, 0.5], [0, 0.2, 0.4, 0.6, 0.8, 1.0], "fréquence (cycles/pixel)", "MTF")
    f = np.linspace(0, 0.5, 200)
    for (lab, y, c, dash) in [
        ("filé d = 0,6 px", motion_mtf(0.6, f), S1, None),
        ("filé d = 1,2 px", motion_mtf(1.2, f), S1, "6 4"),
        ("gigue σ = 0,1 px", jitter_mtf(0.1, f), S2, None),
        ("gigue σ = 0,25 px", jitter_mtf(0.25, f), S2, "6 4"),
    ]:
        ax.curve(f, y, c, 2, dash)
        s.text(ax.X(0.5) + 8, ax.Y(y[-1]) + 4, lab, 12, TEXT)
    s.line(ax.X(0.5), ax.Y(0), ax.X(0.5), ax.Y(1.02), MUTED, 1, "3 3")
    ax.label(0.5, 1.02, "Nyquist", MUTED, "end", dy=14)
    s.save(out / "budget_modeles.svg")


def _toy_desync(n=13, v=0.012):
    shape = (1, 1, 1, n, n)
    lines = np.linspace(-1, 1, n)[:, None] * np.ones((1, n))
    rate = v * (1 + 0.25 * lines)
    return DesyncData(np.array([0.0]), np.array([0.0]), np.array([0.0]),
                      {"ACT": np.broadcast_to(rate, shape).copy(), "ALT": np.zeros(shape)})


def fig_tirages_lignes(out: Path):
    """Longueur de filé le long de la matrice pour quelques tirages de la dérive de pointage."""
    ti, R, readout, n = 6.0, 40.0, 120.0, 60
    t = np.linspace(0, readout, n)
    desync = 0.012 * (1 + 0.25 * np.linspace(-1, 1, n)) * ti
    settings = MCSettings(readout, {"ACT": (6.0, 14.0), "ALT": (6.0, 14.0)}, 3, 3, 1, 1, 1)
    f, phi = draw_pointing(settings)["ACT"]
    s = Svg(900, 420)
    s.text(20, 28, "Un tirage Monte-Carlo = une acquisition possible", 16, TEXT, weight="bold")
    s.text(20, 48, "Filé total |d| le long de la matrice : désynchronisation (déterministe) + dérive de pointage (phase et fréquence tirées)", 12, MUTED)
    ax = Axes(s, 80, 70, 600, 280, (0, readout), (0, 0.42))
    ax.frame([0, 30, 60, 90, 120], [0, 0.1, 0.2, 0.3, 0.4], "instant de lecture de la ligne (ms) — haut → bas de la matrice", "filé |d| (px)")
    ax.curve(t, desync, MUTED, 2, "6 4")
    s.text(ax.X(readout) + 8, ax.Y(desync[-1]) + 4, "désynchro seule", 12, MUTED)
    for k, c in enumerate((S1, S2, S3)):
        d = np.abs(desync + R * ti * 1e-3 * np.sin(2 * np.pi * f[k] * t * 1e-3 + phi[k]))
        ax.curve(t, d, c, 2)
        s.text(ax.X(readout) + 8, ax.Y(d[-1]) + 4, f"tirage {k + 1}", 12, TEXT)
    amp = desync.max() + R * ti * 1e-3
    s.line(ax.X(0), ax.Y(amp), ax.X(readout), ax.Y(amp), TEXT, 1, "2 3")
    ax.label(2, amp, "pire cas analytique : crête de dérive + désynchro max sur toutes les lignes", TEXT)
    s.save(out / "budget_tirages_lignes.svg")


def fig_tirages_histogramme(out: Path):
    """Distribution sur les tirages de deux statistiques de champ, avec les bornes du bilan."""
    ti, freq, R, K, n_lines = 6.0, 0.5, 40.0, 4000, 13
    st = MCSettings(120.0, {"ACT": (6.0, 14.0), "ALT": (6.0, 14.0)}, K, 11, 0.99, 0.99, 1.0)
    f_hz, phi = draw_pointing(st)["ACT"]
    t = np.linspace(0, 120.0, n_lines)
    rate = _toy_desync(n_lines).rate["ACT"][0, 0, 0]
    rpe = R * ti * 1e-3 * np.sin(2 * np.pi * f_hz[:, None] * t[None, :] * 1e-3 + phi[:, None])
    mtf = motion_mtf(rate[None] * ti + rpe[:, :, None], freq).reshape(K, -1)
    stats = [("MTF « 99 % des pixels » de l'acquisition", lower_quantile(mtf, 0.99, axis=-1), S1),
             ("MTF moyenne du champ de l'acquisition", mtf.mean(axis=-1), S3)]
    worst = float(motion_mtf(rate.max() * ti + R * ti * 1e-3, freq))
    s = Svg(900, 470)
    s.text(20, 28, "Ce que produisent les tirages : une distribution par acquisition, résumée par une borne", 16, TEXT, weight="bold")
    s.text(20, 48, f"{K} tirages de la dérive de pointage, désynchronisation fixée ; valeurs illustratives", 12, MUTED)
    lo = worst - 0.004
    hi = max(v.max() for _, v, _ in stats) + 0.002
    edges = np.linspace(lo, hi, 60)
    for k, (title, v, col) in enumerate(stats):
        h, _ = np.histogram(v, edges)
        y0 = 80 + k * 175
        ax = Axes(s, 80, y0, 560, 120, (lo, hi), (0, h.max() * 1.1))
        s.text(80, y0 - 6, title, 13, TEXT, weight="bold")
        s.line(80, y0 + 120, 640, y0 + 120, MUTED)
        for i, c in enumerate(h):
            if c:
                s.rect(ax.X(edges[i]) + 0.5, ax.Y(c), max(ax.X(edges[i + 1]) - ax.X(edges[i]) - 1, 0.5), ax.Y(0) - ax.Y(c), col, rx=1)
        b = float(lower_quantile(v, 0.99))
        s.line(ax.X(b), y0 + 120, ax.X(b), y0 + 4, TEXT, 2, "6 3")
        s.line(ax.X(worst), y0 + 120, ax.X(worst), y0 + 4, S2, 2, "2 3")
        s.text(660, y0 + 40, f"borne 99 % des tirages : {b:.4f}", 12, TEXT)
        s.text(660, y0 + 60, f"pire cas analytique : {worst:.4f}", 12, S2)
        s.text(660, y0 + 80, f"médiane : {np.median(v):.4f}", 12, MUTED)
        if k == len(stats) - 1:
            for tk in np.linspace(lo, hi, 6):
                s.text(ax.X(tk), y0 + 138, f"{tk:.3f}", 11, MUTED, "middle")
            s.text(360, y0 + 160, "MTF", 12, MUTED, "middle")
    s.save(out / "budget_tirages_histogramme.svg")


def fig_domaines(out: Path, cfg_path: Path):
    """Domaines d'utilisation dans le plan (tangage, roulis), avec les iso-dépointages (contours paramétriques)."""
    cfg = load_config(cfg_path)
    s = Svg(900, 610)
    s.text(20, 28, "Domaines d'utilisation dans le plan (tangage, roulis)", 16, TEXT, weight="bold")
    s.text(20, 48, "Valeurs de la configuration d'exemple ; tiretés : iso-dépointage", 12, MUTED)
    ax = Axes(s, 90, 70, 440, 440, (-35, 35), (-35, 35))
    ax.frame([-30, -20, -10, 0, 10, 20, 30], [-30, -20, -10, 0, 10, 20, 30], "tangage (°)", "roulis (°)")

    def iso_depointing(theta):
        p = np.linspace(-theta, theta, 241)
        r = np.degrees(np.arccos(np.clip(np.cos(np.radians(theta)) / np.cos(np.radians(p)), -1, 1)))
        return list(zip(p, r)) + list(zip(p[::-1], -r[::-1]))

    colors = [S1, S2, S3, S4]
    for k, (name, dom) in enumerate(cfg.domains.items()):
        c = colors[k % 4]
        if dom.type == "cone":
            pts = iso_depointing(dom.max_depointing_deg)
            polys = [pts]
            desc = f"cône, dépointage ≤ {dom.max_depointing_deg:g}°"
        else:
            u = np.linspace(0, 2 * np.pi, 361)
            polys = []
            for pc, rc in dom.centers_deg:
                p = pc + dom.radius_deg * np.cos(u)
                rp = rc + dom.radius_deg * np.sin(u)
                r = np.degrees(np.arctan(np.tan(np.radians(rp)) * np.cos(np.radians(p))))
                if dom.roll_abs_max_deg is not None:
                    r = np.clip(r, -dom.roll_abs_max_deg, dom.roll_abs_max_deg)
                polys.append(list(zip(p, r)))
            desc = f"disques de rayon {dom.radius_deg:g}° (tangage, roulis projeté)"
            if dom.roll_abs_max_deg is not None:
                desc += f", |roulis| ≤ {dom.roll_abs_max_deg:g}°"
        for poly in polys:
            s.path([(ax.X(a), ax.Y(b)) for a, b in poly], c, 1.5, fill=c, opacity=0.3)
        s.rect(90 + 400 * k, 572, 16, 16, c, opacity=0.6)
        s.text(112 + 400 * k, 585, f"{name} : {desc}", 12, TEXT)
    for dep in (10, 20, 30):
        s.path([(ax.X(a), ax.Y(b)) for a, b in iso_depointing(dep)], MUTED, 1, "4 4")
        s.text(ax.X(0) + 4, ax.Y(dep) - 4, f"{dep}°", 11, MUTED)
    s.text(560, 120, "Dépointage : arccos(cos p · cos r)", 12, TEXT)
    s.text(560, 142, "Roulis projeté : arctan(tan r / cos p)", 12, TEXT)
    s.text(560, 176, "Chaque attitude du domaine est évaluée ;", 12, MUTED)
    s.text(560, 194, "le bilan retient la pire (ou un quantile", 12, MUTED)
    s.text(560, 212, "pondéré par les occurrences).", 12, MUTED)
    s.save(out / "budget_domaines.svg")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--out", default=str(ROOT / "docs" / "technique" / "figures"))
    a = p.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        cfg_path = write_fictive_dataset(tmp)
        fig_chaine(out)
        fig_cascade(out)
        fig_modeles(out)
        fig_tirages_lignes(out)
        fig_tirages_histogramme(out)
        fig_domaines(out, cfg_path)
    print(f"figures écrites dans {out}")


if __name__ == "__main__":
    main()
