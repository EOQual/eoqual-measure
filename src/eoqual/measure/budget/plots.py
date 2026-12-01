"""Figures Plotly interactives (HTML), extra ``plot``. Un ``plotly.min.js`` partagé par dossier de sortie."""

from __future__ import annotations

from pathlib import Path

import numpy as np

try:
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots
except ImportError as exc:  # pragma: no cover
    raise ImportError("les figures du bilan demandent plotly : pip install 'eoqual-measure[plot]'") from exc

from .config import AXES

# Ordre catégoriel fixe (la couleur suit la bande, jamais son rang).
SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
# Rampe séquentielle à une teinte, clair -> foncé (MTF plus haute = plus foncé).
SEQUENTIAL = [
    [0.0, "#cde2fb"], [0.17, "#9ec5f4"], [0.33, "#6da7ec"], [0.5, "#3987e5"],
    [0.67, "#256abf"], [0.83, "#184f95"], [1.0, "#0d366b"],
]
TEXT = "#0b0b0b"
MUTED = "#52514e"
GRID = "#e4e3df"
SURFACE = "#fcfcfb"


def band_colors(bands) -> dict[str, str]:
    return {b: SERIES[i % len(SERIES)] for i, b in enumerate(bands)}


def _layout(fig: go.Figure, title: str, height: int) -> go.Figure:
    fig.update_layout(
        title=dict(text=title, font=dict(size=16, color=TEXT)),
        height=height,
        template="plotly_white",
        paper_bgcolor=SURFACE,
        plot_bgcolor=SURFACE,
        font=dict(family="Inter, Helvetica, Arial, sans-serif", size=12, color=MUTED),
        hoverlabel=dict(bgcolor="white", font_color=TEXT),
        margin=dict(l=70, r=40, t=80, b=60),
    )
    fig.update_xaxes(gridcolor=GRID, zeroline=False, linecolor=GRID)
    fig.update_yaxes(gridcolor=GRID, zeroline=False, linecolor=GRID)
    return fig


def _write(fig: go.Figure, path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.write_html(path, include_plotlyjs="directory", full_html=True)
    return path


def plot_sweep(sweep: dict, domain: str, scenario: str, requirements: dict, path: Path) -> Path:
    """MTF et FoM en fonction du SZA : lignes = grandeur, colonnes = axe, une courbe par bande."""
    sza = sweep["sza_deg"]
    bands = list(sweep["bands"])
    colors = band_colors(bands)
    fig = make_subplots(
        rows=2, cols=2, shared_xaxes=True, horizontal_spacing=0.08, vertical_spacing=0.1,
        subplot_titles=[f"MTF système {a} (marge incluse)" for a in AXES] + [f"FoM {a}" for a in AXES],
    )
    for col, a in enumerate(AXES, start=1):
        for b in bands:
            r = sweep["bands"][b][a]
            show = col == 1
            for row, key, wc in ((1, "system_q_margin", False), (1, "system_wc_margin", True), (2, "fom_q", False), (2, "fom_wc", True)):
                fig.add_trace(
                    go.Scatter(
                        x=sza, y=r[key], mode="lines", name=f"{b} — {'pire cas' if wc else 'quantile'}",
                        legendgroup=f"{b}-{wc}", showlegend=show and row == 1,
                        line=dict(color=colors[b], width=2, dash="dot" if wc else "solid"),
                        customdata=np.stack([r["ti_eff_ms"], r["snr"], r["nonunif_pct"]], axis=-1),
                        hovertemplate=(f"<b>{b} {a}</b> {'pire cas' if wc else 'quantile'}<br>SZA %{{x:.0f}}°<br>valeur %{{y:.4f}}"
                                       "<br>Ti %{customdata[0]:.2f} ms<br>SNR %{customdata[1]:.1f}"
                                       "<br>non-unif. %{customdata[2]:.1f} %<extra></extra>"),
                    ),
                    row=row, col=col,
                )
        for row, key in ((1, "mtf_min"), (2, "fom_min")):
            v = requirements.get(key)
            if v is not None:
                fig.add_hline(y=v, line=dict(color=MUTED, width=1, dash="dash"), row=row, col=col,
                              annotation_text="exigence", annotation_font_color=MUTED, annotation_position="bottom right")
    fig.update_xaxes(title_text="SZA (°)", row=2)
    fig.update_yaxes(title_text="MTF", row=1, col=1)
    fig.update_yaxes(title_text="MTF × SNR", row=2, col=1)
    _layout(fig, f"Bilan de MTF vs SZA — domaine {domain}, scénario {scenario}", 820)
    fig.update_layout(hovermode="x unified", legend=dict(orientation="h", y=-0.12))
    return _write(fig, path)


def plot_quality_sweep(sweep: dict, domain: str, scenario: str, path: Path) -> Path | None:
    """Indicateurs globaux en fonction du SZA : NIIRS (GIQE 5 et 4) et RER par axe, une couleur par bande.

    Trait plein : voie quantile ; pointillé : pire cas. Rien n'est écrit si le
    balayage ne contient pas d'indicateurs.
    """
    bands = list(sweep["bands"])
    first = sweep["bands"][bands[0]]["ACT"]
    if "rer_q" not in first:
        return None
    sza = sweep["sza_deg"]
    colors = band_colors(bands)
    panels = []
    if "niirs_giqe5_q" in first:
        panels += [("niirs_giqe5", "ACT", "NIIRS GIQE 5"), ("niirs_giqe4", "ACT", "NIIRS GIQE 4")]
    panels += [("rer", a, f"RER {a}") for a in AXES]
    fig = make_subplots(rows=1, cols=len(panels), subplot_titles=[t for _, _, t in panels], horizontal_spacing=0.06)
    for col, (key, a, _) in enumerate(panels, start=1):
        for b in bands:
            r = sweep["bands"][b][a]
            for p, dash in (("q", None), ("wc", "dot")):
                fig.add_trace(
                    go.Scatter(x=sza, y=r[f"{key}_{p}"], mode="lines", name=f"{b} — {'quantile' if p == 'q' else 'pire cas'}",
                               legendgroup=f"{b}-{p}", showlegend=col == 1, line=dict(color=colors[b], width=2, dash=dash),
                               hovertemplate=f"<b>{b}</b> SZA %{{x:.0f}}°<br>%{{y:.3f}}<extra></extra>"),
                    row=1, col=col,
                )
    fig.update_xaxes(title_text="SZA (°)")
    _layout(fig, f"Indicateurs globaux vs SZA — domaine {domain}, scénario {scenario}", 480)
    fig.update_layout(hovermode="x unified", legend=dict(orientation="h", y=-0.25))
    return _write(fig, path)


def _heat_grid(title: str, panels: dict, x, y, xlabel: str, ylabel: str, ztitle: str, path: Path, zrange=None) -> Path:
    """``panels[(ligne, axe)] = tableau 2-D`` ; lignes = bandes, colonnes = axes."""
    rows = list(dict.fromkeys(k[0] for k in panels))
    fig = make_subplots(rows=len(rows), cols=2, subplot_titles=[f"{r} — {a}" for r in rows for a in AXES],
                        horizontal_spacing=0.1, vertical_spacing=0.06)
    for i, r in enumerate(rows, start=1):
        z_all = np.concatenate([panels[(r, a)].ravel() for a in AXES])
        lo, hi = zrange or (np.nanmin(z_all), np.nanmax(z_all))
        for j, a in enumerate(AXES, start=1):
            fig.add_trace(
                go.Heatmap(
                    z=panels[(r, a)], x=x, y=y, colorscale=SEQUENTIAL, zmin=lo, zmax=hi,
                    colorbar=dict(title=ztitle, len=0.9 / len(rows), y=1 - (i - 0.5) / len(rows), thickness=12) if j == 2 else None,
                    showscale=j == 2,
                    hovertemplate=f"{xlabel} %{{x}}<br>{ylabel} %{{y}}<br>{ztitle} %{{z:.4f}}<extra>{r} {a}</extra>",
                ),
                row=i, col=j,
            )
    fig.update_xaxes(title_text=xlabel, row=len(rows))
    fig.update_yaxes(title_text=ylabel, col=1)
    _layout(fig, title, 300 * len(rows) + 120)
    return _write(fig, path)


def plot_case_maps(budget: dict, pitch, roll, path_attitude: Path, path_field: Path) -> tuple[Path, Path]:
    """Cartes d'un cas : MTF dans le domaine (tangage × roulis) et dans le champ (pire attitude)."""
    maps = budget["maps"]
    name = budget["case"]
    att = {(b, a): maps[b][a]["attitude"].T for b in maps for a in AXES}  # rows = roll
    _heat_grid(f"MTF système (marge incluse) dans le domaine — cas {name}", att, pitch, roll,
               "tangage (°)", "roulis (°)", "MTF", path_attitude)
    fld = {(b, a): maps[b][a]["field"] for b in maps for a in AXES}
    n_lines, n_cols = next(iter(fld.values())).shape
    _heat_grid(f"MTF système dans le champ (pire attitude du domaine) — cas {name}", fld,
               np.linspace(0, 1, n_cols), np.linspace(0, 1, n_lines),
               "colonne normalisée (ACT)", "ligne normalisée (ALT, ordre de lecture)", "MTF", path_field)
    return path_attitude, path_field


def plot_depointing(dmap: dict, domain: str, scenario: str, band: str, requirement: float | None, path: Path) -> Path:
    """Carte SZA × dépointage de la MTF et de la FoM, avec l'iso-ligne de l'exigence."""
    fig = make_subplots(rows=2, cols=2, subplot_titles=[f"MTF {a}" for a in AXES] + [f"FoM {a}" for a in AXES],
                        horizontal_spacing=0.1, vertical_spacing=0.12)
    x, y = dmap["depointing_deg"], dmap["sza_deg"]
    for row, key, label in ((1, "mtf", "MTF"), (2, "fom", "FoM")):
        z_all = np.concatenate([dmap[key][a].ravel() for a in AXES])
        lo, hi = np.nanmin(z_all), np.nanmax(z_all)
        for col, a in enumerate(AXES, start=1):
            fig.add_trace(
                go.Heatmap(z=dmap[key][a], x=x, y=y, colorscale=SEQUENTIAL, zmin=lo, zmax=hi, showscale=col == 2,
                           colorbar=dict(title=label, len=0.42, y=0.79 if row == 1 else 0.21, thickness=12),
                           hovertemplate=f"dépointage %{{x:.1f}}°<br>SZA %{{y:.0f}}°<br>{label} %{{z:.4f}}<extra>{a}</extra>"),
                row=row, col=col,
            )
            if row == 1 and requirement is not None:
                fig.add_trace(
                    go.Contour(z=dmap[key][a], x=x, y=y, contours=dict(start=requirement, end=requirement, size=1, coloring="none",
                               showlabels=True, labelfont=dict(color=TEXT)),
                               line=dict(color=TEXT, width=2, dash="dash"), showscale=False, hoverinfo="skip", name="exigence"),
                    row=row, col=col,
                )
    fig.update_xaxes(title_text="dépointage (°)", row=2)
    fig.update_yaxes(title_text="SZA (°)", col=1)
    _layout(fig, f"Pire MTF par classe de dépointage — bande {band}, domaine {domain}, scénario {scenario}", 860)
    return _write(fig, path)
