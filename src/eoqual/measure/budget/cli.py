"""Ligne de commande du bilan de MTF : ``eoqual-measure-budget``.

Usage
-----
::

    eoqual-measure-budget demo --out demo                 # jeu fictif + config.jsonc
    eoqual-measure-budget run --config demo/config.jsonc  # bilans, balayages, cartes
    eoqual-measure-budget run --config c.jsonc --realisations 2000 --out sorties/
    eoqual-measure-budget run --config c.jsonc --no-sweep --no-plots

Les figures HTML demandent l'extra ``plot`` (plotly).
"""

from __future__ import annotations

import argparse
import time
from pathlib import Path

from . import report
from .config import load_config
from .engine import BudgetEngine
from .fictive import write_fictive_dataset


def run(args) -> None:
    """Bilans ponctuels, balayages en SZA et cartes, écrits dans le dossier de sortie."""
    cfg = load_config(args.config)
    out = Path(args.out).resolve() if args.out else (cfg.output_dir or Path.cwd())
    out.mkdir(parents=True, exist_ok=True)
    plots = None
    if not args.no_plots:
        from . import plots
    t0 = time.perf_counter()
    eng = BudgetEngine(cfg, n_realisations=args.realisations)

    budgets = []
    for case in cfg.study_cases:
        b = eng.point_budget(case)
        budgets.append(b)
        report.write_point_budget_csv(b, out / f"budget_{case.name}.csv")
        print(report.summary(b), end="\n\n")
        if plots:
            plots.plot_case_maps(b, eng.pitch, eng.roll, out / f"case_{case.name}_attitude.html", out / f"case_{case.name}_field.html")
    report.write_json(budgets, out / "budgets.json")

    if not args.no_sweep:
        for d in cfg.sweep_domains:
            for s in cfg.sweep_scenarios:
                sw = eng.sweep(d, s)
                report.write_sweep_csv(sw, out / f"sweep_{d}_{s}.csv")
                if plots:
                    plots.plot_sweep(sw, d, s, cfg.requirements, out / f"sweep_{d}_{s}.html")
                    plots.plot_quality_sweep(sw, d, s, out / f"quality_{d}_{s}.html")
                    for band in cfg.bands:
                        dm = eng.depointing_map(d, s, band)
                        plots.plot_depointing(dm, d, s, band, cfg.requirements.get("mtf_min"), out / f"depointing_{d}_{s}_{band}.html")
    print(f"Sorties écrites dans {out} ({time.perf_counter() - t0:.1f} s, {len(eng._cache)} simulations Monte-Carlo)")


def demo(args) -> None:
    """Écrit le jeu de données fictif et sa configuration."""
    cfg = write_fictive_dataset(args.out)
    print(f"Jeu fictif écrit dans {cfg.parent} ; lancer : eoqual-measure-budget run --config {cfg}")


def main(argv=None) -> None:
    p = argparse.ArgumentParser(prog="eoqual-measure-budget", description="Bilan de MTF d'un imageur matriciel")
    sub = p.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="bilans ponctuels, balayages en SZA, cartes")
    r.add_argument("--config", required=True, help="fichier de configuration JSONC")
    r.add_argument("--out", help="dossier de sortie (défaut : output.dir du fichier de configuration)")
    r.add_argument("--realisations", type=int, help="nombre de tirages Monte-Carlo (remplace la configuration)")
    r.add_argument("--no-plots", action="store_true", help="pas de figures HTML")
    r.add_argument("--no-sweep", action="store_true", help="bilans ponctuels seuls")
    r.set_defaults(func=run)
    d = sub.add_parser("demo", help="écrit le jeu de données fictif et sa configuration")
    d.add_argument("--out", required=True, help="dossier de destination")
    d.set_defaults(func=demo)
    args = p.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
