"""
eoqual.measure.budget — Bilan de MTF d'un imageur matriciel.

Prédit la MTF système garantie (MTF statique × désynchronisation × dérive
de pointage × microvibrations), par bande et par axe, dans des domaines
d'attitude, en fonction de l'angle solaire zénithal (SZA), ainsi que la
figure de mérite MTF × SNR. C'est un **modèle de prédiction**, pas une
mesure : il complète la MTF mesurée par :mod:`eoqual.measure.mtf`.

Méthodes, rôle du Monte-Carlo et références : ``docs/technique/bilan-ftm/``.

Exemple
-------
>>> from eoqual.measure.budget import BudgetEngine, load_config, write_fictive_dataset
>>> cfg_path = write_fictive_dataset("demo")          # jeu fictif + config.jsonc
>>> eng = BudgetEngine(load_config(cfg_path))
>>> b = eng.point_budget(eng.cfg.study_cases[0])      # bilan ponctuel
>>> sw = eng.sweep("domaine_A", "S1")                  # balayage en SZA

En ligne de commande (extra ``plot`` pour les figures HTML) :
``eoqual-measure-budget demo --out demo`` puis
``eoqual-measure-budget run --config demo/config.jsonc``.
"""

from .config import AXES, Config, load_config
from .engine import BudgetEngine
from .fictive import write_fictive_dataset

__all__ = ["AXES", "BudgetEngine", "Config", "load_config", "write_fictive_dataset"]
