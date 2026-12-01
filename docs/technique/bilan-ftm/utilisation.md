# Bilan de MTF : utilisation

## 8. Utilisation et lecture du bilan

### 8.1 API

```python
from eoqual.measure.budget import BudgetEngine, load_config, write_fictive_dataset

cfg_path = write_fictive_dataset("demo")        # jeu fictif + config.jsonc
eng = BudgetEngine(load_config(cfg_path))       # n_realisations=... pour remplacer la config
b = eng.point_budget(eng.cfg.study_cases[0])    # {bande: {axe: {grandeur: valeur}}} et cartes
sw = eng.sweep("domaine_A", "S1")               # grandeurs en fonction du SZA
dm = eng.depointing_map("domaine_A", "S1", "B1")  # carte SZA × dépointage
```

Les sorties tabulaires sont écrites par `eoqual.measure.budget.report`
(`write_point_budget_csv`, `write_sweep_csv`, `write_json`, `summary`) et
les figures HTML par `eoqual.measure.budget.plots`, qui demande l'extra
`plot` (plotly).

### 8.2 Ligne de commande

```bash
eoqual-measure-budget demo --out demo                  # jeu fictif + config.jsonc
eoqual-measure-budget run --config demo/config.jsonc   # bilans, balayages, cartes
eoqual-measure-budget run --config c.jsonc --realisations 2000 --out sorties/
eoqual-measure-budget run --config c.jsonc --no-sweep --no-plots
```

`python -m eoqual.measure.budget` est équivalent. Sans `--out`, les sorties
vont dans le dossier `output.dir` de la configuration.

### 8.3 Configuration et données

Tous les paramètres sont lus dans un fichier JSONC (JSON avec commentaires
et virgules finales tolérées). Le fichier d'exemple
[`config_exemple.jsonc`](https://github.com/EOQual/eoqual-measure/blob/main/src/eoqual/measure/budget/config_exemple.jsonc)
documente chaque champ ; les chemins de données y sont relatifs au fichier.

| Fichier | Contenu |
|---|---|
| `static_mtf/<bande>_<axe>.csv` | cartes de MTF statique `[ligne, colonne]` à la fréquence d'étude |
| `desync.npz` | vitesses de désynchronisation (px/ms) `[latitude, tangage, roulis, ligne, colonne]` |
| `snr_vs_sza.csv` | SNR par bande en fonction du SZA, au temps d'intégration nominal |
| `ti_vs_sza.csv` | temps d'intégration nominal par bande en fonction du SZA |
| `occurrence.npz` | occurrences d'acquisition (réduction pondérée du domaine) |

La section optionnelle `quality` active les indicateurs globaux (§ 9.6) :
`q` (Q par bande, obligatoire), `gsd_m` et `giqe_snr_factor` (GIQE),
`mtfc_kernel` (noyau de rehaussement de la GIQE 4) et `scene` (spectre de
scène de la densité d'information). `requirements.snr_min`, avec `mtf_min`,
donne le ratio aux exigences.

`write_fictive_dataset` écrit un jeu **fictif** mais réaliste, à graine
fixe : aucune valeur ne décrit un instrument réel. Il sert aux tests, aux
exemples et aux figures de cette documentation.

### 8.4 Grandeurs du bilan ponctuel

| Colonne | Définition |
|---|---|
| `static_wc`, `static_q` | min et borne basse de la carte statique |
| `dynamic_q` | Monte-Carlo sans statique ni gigue HF, réduit sur le domaine |
| `dynamic_wc` | $\lvert\operatorname{sinc}\big((R T_i + d_{\mathrm{BF}} + v_{\max} T_i) f\big)\rvert$ |
| `desync_q`, `blur_desync_equiv_px` | Monte-Carlo désynchronisation seule, et son filé équivalent (§ 3.3) |
| `system_q` | Monte-Carlo complet (statique incluse) × $\mathrm{MTF}_{\mathrm{HF}}$, réduit sur le domaine |
| `system_wc` | $\min\big(\min\mathrm{MTF}_{\mathrm{stat}}\cdot \mathrm{dynamic\_wc}\cdot\mathrm{MTF}_{\mathrm{HF}},\ \mathrm{system\_q}\big)$ |
| `*_margin` | × $(1-m)$ |
| `system_nonunif_pct` | borne haute de $u$, puis pire attitude |
| `snr`, `fom_*` | SNR(SZA) × facteur de limitation ; FoM = MTF avec marge × SNR (§ 9) |
| `otf_*`, `rer_*`, `h_*`, `req_ratio_*`, `niirs_*`, `info_density_*` | indicateurs globaux, voies quantile et pire cas, si la section `quality` est présente (§ 9.6) |

### 8.5 Fichiers produits

- `budget_<cas>.csv` et `budgets.json` : bilans ponctuels complets ;
- `sweep_<domaine>_<scénario>.csv` et `.html` : MTF et FoM en fonction du SZA ;
- `case_<cas>_attitude.html` et `case_<cas>_field.html` : MTF dans le
  domaine (tangage × roulis) et dans le champ (pire attitude par point de
  champ) ;
- `quality_<domaine>_<scénario>.html` : NIIRS (GIQE 5 et 4) et RER par axe en
  fonction du SZA, si la section `quality` est présente ; les colonnes
  correspondantes sont dans `sweep_<domaine>_<scénario>.csv` ;
- `depointing_<domaine>_<scénario>_<bande>.html` : cartes SZA × dépointage.
  Chaque attitude est rangée dans sa propre classe de dépointage, et la
  valeur d'une classe est le minimum sur ses attitudes.

Les figures sont des pages Plotly interactives ; elles partagent le fichier
`plotly.min.js` du même dossier et s'ouvrent sans connexion.
