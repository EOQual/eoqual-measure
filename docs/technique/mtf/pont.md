# MTF sur pont

Module `eoqual.measure.mtf.bridge` : fonctions `measure_mtf_bridge`,
`bridge_feasibility` et `combine_bridge_mtf` ; simulateur à vérité connue
`eoqual.measure.synthetic.SyntheticBridge`.

## 13. Mesure de MTF sur un pont sur l'eau

### 13.1 Objet

Mesurer la MTF du système en vol sur une **cible d'opportunité** : un pont
rectiligne au-dessus d'une eau homogène, **sans donnée annexe** (ni largeur
du tablier, ni image de référence plus fine, ni position connue). La
largeur, la position, l'orientation et la polarité du tablier (plus clair
ou plus sombre que l'eau) sont estimées sur l'image elle-même. La méthode
dit, d'après la GSD et la largeur du pont, si la mesure est possible et
dans quelle bande de fréquences.

Elle complète le bord incliné (chapitres 1 à 12), qui suppose une mire ou
un bord net choisi, et partage sa convention : MTF du système avant
échantillonnage, pixel compris, fréquences en cycles par pixel le long de
la normale à la cible (0,5 = Nyquist).

**Statut** : validée sur simulation (`tests/test_mtf_bridge.py`, 14 tests,
robustes sur 30 graines ; vérification Monte-Carlo des incertitudes,
`examples/bridge_study.py`). Pas encore qualifiée sur images réelles.

### 13.2 Principe et littérature

Le profil perpendiculaire au pont est la convolution de la LSF du système
par la cible, un créneau de la largeur du tablier :

    P(f) = MTF(f) · T(f),   T(f) = A · w · sinc(w f) · e^(−2iπ f c)

avec A le contraste tablier − eau, w la largeur et c la position de l'axe.
C'est la **méthode « pulse »** : la MTF est le rapport |P(f)| / |T(f)|,
valable hors des zéros de sinc(w f).

La méthode est née dans le visible. Schowengerdt et al. (1985) l'ont
appliquée aux canaux visibles de Landsat-4 TM sur le pont de San Mateo, et
Storey (2001) à ceux de Landsat 7 sur la chaussée du lac Pontchartrain
(articles non consultés, cités d'après Holmes et al. 2024 et Tilton et al.
2017). Les travaux consultés apportent :

- **Helder et Choi (2005)**, rapport NASA, simulations sur QuickBird avec
  des bâches : une largeur de cible de **3 pixels** place Nyquist sur le
  premier lobe secondaire du sinc ; la méthode pulse donne une MTF à
  Nyquist stable **dès un SNR de 50**, contre 100 pour un bord ; une erreur
  sur la largeur de la cible déforme la courbe près des zéros du sinc mais
  change peu la valeur à Nyquist.
- **Tilton et al. (2017)**, VIIRS sur la chaussée du lac Pontchartrain,
  70 scènes : position du pont tirée d'une image Landsat plus fine
  co-localisée ; LSF modèle propre à l'instrument (somme de 1 à 3
  gaussiennes) ; contrôles qualité par rangée (contraste, pic central,
  résidu) et entre dates (règle de la médiane sur les quartiles) ; contraste
  pont / eau insuffisant dans plusieurs bandes. Ils ne calculent que la
  FWHM.
- **Holmes et al. (2024)**, infrarouge thermique (Landsat 7, 8, 9,
  ECOSTRESS) sur les ponts de la baie de San Francisco : fond de l'eau
  retiré par une droite, gaussienne ajustée, FWHM corrigée de la largeur
  du pont par une table numérique ; FWHM de 1,5 à 2 fois la GSD. La LSF
  d'ECOSTRESS n'est pas gaussienne (lobes secondaires).

Ce qui change ici : pas de donnée annexe, des GSD du métrique à 10 m, et le
visible, où s'ajoutent l'**ombre portée** du tablier sur l'eau, les
véhicules, les marquages et les produits **restaurés** dont la LSF a des
lobes négatifs.

### 13.3 Mise en œuvre

![Principe : image, profil projeté et modèle, MTF](../figures/pont_principe.png)

*Figure 13.1 — Tablier de 3 pixels avec ombre portée et véhicules (SNR
100). ② Profil : médiane des pixels par classe de ¼ pixel de distance à
l'axe, et modèle ajusté (tablier moins ombre, vus par la LSF). ③ MTF
mesurée (± 2u) et vraie ; la voie pulse s'interrompt autour du zéro de
sinc(3f) à 1/3 cycle par pixel (`examples/bridge_figures.py`).*

#### 13.3.1 Chaîne de calcul

1. **Polarité et axe** : le tablier est la structure la plus contrastée ;
   son axe est l'axe principal des pixels les plus clairs (après
   inversion si le tablier est sombre), avec rejet itératif des points
   écartés. Une élongation inférieure à 3 est refusée.
2. **Affinage** : le profil modèle (§13.3.2) est ajusté tronçon par
   tronçon (8 à 16 tronçons, ceux tronqués par le bord de l'image écartés) ;
   une droite sur les positions obtenues donne l'axe et l'orientation. Une
   erreur d'orientation de 0,1° sur 128 lignes étale le profil de 0,2
   pixel : l'axe doit être précis au centième de degré (atteint :
   0,001 à 0,004°, §13.5).
3. **Profil** : distance de chaque pixel à l'axe, puis **médiane par
   classe** de 1/`oversample` pixel (¼ par défaut) sur ± (w/2 + 10) pixels.
   La médiane écarte véhicules et reflets, et rend la mesure presque
   insensible à l'erreur d'angle (§13.5).
4. **Modèle** : fond linéaire de l'eau, tablier (créneau de largeur w),
   ombre éventuelle, vus à travers une LSF paramétrique (§13.3.2), ajustés
   par moindres carrés robustes pondérés par les effectifs des classes.
5. **Deux voies de mesure** (§13.3.3), combinées fréquence par fréquence
   selon leurs incertitudes.
6. **Incertitudes** : bootstrap sur 8 à 40 tronçons du pont (50 tirages) :
   chaque tirage refait le profil, l'ajustement et les deux voies.

#### 13.3.2 Modèle du profil

LSF modèle : gaussienne (écart-type σ) ⊗ pixel ⊗ noyau `[−a, 1+2a, −a]` au
pas du pixel. Le paramètre `a` décrit le rehaussement d'un produit
restauré (a > 0, lobes négatifs) ; il n'est libéré que s'il améliore
nettement l'ajustement (critère BIC, écart de 10), car sur un tablier
étroit il se compense avec la largeur.

L'**ombre** est une bande sombre parallèle, sur l'eau, d'un seul côté du
tablier. Elle est paramétrée par son écart au bord du tablier (≥ 0), ce
qui interdit qu'elle chevauche le tablier : sans cette contrainte,
l'ajustement trouve parfois un tablier élargi et une ombre qui le recouvre
en partie (biais de 5u à 0,25 cycle par pixel). Elle n'est retenue que si
elle améliore nettement l'ajustement **et** si le creux résiduel est
dissymétrique : le lobe négatif d'un rehaussement creuse les deux côtés,
une ombre un seul.

#### 13.3.3 Deux voies

- **Voie pulse** : |P(f)| / |T(f)|, conservée où |T(f)| dépasse
  `min_target` = 0,2 fois son maximum. Le profil est décomposé en modèle
  ajusté + résidu : la TF du modèle est exacte (T·H), seule celle du résidu
  est calculée sur les classes. La MTF reste celle des données (la TF est
  linéaire), sans l'erreur d'échantillonnage des classes sur la partie
  dominante (jusqu'à 4 % à Nyquist avant cette décomposition).
- **Voie bords** : si le tablier est assez large (w/2 ≥ 3·σ_eff + 1, avec
  σ_eff² = σ² + 1/12), chaque rive est un bord. Sa LSF est la dérivée du
  profil, fenêtrée autour de la rive : fenêtre courte côté tablier (support
  de la LSF, pour ne pas capter marquages et véhicules), plus longue côté
  eau. Même décomposition modèle + résidu. Cette voie couvre toute la bande,
  zéros du sinc compris.

`combine_bridge_mtf` combine plusieurs mesures (ponts de largeurs
différentes, tronçons, dates) par moyenne pondérée en 1/u² : des tabliers
de largeurs différentes comblent les zéros du sinc les uns des autres.

#### 13.3.4 Exemple

```python
from eoqual.measure.mtf import measure_mtf_bridge, bridge_feasibility

bridge_feasibility(width_m=15, gsd_m=5)    # régime, bande mesurable, Nyquist ?
res = measure_mtf_bridge(roi)              # zone : tronçon de pont, eau des deux côtés
res.mtf_nyquist, res.u_mtf_nyquist         # MTF à Nyquist et incertitude-type
res.frequency_at(0.5)                      # MTF50
res.width, res.regime, res.shadow, res.warnings
```

La zone doit contenir un seul tablier rectiligne qui la traverse, avec de
l'eau de part et d'autre sur au moins 10 pixels, sans berge, sans pile
large ni bateau.

#### 13.3.5 MTF ou FWHM

La littérature sur pont (Tilton et al. 2017, Holmes et al. 2024) résume la
LSF par sa FWHM, « corrigée » de la largeur du pont : on ajuste une
gaussienne au profil, puis une table de simulation convertit la FWHM du
profil en FWHM de la LSF seule. C'est un seul nombre, robuste, comparable
d'un capteur à l'autre, mais lié à la forme supposée de la LSF.

La MTF est ici la mesure principale : elle ne suppose aucune forme (rapport
de spectres), donne la valeur à Nyquist et la MTF50 utilisées dans les
spécifications et les bilans, et reste juste sur un produit restauré, où
la gaussienne se trompe (§13.7). La FWHM de la LSF modèle (`fwhm_lsf`,
avec incertitude) est fournie en complément, la correction de largeur
étant faite par le modèle lui-même (le tablier est un paramètre de
l'ajustement), sans table.

### 13.4 Domaine de validité et validation

#### 13.4.1 Faisabilité selon la GSD

![Régime selon la GSD et la largeur du tablier](../figures/pont_faisabilite.png)

*Figure 13.2 — Régime de mesure selon la GSD et la largeur du tablier
(`bridge_feasibility`, LSF de FWHM 1,3 pixel).*

Trois régimes selon la largeur du tablier en pixels, w = largeur / GSD :

- **ligne** (w < 1,5 pixel) : largeur et flou ne se séparent pas sans
  donnée annexe ; la MTF est surestimée de 5 à 18 % à Nyquist (tableau
  13.2). Mesure refusée par `bridge_feasibility`, signalée par
  `measure_mtf_bridge`.
- **pulse** : voie pulse seule, valable hors des zéros de sinc(w f) ; à
  Nyquist si |sinc(w/2)| ≥ 0,2, c'est-à-dire w autour de 1,5 à 1,7 ou 2,6
  à 3,3 pixels (le zéro tombe à Nyquist pour w = 2 et 4).
- **bords séparés** : les deux rives sont des bords indépendants, toute la
  bande est mesurable ; c'est le cas des satellites métriques et
  submétriques.

*Tableau 13.1 — Régime selon la GSD et la largeur du tablier.*

| GSD (m) | tablier 8 m | tablier 12 m | tablier 20 m | tablier 30 m |
|---|---|---|---|---|
| 0,3 | 26,7 px, bords séparés | 40 px, bords séparés | 66,7 px, bords séparés | 100 px, bords séparés |
| 0,5 | 16 px, bords séparés | 24 px, bords séparés | 40 px, bords séparés | 60 px, bords séparés |
| 1 | 8 px, bords séparés | 12 px, bords séparés | 20 px, bords séparés | 30 px, bords séparés |
| 2 | 4 px, pulse, **Nyquist non** | 6 px, bords séparés | 10 px, bords séparés | 15 px, bords séparés |
| 5 | 1,6 px, pulse, Nyquist oui | 2,4 px, pulse, **Nyquist non** | 4 px, pulse, **Nyquist non** | 6 px, bords séparés |
| 10 | 0,8 px, **ligne** | 1,2 px, **ligne** | 2 px, pulse, **Nyquist non** | 3 px, pulse, Nyquist oui |

Pour un capteur de 5 m, un tablier de 8 m ou de 13 à 16 m donne Nyquist ;
un tablier de 10 ou 20 m l'y laisse dans un zéro, et la combinaison de
ponts de largeurs différentes s'impose.

#### 13.4.2 Biais propre de la méthode

*Tableau 13.2 — Biais sans bruit selon la largeur du tablier (orientation
15°, PSF gaussienne σ = 0,5 pixel ; « n. m. » : non mesurable, zéro du
sinc).*

| Largeur (px) | sans rehaussement : 0,25 / Nyquist | largeur estimée | rehaussement a = 0,15 : 0,25 / Nyquist | largeur estimée | régime |
|---|---|---|---|---|---|
| 0,4 | +4,1 % / +17,9 % | 0,74 | +4,4 % / +19,3 % | 0,75 | ligne |
| 0,8 | +2,1 % / +9,0 % | 0,93 | +1,7 % / +7,3 % | 0,90 | ligne |
| 1,2 | −1,0 % / −4,3 % | 1,17 | −0,8 % / −3,5 % | 1,17 | ligne |
| 1,5 | −0,6 % / −2,7 % | 1,47 | −0,0 % / −0,2 % | 1,50 | ligne |
| 2 | −0,3 % / n. m. | 1,99 | −0,0 % / n. m. | 2,00 | pulse |
| 3 | −0,2 % / −2,4 % | 3,00 | +0,0 % / +0,2 % | 3,00 | pulse |
| 5 | n. m. / n. m. | 5,00 | n. m. / n. m. | 4,99 | pulse |
| 10 | −0,0 % / −0,6 % | 10,01 | −0,2 % / −1,9 % | 10,00 | bords séparés |
| 30 | +0,1 % / −0,7 % | 30,00 | +0,0 % / +0,2 % | 30,00 | bords séparés |

Le biais propre reste sous 3 % à Nyquist dès 1,5 pixel ; sous ce seuil, la
largeur estimée dérive et la MTF avec elle. Le régime est déterminé sur la
largeur estimée : à 1,5 pixel exactement, elle tombe juste sous le seuil et
la mesure est signalée « ligne », par prudence.

*Tableau 13.3 — Biais sans bruit selon l'orientation du pont (image de
128 × 128 pixels).*

| Orientation (°) | tablier 3 px : 0,25 / Nyquist | tablier 10 px : 0,25 / Nyquist | avertissement |
|---|---|---|---|
| 0 | +32,0 % / n. m. | +0,1 % / +0,3 % | oui |
| 3 | +0,6 % / +1,3 % | −0,0 % / +0,0 % | non |
| 15 | −0,2 % / −2,4 % | −0,0 % / −0,6 % | non |
| 30 | −0,4 % / −0,6 % | −0,1 % / −0,9 % | non |
| 40 | −0,1 % / −0,4 % | +0,1 % / +0,9 % | non |
| 45 | −4,6 % / −21,4 % | −5,1 % / −19,7 % | oui |

Un pont aligné sur la grille, ou à un angle de pente rationnelle simple
(45° : distances à l'axe espacées de 1/√2 pixel), n'est pas
suréchantillonné : le profil se replie. Ce cas est détecté par l'écart
maximal entre distances distinctes des pixels à l'axe (`phase_span`),
comparé au pas des classes, et signalé.

#### 13.4.3 Vérification Monte-Carlo

![Voies pulse et bords selon la largeur du tablier](../figures/pont_voies.png)

*Figure 13.3 — MTF vraie, voies pulse et bords, et MTF combinée ± 2u, pour
trois largeurs de tablier (SNR 100).*

*Tableau 13.4 — 60 tirages par cas, SNR 100 (contraste 100 DN, bruit 1
DN), orientation 8°, bootstrap de 50 tirages. Biais en unités de
l'incertitude moyenne annoncée ; dispersion des mesures rapportée à cette
incertitude (1 si l'incertitude est juste).*

| Cas | MTF vraie 0,25 / Nyquist | biais / u (0,25 ; Nyquist) | dispersion / u (0,25 ; Nyquist) | largeur (moyenne ; dispersion / u) |
|---|---|---|---|---|
| GSD 5 m, tablier 15 m (3 px) | 0,661 / 0,186 | −0,27 ; +0,02 | 0,87 ; 0,90 | 3,001 ; 0,61 |
| GSD 5 m, tablier 8 m (1,6 px) | 0,661 / 0,186 | −0,15 ; −0,07 | 0,80 ; 0,70 | 1,599 ; 0,72 |
| GSD 2 m, tablier 20 m (10 px) | 0,661 / 0,186 | −0,53 ; −0,14 | 0,86 ; 0,84 | 10,000 ; 0,57 |
| GSD 0,5 m, tablier 15 m (30 px), marquages, véhicules | 0,661 / 0,186 | −0,22 ; +0,56 | 0,85 ; 0,80 | 29,994 ; 0,70 |
| GSD 5 m, tablier 15 m, ombre, produit rehaussé | 0,795 / 0,265 | −0,46 ; −0,20 | 0,75 ; 1,03 | 3,002 ; 0,74 |

Biais inférieur à 0,6u partout. L'incertitude du bootstrap par tronçons
est juste ou un peu prudente (dispersion de 0,70 à 1,03 fois u) : les
tronçons portent aussi la variabilité de la scène (véhicules, texture
de l'eau), ce qui est voulu sur image réelle. L'incertitude de la largeur
est plus prudente (0,57 à 0,74).

#### 13.4.4 Tests

| Test | Vérifie |
|---|---|
| `test_mtf_matches_truth` (3, 10, 30 px) | MTF à 0,25 et Nyquist à 5u de la vérité ; largeur ; régime |
| `test_regime_and_edges` | tablier de 10 px : deux rives exploitées, Nyquist par la voie bords |
| `test_pulse_zero_excluded` | tablier de 2 px : Nyquist exclu (zéro du sinc), 0,25 juste |
| `test_dark_deck_and_horizontal_bridge` | tablier plus sombre que l'eau ; pont presque horizontal |
| `test_shadow_detected_and_handled` | ombre détectée à ± 0,3 pixel de sa position ; MTF juste |
| `test_sharpened_product` | produit rehaussé : MTF juste, a > 0, pas d'ombre fantôme |
| `test_combination_fills_zeros` | tabliers de 2 et 3 px combinés : 0,25, 0,35 et Nyquist couverts |
| `test_angle_robustness_of_median_profile` | erreur d'orientation de 0,5° : effet < 5 % à 0,25 |
| `test_line_regime_warns`, `test_grid_aligned_bridge_warns` | avertissements (tablier < 1,5 px ; pont aligné sur la grille) |
| `test_feasibility_by_gsd`, `test_errors` | régimes selon la GSD ; entrées invalides |

### 13.5 Sensibilité à l'erreur d'angle

![Erreur de MTF selon l'erreur d'angle, bord et pont](../figures/pont_angle.png)

*Figure 13.4 — Erreur relative de la MTF à Nyquist en fonction d'une erreur
d'angle imposée δ (`angle_bias_deg`), cible de 128 pixels de long, sans
bruit. Le bord incliné suit la prédiction |sinc(f·L·tan δ)| (§9.16) ; le
pont y est presque insensible.*

Une erreur δ sur l'orientation déplace la projection des pixels
proportionnellement à leur distance au centre du tronçon : sur une
longueur L, une classe de distance mélange des pixels dont la vraie
distance s'étale uniformément sur L·tan δ. Avec une **moyenne** par
classe, le profil est convolué par ce créneau et la MTF multipliée par
|sinc(f·L·tan δ)| : c'est le cas de l'ESF du bord incliné (§9.16). Avec une
**médiane**, sur une partie monotone du profil (une rive), la médiane de
valeurs réparties symétriquement autour du centre de la classe vaut la
valeur au centre : l'étalement disparaît.

*Tableau 13.5 — Erreur relative de la MTF selon l'erreur d'angle δ, sans
bruit, PSF gaussienne σ = 0,5 pixel, cibles à 6°, tablier de 3 pixels
(`examples/angle_error_study.py`). La première ligne de chaque longueur
donne le biais propre de chaque méthode.*

| L (px) | δ (°) | L·tan δ (px) | prédiction : 0,25 / Nyquist | bord incliné | pont |
|---|---|---|---|---|---|
| 64 | 0 | 0 | 0 / 0 | −1,6 % / −0,7 % | −0,1 % / −3,0 % |
| 64 | 0,1 | 0,11 | −0,1 % / −0,5 % | −1,1 % / −4,3 % | +0,5 % / +0,2 % |
| 64 | 0,5 | 0,56 | −3,2 % / −12,3 % | −4,3 % / −13,2 % | +0,9 % / +0,9 % |
| 64 | 1 | 1,12 | −12,3 % / −44,0 % | −13,3 % / −39,5 % | +3,3 % / +6,4 % |
| 128 | 0 | 0 | 0 / 0 | −1,0 % / −5,1 % | +0,2 % / −0,8 % |
| 128 | 0,1 | 0,22 | −0,5 % / −2,0 % | −1,4 % / −5,8 % | +0,3 % / −1,6 % |
| 128 | 0,2 | 0,45 | −2,0 % / −8,0 % | −1,9 % / −6,0 % | +1,2 % / +2,9 % |
| 128 | 0,5 | 1,12 | −12,3 % / −44,0 % | −8,3 % / −32,8 % | +3,5 % / +7,2 % |
| 128 | 1 | 2,23 | −44,0 % / −89,8 % | −27,4 % / −85,4 % | +11,9 % / n. m. |

Le mécanisme est vérifié en remplaçant, à titre de contrôle, la médiane
par la moyenne dans la mesure sur pont : l'erreur rejoint alors celle du
bord (−42 % à Nyquist pour δ = 0,5° sur 128 pixels, tablier de 3 px ;
−47 % pour 10 px). Sur un tablier étroit, le profil n'est monotone que sur
ses flancs : la compensation est incomplète au sommet, d'où l'effet
résiduel de quelques pour cent au-delà de δ = 0,5° ; sur un tablier large
(voie bords), il reste sous 2 % jusqu'à 0,5° (figure 13.4).

**Précision atteinte.** Sur 40 tirages à SNR 100, l'écart-type de
l'orientation estimée vaut 0,0036° (L = 64) et 0,0013° (L = 128) pour le
pont, 0,0061° et 0,0030° pour le bord incliné : L·tan σ_θ < 0,01 pixel,
erreur de MTF négligeable pour les deux méthodes quand l'angle est estimé
sur l'image. La différence ne compte que si l'angle est imposé de
l'extérieur ou mal estimé (pont légèrement courbe, tronçon trop court) :
le pont tolère alors des erreurs d'un ordre de grandeur plus fortes.

### 13.6 Limites

- **Pas de donnée annexe ⇒ tablier d'au moins 1,5 pixel.** Plus étroit,
  largeur et flou se confondent ; une largeur connue (plan, image plus
  fine) lèverait cette limite, au prix d'une dépendance à sa justesse
  (Helder et Choi 2005).
- **Zéros du sinc** : un seul pont en régime pulse laisse des fréquences
  non mesurables ; combiner des ponts de largeurs différentes.
- **Cible plus complexe qu'un créneau** : garde-corps, trottoirs, voies de
  réflectances différentes, piles, double tablier. Le modèle n'a qu'un
  créneau et une ombre ; en régime pulse, un tablier non uniforme biaise
  T(f) ; la voie bords y est moins sensible (fenêtre courte côté tablier).
- **Ombre** : un seul côté, une seule bande. Une ombre très proche du
  tablier (écart inférieur au support de la LSF) se confond partiellement
  avec lui.
- **Eau** : supposée homogène à l'échelle de 10 pixels, au gradient près.
  Glitter, vagues, sillages et eau turbide différemment de part et d'autre
  violent cette hypothèse ; la médiane en absorbe une partie.
- **Contraste** : dans le visible, l'eau est plus claire en bleu et en vert
  qu'en proche infrarouge ; Tilton et al. (2017) n'obtiennent aucun
  résultat dans les bandes à faible contraste. Le SNR (`res.snr`) est
  rapporté ; Helder et Choi (2005) recommandent au moins 50.
- **Un seul axe** : la MTF mesurée est celle de la normale au pont ; deux
  ponts d'orientations différentes donnent deux directions.
- **Pont rectiligne** : une courbure ou une flèche étale le profil comme
  une erreur d'angle ; la médiane l'atténue, mais un tronçon visiblement
  courbe doit être découpé.
- **Validation** : sur simulation uniquement ; plan de tests sur données
  réelles à établir (`examples/PLAN_TESTS_DONNEES_REELLES.md`).

### 13.7 Variantes écartées

- **Gaussienne ajustée et FWHM corrigée par une table** (Holmes et al.
  2024) comme résultat principal : sur un produit rehaussé (a = 0,15), la
  gaussienne surestime la MTF à Nyquist de 30 à 45 %. La MTF sans modèle
  reste juste ; le modèle n'en fournit qu'un résumé (`fwhm_lsf`,
  `mtf_model`).
- **Correction d'ouverture des classes** (division par sinc(f/oversample))
  : la médiane d'une classe vaut le profil en son centre (échantillonnage
  ponctuel), non sa moyenne ; cette correction surestimait la MTF de 2 à
  3 % à Nyquist.
- **Paramètre de rehaussement toujours libre** : sur un tablier étroit, il
  se compense avec la largeur et le flou (biais de 5 à 35 % sous 1,5
  pixel) ; il n'est libéré que si l'ajustement l'exige.
- **Fenêtre symétrique sur les rives** : elle capte marquages et
  véhicules du tablier (biais de 4u à 0,25 cycle par pixel sur un tablier
  de 10 px avec marquages).
- **Couverture des phases mesurée par la répartition des parties
  fractionnaires des distances** (test de Kolmogorov) : elle ne détecte pas
  le repliement à 45°, où les distances se regroupent par paquets réguliers.
- **Axe par régression sur les barycentres des tronçons** : sur un tablier
  large, les tronçons tronqués par le bord de l'image biaisent l'angle de
  0,7 à 1,4°.

### 13.8 Références

- R. A. Schowengerdt, C. Archwamety, R. C. Wrigley, « Landsat Thematic
  Mapper image-derived MTF », *Photogrammetric Engineering & Remote
  Sensing* 51(9), 1395-1406, 1985 (non consulté).
- R. Schowengerdt, *MTF analysis of Landsat-4 Thematic Mapper*, NASA,
  rapport NTRS 19830025014, 1983.
- J. C. Storey, « Landsat 7 on-orbit modulation transfer function
  estimation », *Proc. SPIE* 4540, 50-61, 2001 (non consulté).
- D. L. Helder, T. Choi, *Generic Sensor Modeling Using Pulse Method*,
  South Dakota State University, rapport NASA NTRS 20050214150, 2005.
- J. C. Tilton, R. E. Wolfe, G. Lin, « On-orbit line spread function
  estimation of the SNPP VIIRS imaging system from Lake Pontchartrain
  Causeway Bridge images », *IEEE J. Sel. Topics Appl. Earth Observ.
  Remote Sens.* 10(11), 5056-5072, 2017.
- T. R. H. Holmes et al., « On-orbit spatial performance characterization
  for thermal infrared imagers of Landsat 7, 8, and 9, ECOSTRESS and
  CTI », *Journal of Geophysical Research: Biogeosciences* 129,
  e2023JG007506, 2024.
- M. Kabir et al., « Vicarious methodologies to assess and improve the
  quality of the optical remote sensing images: a critical review »,
  *Remote Sensing* 12(24), 4029, 2020.
- K. Bensebaa, G. J. F. Banon, L. M. G. Fonseca, « On-orbit spatial
  resolution estimation of CBERS-1 CCD imaging system from bridge
  images », *Int. Arch. ISPRS* XXXV-B1, 36-41, 2004 (non consulté).
