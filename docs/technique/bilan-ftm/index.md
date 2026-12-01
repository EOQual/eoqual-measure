# Bilan de MTF d'un imageur matriciel

Modules `eoqual.measure.budget` (bilan) et `eoqual.measure.quality`
(indicateurs globaux de qualité). Ce sont des **modèles de prédiction**, pas
des mesures : le bilan prédit la MTF garantie d'un instrument à partir de ses
contributeurs, là où `eoqual.measure.mtf` la mesure sur une image.

**Statut** : validé sur des entrées synthétiques à solution analytique et sur
un jeu de données fictif ; aucune donnée d'instrument réel n'est fournie.

Notations : $f$ est la fréquence spatiale d'étude en cycles/pixel (Nyquist = 0,5),
$T_i$ le temps d'intégration, ACT l'axe perpendiculaire à la trace (colonnes)
et ALT l'axe le long de la trace (lignes, dans l'ordre de lecture). Les
numéros entre crochets renvoient à la [bibliographie](bibliographie.md).

| Page | Chapitres | Contenu |
|---|---|---|
| Cette page | Introduction | Ce que garantit un bilan, cinq principes, chaîne de calcul |
| [Modèles](modeles.md) | 1, 2, 3 | MTF système, MTF statique, filé, gigue, filé équivalent |
| [Monte-Carlo et statistiques](monte-carlo.md) | 4, 5 | Ce qui est tiré, nombres aléatoires communs, nombre de tirages, quantiles de rang |
| [Domaines et SZA](domaines-sza.md) | 6, 7 | Attitudes, domaines, temps d'intégration |
| [Utilisation](utilisation.md) | 8 | API, ligne de commande, configuration, données, sorties |
| [Figure de mérite et alternatives](figure-de-merite.md) | 9 | FoM MTF × SNR, limites, GIQE 4 et 5, densité d'information, Q, `eoqual.measure.quality`, indicateurs calculés par le bilan |
| [Limites et pistes](limites.md) | 10 | Limites connues, choix de modélisation, pistes |
| [Bibliographie](bibliographie.md) | | Références [1] à [25] |

```{toctree}
:hidden:
:maxdepth: 2

modeles
monte-carlo
domaines-sza
utilisation
figure-de-merite
limites
bibliographie
```

## Introduction — philosophie d'un bilan de MTF

### Ce que garantit un bilan de MTF

La fonction de transfert de modulation (MTF) mesure la part du contraste d'une
mire sinusoïdale que l'instrument restitue, en fonction de la fréquence
spatiale. C'est la grandeur de référence de la netteté d'une image [1, 2].
Une exigence de MTF s'énonce presque toujours à une fréquence caractéristique,
le plus souvent la fréquence de Nyquist (0,5 cycle/pixel). C'est en effet
aux hautes fréquences que les dégradations se voient.

Un bilan de MTF ne cherche pas la MTF de *l'*image : il cherche une valeur
**garantie**. Il doit démontrer qu'en tout point du champ, et pour toutes les
conditions d'acquisition prévues (attitude, éclairement, latitude, état
dynamique de la plateforme), la MTF ne descend pas sous un seuil. Le bilan est
donc à la fois un **modèle physique** des dégradations et une **règle de
décision** sur la façon d'agréger les cas.

### Premier principe : décomposer, puis multiplier

La chaîne image est traitée comme une cascade de systèmes linéaires
indépendants : optique, détecteur, mouvements pendant l'intégration, gigue. La
MTF d'une cascade est le produit des MTF de ses éléments [1, 2, 3]. Le bilan
s'écrit donc comme un produit de facteurs, chacun inférieur à 1, et chaque
contributeur « consomme » une fraction de la MTF disponible.

![Cascade multiplicative du bilan](../figures/budget_cascade.svg)

Cette forme a deux vertus :

- **l'allocation** : chaque sous-système (optique, contrôle d'attitude,
  structure, électronique de lecture) reçoit une part du bilan qu'il doit tenir ;
- **le diagnostic** : on voit immédiatement quel contributeur domine et où un
  effort de conception rapporte le plus.

### Deuxième principe : chaque contributeur a sa signature fréquentielle

Une optique et un détecteur dégradent déjà l'image en statique. Un mouvement
de la ligne de visée pendant le temps d'intégration y ajoute un **filé**
(mouvement uniforme, MTF en sinus cardinal) ou une **gigue** (mouvement
rapide et aléatoire, MTF gaussienne) [1, 3]. Ces deux effets sont
négligeables à basse fréquence et sévères près de Nyquist. C'est pourquoi le
bilan est fait à la fréquence de l'exigence, et pourquoi une longueur de filé
se traduit en perte de MTF différemment selon la fréquence d'étude.

![MTF élémentaires en fonction de la fréquence](../figures/budget_modeles.svg)

Le temps d'intégration joue un rôle central. Plus il est long, plus le signal
est fort (meilleur rapport signal sur bruit), mais plus les mouvements ont le
temps de produire du filé. Or le temps d'intégration dépend de l'éclairement,
donc de l'angle solaire zénithal (SZA). **La MTF d'un instrument est donc une
fonction du SZA**, et le bilan se présente naturellement comme des courbes en
fonction de cet angle.

### Troisième principe : pire cas ou niveau de confiance

Deux philosophies d'agrégation coexistent, et le bilan fournit les deux.

- **Le pire cas** suppose que tous les contributeurs atteignent simultanément
  leur valeur la plus défavorable : la crête de la perturbation, sur toutes les
  lignes de la matrice, à l'attitude et à la latitude les plus pénalisantes.
  C'est simple et sûr, mais une coïncidence improbable peut conduire à
  surdimensionner.
- **Le niveau de confiance** décrit la variabilité réelle par une
  distribution, puis annonce une valeur tenue dans une fraction donnée des
  cas : par exemple « 99 % des pixels, dans 99 % des acquisitions ». C'est le
  rôle de la simulation Monte-Carlo (§ 4).

L'écart entre les deux lectures mesure le pessimisme du pire cas. Selon la
statistique visée, il peut être faible (le pire pixel d'une image) ou important
(la MTF moyenne du champ) : voir la figure du § 4.3.

### Quatrième principe : couvrir toutes les conditions d'utilisation

La MTF varie dans le champ (aberrations, vitesses de défilement différentes
d'un point à l'autre), avec l'attitude de visée (le dépointage change la
géométrie et les vitesses), avec la latitude et avec le SZA. Le bilan balaie
explicitement ces dimensions, puis les **réduit** :

- par une borne de confiance dans le champ et sur les tirages ;
- par la pire valeur, ou un quantile pondéré par la fréquence réelle
  d'utilisation, sur un **domaine** d'attitudes.

Les hypothèses de niveau (dérive de pointage, microvibrations) sont portées par
des **scénarios** de niveau, du plus pessimiste au plus probable.

### Cinquième principe : la netteté ne suffit pas

Une image nette mais bruitée n'est pas meilleure qu'une image douce mais
propre. Le bilan associe donc la MTF au rapport signal sur bruit (SNR) dans
une **figure de mérite** $\mathrm{FoM} = \mathrm{MTF}\times\mathrm{SNR}$. Celle-ci
traduit le compromis sur le temps d'intégration : un $T_i$ plafonné préserve la
MTF au prix du SNR.

Ce produit est le principal paramètre de conception de Pléiades-HR et la
« valeur de mérite » définie par le CNES [10, 11, 12] ; Fiete et Tantalo le
définissent comme le SNR à Nyquist [13]. Il a une limite : à produit égal,
une MTF faible peut être compensée par un SNR élevé, et inversement. Rosak et
al. le notent eux-mêmes : à produit égal, tous les couples (MTF, SNR) ne
donnent pas des images de même qualité [10]. La FoM se lit donc avec un seuil
sur chacun de ses deux termes, comme dans l'exigence Pléiades-HR [11].

D'autres indicateurs globaux traitent autrement la relation entre netteté et
bruit : l'équation générale de qualité image (GIQE), en version 4 [14] et 5
[15], la densité d'information de Shannon [16, 17, 20] et le paramètre
$Q = \lambda F/p$, qui arbitre entre MTF et repliement [19]. Le § 9 détaille
la portée de la FoM, ses limites et ces alternatives.

Enfin, une **marge** forfaitaire couvre ce que les modèles ne représentent pas
(vieillissement, incertitudes de modélisation, effets non modélisés). Elle est
appliquée une fois, sur le résultat final.

### Chaîne de calcul

![Chaîne de calcul du bilan](../figures/budget_chaine.svg)

Les sections suivantes détaillent chaque étape : modèle global (§ 1), MTF
statique (§ 2), modèles de mouvement (§ 3), Monte-Carlo (§ 4), statistiques
(§ 5), domaines (§ 6), temps d'intégration (§ 7), lecture des résultats (§ 8)
et figure de mérite (§ 9).
