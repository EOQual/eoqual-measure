# Bilan de MTF : Monte-Carlo et statistiques

## 4. Rôle des tirages Monte-Carlo

### 4.1 Ce qui est inconnu, et donc tiré

La seule grandeur aléatoire du modèle est la **dérive de pointage**. Son
niveau $R$ est spécifié, mais pour une acquisition donnée on ignore :

- **sa phase** $\varphi$ au début de la lecture de la matrice, c'est-à-dire le
  moment du cycle de perturbation où tombe l'acquisition ;
- **sa fréquence exacte** $f_k$, connue seulement dans une plage
  $[f_{\min}, f_{\max}]$.

Selon ces deux valeurs, la dérive ne frappe pas les mêmes lignes. Une
réalisation peut placer le maximum de filé en haut de la matrice, une autre au
milieu, une autre encore à cheval sur un passage à zéro (filé faible partout).
Elle peut aussi s'ajouter à la désynchronisation sur une zone du champ et s'y
soustraire ailleurs.

Chaque tirage Monte-Carlo [6] représente donc **une acquisition possible** :
$\varphi_k \sim \mathcal U[0, 2\pi[$ et $f_k \sim \mathcal U[f_{\min}, f_{\max}]$,
indépendamment par axe. Il produit une carte de MTF sur tout le champ.

![Filé le long de la matrice pour trois tirages](../figures/budget_tirages_lignes.svg)

La figure montre le filé total le long de la matrice pour trois tirages. Le
pire cas analytique suppose la crête de la dérive et la désynchronisation
maximale sur toutes les lignes à la fois. Aucune acquisition réelle n'atteint
cette enveloppe partout.

### 4.2 Ce qui n'est pas tiré

| Contributeur | Traitement |
|---|---|
| MTF statique | déterministe (carte) |
| Désynchronisation | déterministe par attitude et latitude ; attitudes et latitudes sont **balayées**, pas tirées |
| Microvibrations BF | déterministes, signe défavorable (pire cas) |
| Microvibrations HF | facteur analytique (§ 3.2) |
| Temps d'intégration, SZA | balayés ou fixés par le cas d'étude |

Le Monte-Carlo ne propage donc **pas** d'incertitude sur les paramètres
(niveau de RPE, cartes statiques, vitesses de désynchronisation). Il sert
uniquement à passer d'un pire cas temporel improbable (la crête de la
sinusoïde de dérive sur toutes les lignes à la fois, ce que donne la colonne
« pire cas ») à un niveau garanti pour une fraction $c$ des acquisitions.

### 4.3 Ce que produisent les tirages

Pour chaque attitude, latitude et réalisation $k$, la carte de MTF est résumée
sur le champ :

- $q_k$ : borne basse à $c_{\mathrm{champ}}$ des pixels (« au moins 99 % des
  pixels ont une MTF ≥ $q_k$ ») ;
- $\overline{\mathrm{MTF}}_k$ : moyenne sur le champ ;
- $u_k = (\max-\min)/(2\,\overline{\mathrm{MTF}}_k)$ : non-uniformité.

Les réalisations sont ensuite réduites par une statistique d'ordre (§ 5) :
borne basse à $c_{\mathrm{tirages}}$ pour $q$ et la moyenne, borne haute pour
$u$, et par point de champ pour la carte de champ. Le résultat se lit ainsi :
*dans au moins $c_{\mathrm{tirages}}$ des acquisitions, au moins
$c_{\mathrm{champ}}$ des pixels ont une MTF supérieure à cette valeur.*

Les latitudes sont réduites de la même façon ($c_{\mathrm{latitude}}$), puis
les attitudes par le domaine (§ 6).

![Distribution des statistiques de champ sur les tirages](../figures/budget_tirages_histogramme.svg)

La figure illustre un résultat important pour l'interprétation :

- **pour la MTF des pires pixels**, la borne Monte-Carlo est très proche du
  pire cas analytique. Dès que la lecture de la matrice couvre une fraction
  notable de la période de perturbation, presque chaque acquisition contient
  quelques lignes proches de la crête ;
- **pour la MTF moyenne du champ et la non-uniformité**, les tirages changent
  nettement le résultat : le pire cas analytique est alors très pessimiste.

L'apport du Monte-Carlo dépend donc de la statistique d'exigence et du
rapport entre durée de lecture et période de la perturbation.

### 4.4 Nombres aléatoires communs

Le générateur est réinitialisé avec la même graine à chaque simulation. Toutes
les attitudes, latitudes, bandes et temps d'intégration voient donc **les
mêmes tirages**. C'est la technique des nombres aléatoires communs [7] : les
écarts entre deux configurations ne sont pas brouillés par le bruit
d'échantillonnage. Les courbes en SZA sont lisses, et les résultats
reproductibles à l'identique.

### 4.5 Dimensionner le nombre de tirages

Avec $K$ tirages, la borne basse à $c$ est la $\lceil (1-c)K \rceil+1$-ième plus
petite valeur. Elle ne repose que sur environ $(1-c)K$ échantillons de queue.
Pour $c = 0{,}99$ :

| $K$ | échantillons sous la borne | qualité |
|---|---|---|
| 100 | 1 | quasi un minimum, très bruité |
| 400 | 4 | ordre de grandeur |
| 1000 | 10 | règle usuelle minimale pour un quantile extrême |
| 5000 | 50 | stable |

Le coût est linéaire en $K$. On peut augmenter `statistics.n_realisations`
(configuration), le paramètre `n_realisations` de `BudgetEngine` ou l'option
`--realisations` pour un calcul final, et vérifier la convergence en
comparant deux valeurs de $K$ (ou deux graines). La même remarque vaut pour le
champ : une grille de $n\times n$ points et $c_{\mathrm{champ}}=0{,}99$ ne retire
qu'environ $0{,}01\,n^2$ pixels.

## 5. Statistiques de confiance

Toutes les bornes sont des **quantiles empiriques de rang** [8]. La borne
basse à $c$ est la plus grande valeur $v$ telle qu'au moins une fraction $c$
des échantillons vérifie $x \ge v$, soit
$v = -Q^{(1)}_c(-x)$, avec $Q^{(1)}$ le quantile « inverse de la fonction de
répartition » (définition 1 de Hyndman et Fan). $c = 1$ donne le minimum. La
borne est invariante par changement d'échelle des valeurs.

Version pondérée (domaine pondéré, § 6) : on trie par valeur décroissante et
on cumule les poids jusqu'à atteindre $c$ fois le poids total. Avec des poids
unitaires, on retrouve exactement la version non pondérée. Avec des poids
entiers, on retrouve le quantile de l'échantillon répliqué.
