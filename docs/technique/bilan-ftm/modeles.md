# Bilan de MTF : modèles

## 1. Modèle de MTF système

Le système est traité comme une cascade de filtres linéaires indépendants : la
MTF système est le produit des MTF des contributeurs [1, 2, 3].

$$
\mathrm{MTF}_{\mathrm{sys}}(x,y) = \mathrm{MTF}_{\mathrm{stat}}(x,y)\;
\mathrm{MTF}_{\mathrm{filé}}(x,y)\;\mathrm{MTF}_{\mathrm{HF}}
$$

La marge forfaitaire $m$ est appliquée sur les MTF système
finales, sous la forme d'un facteur $(1-m)$. Toutes les sorties donnent les
valeurs avec et sans marge.

Le calcul est fait par bande, par axe et à la fréquence d'étude de la bande
(champ `bands.*.scale` de la configuration, § 8.3). Cette fréquence sert partout : filé, gigue et inversion.

## 2. MTF statique

La MTF optique et détecteur est fournie sous forme de cartes de champ. Elles
sont typiquement issues d'une simulation à partir du front d'onde décomposé
sur les polynômes de Zernike [4].

1. **Rééchantillonnage** bilinéaire sur la grille de champ des
   désynchronisations [9].
2. **Recalage** (optionnel) : $\mathrm{MTF}' = \mathrm{MTF}\cdot
   \mathrm{MTF}_{\mathrm{ref}}/\min\mathrm{MTF}$. On conserve la forme simulée et on
   impose le pire cas du bilan optique.
3. **Dégradations** : produit de facteurs nommés, appliqué à la carte
   recalée.

Indicateurs : pire cas ($\min$), borne basse à $c_{\mathrm{champ}}$ (§ 5) et
non-uniformité $(\max-\min)/(2\,\overline{\mathrm{MTF}})$.

## 3. Modèles de mouvement

### 3.1 Filé linéaire

Un déplacement uniforme de longueur $d$ (pixels) pendant l'intégration a pour
MTF [1, 2] :

$$
\mathrm{MTF}_{\mathrm{filé}}(f) = \left|\operatorname{sinc}(d f)\right| =
\left|\frac{\sin \pi d f}{\pi d f}\right|
$$

### 3.2 Gigue haute fréquence

Une gigue gaussienne d'écart-type $\sigma$ (pixels), rapide devant $T_i$,
donne [1, 2, 3] :

$$
\mathrm{MTF}_{\mathrm{HF}}(f) = \exp\!\left(-2\pi^2\sigma^2 f^2\right)
$$

### 3.3 Filé équivalent

Pour exprimer une MTF sous forme de filé, on résout
$|\operatorname{sinc}(d f)| = \mathrm{MTF}$ sur le premier lobe
$d\in[0, 1/f]$ par la méthode de Brent [5], à la fréquence de la bande.

### 3.4 Longueur de filé par point de champ

Pour un axe, au point de champ (ligne $i$, colonne $j$), à une attitude
(tangage $p$, roulis $r$) et une latitude $\lambda$ :

$$
d = \underbrace{v(\lambda,p,r,i,j)\,T_i}_{\text{désynchronisation}}
  + \underbrace{R\,T_i\,\sin(2\pi f_k t_i + \varphi_k)}_{\text{dérive de pointage}}
$$
$$
d \leftarrow d + \operatorname{sign}(d)\,d_{\mathrm{BF}} \quad\text{(microvibrations BF, dans le sens du mouvement)}
$$

- $v$ est la vitesse résiduelle de l'image sur le détecteur (px/ms),
  tabulée par attitude, latitude et point de champ.
- $R$ est la dérive de pointage (px/s), donnée par scénario sous forme de
  table en fonction du SZA, interpolée linéairement.
- $t_i$ est l'instant de lecture de la ligne $i$ :
  $t_i = i/(n-1)\cdot T_{\mathrm{lecture}}$.

Les longueurs sont **additionnées avant le sinc**. C'est une hypothèse
conservative : la vraie MTF d'une somme de mouvements est le produit de leurs
MTF seulement s'ils sont indépendants, et la somme des longueurs majore la
dégradation.
