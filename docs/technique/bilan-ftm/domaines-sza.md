# Bilan de MTF : domaines d'attitude et SZA

## 6. Attitudes et domaines

Les résultats sont calculés sur la grille d'attitude grossière des données de
désynchronisation, puis interpolés bilinéairement sur une grille fine [9].

- Dépointage : $\theta = \arccos(\cos p \cos r)$.
- Roulis projeté : $r' = \arctan(\tan r / \cos p)$.
- Domaine **cône** : $\theta \le \theta_{\max}$.
- Domaine **disques** : union de disques dans le plan $(p, r')$, éventuellement
  borné en $|r|$.

![Domaines d'utilisation](../figures/budget_domaines.svg)

Réduction sur le domaine, au choix :

- **`min`** : la pire attitude ;
- **`weighted_quantile`** : borne basse pondérée (§ 5), chaque attitude étant
  pondérée par son nombre d'occurrences au SZA étudié.

**Pire cas analytique et maillage.** La vitesse de désynchronisation maximale
utilisée par la colonne « pire cas » est prise sur les **nœuds de toutes les
mailles grossières qui touchent le domaine**. Toute valeur interpolée dans le
domaine en est ainsi bornée, et le pire cas reste conservatif face aux cartes
Monte-Carlo interpolées.

## 7. Temps d'intégration et SZA

- **Temps d'intégration nominal** : table $T_i(\mathrm{SZA})$ par bande, issue
  du bilan radiométrique, interpolée linéairement.
- **Limitation** : $T_{i,\mathrm{eff}} = \min(T_i, T_{i,\lim})$. La MTF est
  calculée à $T_{i,\mathrm{eff}}$ et le SNR est multiplié par
  $\sqrt{T_{i,\mathrm{eff}}/T_i}$ (SNR limité par le bruit de photons).
- **Bilan ponctuel** : Monte-Carlo exactement au $T_{i,\mathrm{eff}}$ et à la
  RPE du cas, sans interpolation.
- **Balayage en SZA** : Monte-Carlo à des nœuds de SZA espacés de
  `sweep.mc_step_deg`, chacun au $T_{i,\mathrm{eff}}$ et à la dérive exacts du
  nœud. Les cartes d'attitude sont ensuite interpolées linéairement en SZA
  entre deux nœuds. Le pas doit être assez fin pour suivre le coude du
  plafonnement de $T_i$.
