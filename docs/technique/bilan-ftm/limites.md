# Bilan de MTF : limites et pistes

## 10. Limites et pistes

### 10.1 Limites connues

- FoM calculée à la seule fréquence d'étude, sans modèle de restauration ni
  de repliement (§ 9.2). Les indicateurs de `eoqual.measure.quality` ne sont
  pas branchés sur le bilan (§ 9.5).
- Addition des longueurs de filé : hypothèse conservative (§ 3.4).
- Dérive représentée par une sinusoïde unique par axe et par réalisation.
- Pas de propagation d'incertitude sur les paramètres (§ 4.2).
- Interpolation bilinéaire entre attitudes grossières : la grille du fichier
  de désynchronisation doit être assez fine pour les variations réelles.
- Précision des quantiles extrêmes limitée par $K$ et par la taille de la
  grille de champ (§ 4.5).

### 10.2 Choix de modélisation

Les choix suivants sont des hypothèses de modélisation du bilan, justifiées
par le raisonnement donné dans le chapitre cité, et non par une référence
publiée :

- addition des longueurs de filé avant le sinc (§ 3.4) ;
- dérive de pointage sinusoïdale, de phase et de fréquence uniformes sur une
  plage (§ 4.1) ;
- instant de lecture de la ligne $i$ : $t_i = i/(n-1)\cdot T_{\mathrm{lecture}}$
  (§ 3.4) ;
- microvibrations basse fréquence ajoutées dans le sens du mouvement (§ 3.4) ;
- recalage des cartes de MTF statique sur le pire cas du bilan optique
  (§ 2) ;
- facteur $\sqrt{T_{i,\mathrm{eff}}/T_i}$ sur le SNR, qui suppose un SNR
  limité par le bruit de photons (§ 7) ;
- formes des domaines (cône, disques en roulis projeté) et règles de
  réduction (§ 6) ;
- marge forfaitaire unique appliquée au résultat final (introduction) ;
- spectre de scène en loi de puissance de `power_law_scene_psd` (§ 9.5).

### 10.3 Pistes

- Brancher les indicateurs de `eoqual.measure.quality` sur le bilan : il
  faut l'OTF sur toute la bande (le bilan ne calcule aujourd'hui la MTF qu'à
  la fréquence d'étude), le GSD et un modèle de spectre de scène.
- Domaine de validité de la GIQE 5 dans `giqe5`, sur le modèle de celui de
  `giqe4`.
