# Figure de mérite MTF × SNR et indicateurs globaux

## 9. Figure de mérite MTF × SNR : portée, limites et alternatives

### 9.1 Définition et usage dans le spatial

Soit une mire sinusoïdale de contraste $M$ à la fréquence $f$, observée à la
luminance de référence où le SNR est défini. Après l'instrument, l'amplitude de
la modulation vaut $M\cdot\mathrm{MTF}(f)$ fois le signal moyen, et le bruit
reste celui de ce signal. Le rapport des deux est
$M\cdot\mathrm{MTF}(f)\cdot\mathrm{SNR}$. La FoM est donc le **SNR de la
modulation** à la fréquence d'étude, pour une mire de contraste unité. Elle
mesure la détectabilité d'un détail à cette fréquence.

C'est sous cette forme que le produit apparaît dans la littérature :

- **Fiete et Tantalo** [13] définissent le SNR à Nyquist,
  $\mathrm{SNR}_{\mathrm{Nyquist}} = \mathrm{SNR}\times\mathrm{MTF}(f_N)$, et
  le comparent à d'autres définitions du SNR sur des simulations d'images
  notées en NIIRS (échelle d'interprétabilité). La perte d'interprétabilité
  due au bruit, $\Delta\mathrm{NIIRS}$, y est modélisée comme une fonction
  linéaire du bruit équivalent en réflectance $\mathrm{NE}\Delta\rho$. Les
  valeurs de SNR d'une même image varient fortement selon la définition
  retenue : une valeur de FoM n'a de sens qu'avec la luminance de référence
  du SNR et la fréquence de la MTF.
- **Rosak et al. (CNES), de SPOT 5 à Pléiades-HR** [10] : SPOT 5 THR était
  spécifié par le triplet (MTF, SNR, grille d'échantillonnage). Pour
  Pléiades-HR, « le principal paramètre de conception est le produit
  SNR × MTF, qui détermine le support utile de la MTF et donc la résolution
  de l'image ». L'article ajoute : « pour une même valeur de ce produit, tous
  les couples (MTF, SNR) ne correspondent pas à des images de même qualité »
  (citations traduites de l'anglais).
- **Gaudin-Delrieu et al., instruments Pléiades-HR** [11] : l'exigence
  panchromatique porte à la fois sur la MTF à Nyquist (> 0,073), sur le SNR
  (> 90 à la luminance L2) et sur le produit (> 7,3).
- **Guide utilisateur Pléiades** [12] : le CNES y est crédité d'une
  « valeur de mérite », produit du SNR et de la MTF, qui synthétise la qualité
  optique ; elle est évaluée jusqu'à 24 en vol pour une spécification
  d'environ 8.

### 9.2 Limites

**Compensation entre les deux termes.** Les courbes d'iso-FoM sont des
hyperboles $\mathrm{MTF} = \mathrm{FoM}/\mathrm{SNR}$. Un SNR très élevé peut
masquer une MTF très faible, et inversement. Or les deux défauts ne se
corrigent pas de la même façon :

- une MTF faible ne se rattrape, sur l'image, que par un rehaussement ou une
  déconvolution, qui amplifie le bruit et crée du rebond. La FoM ne modélise
  pas ce traitement ; la GIQE 4 le prend en compte par ses termes $G$ et $H$
  (§ 9.3) ;
- l'effet du bruit sur l'interprétabilité varie comme $1/\mathrm{SNR}$ :
  linéaire en $\mathrm{NE}\Delta\rho$ [13], termes en $G/\mathrm{SNR}$ ou
  $1/\mathrm{SNR}$ de la GIQE [14, 15]. Il tend vers zéro quand le SNR croît,
  alors que la FoM continue de croître linéairement.

**Une seule fréquence.** La FoM ne regarde la MTF qu'à la fréquence d'étude.
Deux systèmes de même MTF à Nyquist peuvent avoir des MTF différentes aux
autres fréquences. La GIQE mesure au contraire la netteté par le RER, qui
dépend de la MTF sur toute la bande.

**Repliement ignoré.** Une MTF élevée à Nyquist augmente la FoM, mais signifie
aussi plus de repliement : l'énergie au-delà de Nyquist se replie dans la bande
utile. Pour Huck et al., le flou laisse récupérable l'information des
fréquences où le SNR est suffisant, alors que le repliement est une source de
bruit qui en cause la perte irrémédiable [17, 20]. La FoM compte comme un
gain ce qui est en partie une dégradation.

La FoM se lit donc avec un seuil séparé sur la MTF et sur le SNR, comme dans
l'exigence Pléiades-HR [11]. Un indicateur équivalent aux deux seuils est $\min\big(\mathrm{MTF}/\mathrm{MTF}_{\mathrm{req}},\
\mathrm{SNR}/\mathrm{SNR}_{\mathrm{req}}\big)$, qui vaut au moins 1 si et
seulement si les deux exigences sont tenues : aucun terme ne peut compenser
l'autre.

### 9.3 Alternatives

#### Équation générale de qualité image (GIQE)

La GIQE prédit l'interprétabilité NIIRS d'une image à partir de trois
attributs : l'échelle (GSD), la netteté (RER, tirée de la MTF système) et le
SNR. C'est un modèle de régression, établi pour les capteurs visibles ; une
version infrarouge existe [21]. Le RER est l'écart de la réponse à un bord
normalisée entre $\pm 0{,}5$ pixel du bord ; il dépend de la MTF sur toute la
bande. Il se mesure sur une ESF par `eoqual.core.edge.rer` (exposé dans
`eoqual.measure.mtf` sous le nom `compute_rer`) et se calcule à partir de
l'OTF par `eoqual.measure.quality.rer_from_otf` (§ 9.5).

**GIQE 4** (Leachtenauer et al. [14]) :

$$
\mathrm{NIIRS} = 10{,}251 - a\log_{10}\mathrm{GSD} + b\log_{10}\mathrm{RER}
- 0{,}656\,H - 0{,}344\,\frac{G}{\mathrm{SNR}}
$$

avec GSD en pouces, $(a, b) = (3{,}32 ; 1{,}559)$ si $\mathrm{RER} \ge 0{,}9$
et $(3{,}16 ; 2{,}817)$ sinon. $H$ est la hauteur moyenne du dépassement dû au
rehaussement de bord, $G$ le gain en bruit de ce rehaussement. L'erreur
standard de prédiction est de 0,3 NIIRS. Les données de régression couvrent
un GSD de 3 à 80 pouces et un SNR de 2 à 130. Une partie de la littérature
ultérieure cite le coefficient de $G/\mathrm{SNR}$ comme 0,334.

Netteté et bruit y sont **additifs**, et la pénalité de netteté
$b\log_{10}\mathrm{RER}$ ne dépend pas du SNR. Augmenter le SNR ne rapporte au
plus que $0{,}344\,G/\mathrm{SNR}$, gain qui tend vers zéro : un SNR élevé ne
peut pas masquer une netteté insuffisante. Les termes $G$ et $H$ rendent
explicite le coût du rehaussement, que la FoM ignore.

**GIQE 5** (Harrington et al. [15]) :

$$
\mathrm{NIIRS} = A_0 + A_1\log_{10}\mathrm{GSD}
+ A_2\left[1 - e^{A_3/\mathrm{SNR}}\right]\log_{10}\mathrm{RER}
+ A_4\,(\log_{10}\mathrm{RER})^4 + \frac{A_5}{\mathrm{SNR}}
$$

avec $(A_0, \dots, A_5) = (9{,}57 ; -3{,}32 ; 3{,}32 ; -1{,}9 ; -2 ; -1{,}8)$
[22], soit $A_0 = 4{,}274$ pour un GSD en mètres [23]. Les termes $G$ et $H$
disparaissent : la GIQE 5 suppose que l'analyste applique ses propres
rehaussements, sans rehaussement générique préalable [24]. Elle suppose aussi
$1 \le Q \le 2$ [24] (voir $Q$ ci-dessous).

Le poids du terme linéaire en RER, $A_2[1 - e^{A_3/\mathrm{SNR}}]$, **décroît
quand le SNR croît** : il vaut 1,05 à SNR 5, 0,30 à SNR 20 et 0,06 à SNR 100.
Passer d'un RER de 0,9 à 0,3 coûte ainsi 0,65 NIIRS à SNR 5, mais 0,18 NIIRS à
SNR 100 (calcul direct avec les coefficients ci-dessus, GSD fixé). La GIQE 5
modélise donc elle aussi une compensation de la netteté par le SNR, mais non
linéaire et bornée : le terme $A_4(\log_{10}\mathrm{RER})^4$ ne dépend pas du
SNR et pénalise toujours un RER faible. Cette compensation traduit
l'hypothèse d'un analyste qui rehausse lui-même une image peu bruitée.

*Limites.* La GIQE est empirique : ses coefficients résultent d'une régression
sur des notations NIIRS d'images visibles, dans un domaine borné de GSD, de
RER et de SNR. Elle ne s'applique pas hors de ce domaine, ni à d'autres usages
que l'interprétation visuelle.

#### Capacité d'information de Shannon

Fellgett et Linfoot [16] proposent d'évaluer une image par son contenu en
information au sens de Shannon, qui dépend des facteurs de transmission du
système, des propriétés statistiques de l'ensemble d'objets observés et des
fluctuations aléatoires. Huck et al. [17, 20] appliquent cette approche à la
chaîne d'acquisition échantillonnée et en font une figure de mérite unique,
la densité d'information. Sa structure est la suivante :

$$
h \propto \iint_{\hat B}
\log_2\!\left(1 + \frac{\Phi_L(u, v)\,\mathrm{MTF}^2(u, v)}
{\sum_{(m,n)\ne(0,0)} \Phi_L\,\mathrm{MTF}^2\big|_{(u - m/p,\ v - n/p)}
+ \Phi_N}\right) du\,dv
$$

où $\hat B$ est la bande d'échantillonnage, $\Phi_L$ le spectre de la scène,
la somme au dénominateur les bandes latérales repliées par l'échantillonnage
(pas $p$), et $\Phi_N$ le spectre du bruit électronique. La forme exacte, avec
ses constantes de normalisation, est donnée dans [17, 20]. Trois propriétés
répondent aux limites de la FoM :

- l'intégrale porte sur **toute la bande**, pas sur une seule fréquence ;
- le logarithme rend le gain apporté par le SNR **décroissant**, et une
  fréquence où la MTF est nulle n'apporte rien quel que soit le SNR ;
- le **repliement** figure au dénominateur, comme un bruit : une MTF élevée
  au-delà de Nyquist augmente le dénominateur et réduit $h$.

Koren [18] mesure la capacité d'information d'une caméra sur l'image d'une
mire étoile de Siemens sinusoïdale, en mesurant le bruit en présence du
signal. Il montre qu'elle dépend du bruit capteur, de l'optique et de
l'algorithme de dématriçage, qui agit sur le repliement.

*Limites.* La densité d'information dépend du modèle statistique de scène
$\Phi_L$, qu'il faut choisir. Sa dérivation suppose des signaux et des bruits
gaussiens, ergodiques, additifs et indépendants [20].

#### Paramètre $Q = \lambda F/p$

Le paramètre $Q = \lambda F/p$ ($\lambda$ plus courte longueur d'onde
mesurée, $F$ nombre d'ouverture, $p$ pas pixel) rapporte la fréquence
d'échantillonnage du détecteur, $1/p$, à la fréquence de coupure de l'optique,
$1/(\lambda F)$. Pour $Q = 2$, la coupure optique tombe à la fréquence de
Nyquist $1/(2p)$ : il n'y a pas de repliement. Pour $Q < 2$, l'optique
transmet des fréquences au-delà de Nyquist, qui se replient.

Fiete [19] montre que $Q$ est directement lié aux propriétés de qualité de
l'image : réduire $Q$ augmente le SNR et améliore la netteté, mais peut
conduire au repliement en dessous d'un certain niveau ; un $Q$ « bien
inférieur à 1,0 » cause des artefacts de repliement gênants (d'après la
synthèse de [24]). Dans une simulation d'imageur, Han et al. [22] trouvent
l'optimum de NIIRS prédit par la GIQE 5 vers $Q \approx 1{,}5$.

*Limites.* $Q$ est un paramètre de conception de l'optique et du détecteur,
pas un indicateur de performance : il n'inclut ni les mouvements, ni le
bruit. Il complète la FoM en rendant visible l'arbitrage avec le repliement,
qu'elle ignore.

### 9.4 Synthèse

| Indicateur | Fréquences | Compensation MTF ↔ SNR | Repliement | Restauration | Usage |
|---|---|---|---|---|---|
| FoM = MTF × SNR [10, 13] | une seule | totale | ignoré | implicite | spécification, suivi de bilan |
| Seuils séparés, $\min$ des ratios [11] | une seule | aucune | ignoré | implicite | spécification |
| GIQE 4 [14] | intégrée (RER) | aucune sur la netteté ; gain SNR borné | non | explicite ($G$, $H$) | interprétabilité visuelle |
| GIQE 5 [15] | intégrée (RER) | partielle, non linéaire, bornée | domaine $1 \le Q \le 2$ | rehaussement par l'analyste | interprétabilité visuelle |
| Densité d'information [16, 17, 20] | toute la bande | bornée (log) | comme bruit | non | comparaison de conceptions |
| $Q = \lambda F/p$ [19] | coupure optique | sans objet | oui | non | conception optique / détecteur |

### 9.5 Implémentation

Le bilan calcule la FoM (§ 8). Les indicateurs de ce chapitre sont
implémentés dans `eoqual.measure.quality`, qui ne dépend que de numpy. Ils ne
sont pas branchés sur le bilan : celui-ci ne calcule la MTF qu'à la fréquence
d'étude, alors que RER, $H$ et densité d'information demandent l'OTF sur toute
la bande.

| Fonction | Indicateur |
|---|---|
| `fom`, `requirement_ratio` | FoM et $\min$ des ratios aux exigences (§ 9.2) |
| `q_parameter` | $Q = \lambda F/p$ |
| `esf_from_otf`, `rer_from_otf` | réponse à un bord et RER à partir de l'OTF |
| `overshoot_h`, `noise_gain`, `kernel_otf` | $H$, $G$ et OTF d'un noyau de rehaussement (GIQE 4) |
| `giqe4`, `giqe5`, `geometric_mean` | NIIRS prédit par la GIQE 4 et la GIQE 5 |
| `information_density`, `power_law_scene_psd` | densité d'information, spectre de scène en loi de puissance |

Conventions et choix :

- **OTF signée.** Les fonctions prennent la fonction de transfert optique
  réelle d'une PSF paire, avec son signe (lobes négatifs d'un filé), et non sa
  seule modulation. Pour une PSF paire, la réponse à un bord vaut
  $\mathrm{ESF}(x) = \tfrac12 + 2x\int_0^\infty \mathrm{OTF}(f)\,
  \mathrm{sinc}(2xf)\,df$, d'où
  $\mathrm{RER} = 2\int_0^\infty \mathrm{OTF}(f)\,\mathrm{sinc}(f)\,df$.
  L'intégrale est tronquée à `f_max` (8 cycles/pixel par défaut), au-delà
  duquel l'OTF doit être négligeable.
- **$H$ (GIQE 4).** La réponse au bord est échantillonnée de 1,0 à 3,0 pixels
  du bord, par pas de 0,25 pixel. Si elle croît de façon monotone sur cet
  intervalle, $H$ est sa valeur à 1,25 pixel ; sinon, c'est son maximum
  [14].
- **$G$ (GIQE 4).** Racine de la somme des carrés des coefficients du noyau
  de rehaussement ; $G = 1$ sans rehaussement [14].
- **Domaine de validité.** `giqe4` émet un avertissement hors du domaine des
  données de régression (GSD 3–80 pouces, RER 0,2–1,3, $H$ 0,9–1,9,
  $G$ 1–19, SNR 2–130).
- **Densité d'information.** Elle est calculée en bits par pixel :
  $h = \tfrac12\iint_{[-1/2,1/2]^2}\log_2(1 + S/(A + N))$, la bande
  d'échantillonnage étant d'aire 1, soit un échantillon réel par pixel. Le
  signal moyen est normalisé à 1 et le bruit est blanc,
  $\Phi_N = 1/\mathrm{SNR}^2$. Le repliement $A$ somme les bandes latérales
  jusqu'à l'ordre `n_alias`. Le spectre de scène est un choix de
  l'utilisateur. `power_law_scene_psd` fournit une loi de puissance
  $C/(1 + (\rho/\rho_0)^2)^{\alpha/2}$, normalisée à la variance de contraste
  de la scène ; c'est une hypothèse de modélisation, non une forme reprise
  d'une référence.

Les tests (`tests/test_quality.py`) vérifient les formes closes : ESF et RER
d'une PSF gaussienne, RER = 1 pour l'intégration pixel seule, densité
d'information d'une bande blanche sans repliement, constante 4,274 de la
GIQE 5 en mètres et valeurs de pénalité citées au § 9.3.
