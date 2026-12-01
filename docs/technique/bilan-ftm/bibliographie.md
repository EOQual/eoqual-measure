# Bibliographie

1. G. C. Holst, *Electro-Optical Imaging System Performance*, SPIE Press. MTF
   de mouvement linéaire, de gigue gaussienne, cascade des MTF.
2. G. D. Boreman, *Modulation Transfer Function in Optical and Electro-Optical
   Systems*, SPIE Press, Tutorial Texts in Optical Engineering, 2001.
3. O. Hadar, M. Fisher, N. S. Kopeika, « Image resolution limits resulting
   from mechanical vibrations. Part III: numerical calculation of modulation
   transfer function », *Optical Engineering* 31(3), 1992.
4. R. J. Noll, « Zernike polynomials and atmospheric turbulence », *Journal
   of the Optical Society of America* 66(3), 207–211, 1976.
5. R. P. Brent, *Algorithms for Minimization without Derivatives*,
   Prentice-Hall, 1973. Recherche de racine (`scipy.optimize.brentq`).
6. N. Metropolis, S. Ulam, « The Monte Carlo method », *Journal of the
   American Statistical Association* 44(247), 335–341, 1949.
7. A. M. Law, *Simulation Modeling and Analysis*, McGraw-Hill. Réduction de
   variance par nombres aléatoires communs.
8. R. J. Hyndman, Y. Fan, « Sample quantiles in statistical packages », *The
   American Statistician* 50(4), 361–365, 1996.
9. P. Virtanen et al., « SciPy 1.0: fundamental algorithms for scientific
   computing in Python », *Nature Methods* 17, 261–272, 2020. Interpolation
   sur grille régulière, recherche de racine.
10. A. Rosak, C. Latry, V. Pascal, D. Laubier, « From SPOT 5 to Pleiades HR:
    evolution of the instrumental specifications », *International Conference
    on Space Optics (ICSO) 2004*, *Proc. SPIE* 10568, 105680I, 2017,
    doi:10.1117/12.2307974. Produit SNR × MTF comme paramètre de conception,
    et sa limite : à produit égal, qualités différentes.
11. C. Gaudin-Delrieu, J.-L. Lamard, P. Cheroutre, B. Bailly, P. Dhuicq,
    O. Puig, « The high resolution optical instruments for the Pleiades HR
    Earth observation satellites », *International Conference on Space Optics
    (ICSO) 2008*, *Proc. SPIE* 10566, 105660C, 2017, doi:10.1117/12.2308258.
    Exigence panchromatique sur la MTF à Nyquist, le SNR et leur produit.
12. Airbus Defence and Space, *Pléiades Imagery User Guide* (édition
    consultée : performances datées d'octobre 2017). « Valeur de mérite »
    SNR × MTF définie par le CNES.
13. R. D. Fiete, T. A. Tantalo, « Comparison of SNR image quality metrics for
    remote sensing systems », *Optical Engineering* 40(4), 574–585, 2001,
    doi:10.1117/1.1355251. SNR à Nyquist = SNR × MTF($f_N$), lien avec NIIRS
    et $\mathrm{NE}\Delta\rho$.
14. J. C. Leachtenauer, W. Malila, J. Irvine, L. Colburn, N. Salvaggio,
    « General Image-Quality Equation: GIQE », *Applied Optics* 36(32),
    8322–8328, 1997, doi:10.1364/AO.36.008322. GIQE 4.
15. L. Harrington, D. Blanchard, J. Salacain, S. Smith, P. Amanik, *General
    Image Quality Equation: GIQE Version 5*, rapport technique, National
    Geospatial-Intelligence Agency, septembre 2015.
16. P. B. Fellgett, E. H. Linfoot, « On the assessment of optical images »,
    *Philosophical Transactions of the Royal Society A* 247(931), 369–407,
    1955, doi:10.1098/rsta.1955.0001.
17. F. O. Huck, C. L. Fales, N. Halyo, R. W. Samms, K. Stacy, « Image
    gathering and processing: information and fidelity », *Journal of the
    Optical Society of America A* 2(10), 1644–1666, 1985,
    doi:10.1364/JOSAA.2.001644. Information et fidélité incluant le
    repliement.
18. N. L. Koren, « Measuring camera Shannon information capacity with a
    Siemens star image », *IS&T Electronic Imaging: Image Quality and System
    Performance XVII*, 347-1–347-10, 2020,
    doi:10.2352/ISSN.2470-1173.2020.9.IQSP-347.
19. R. D. Fiete, « Image quality and λFN/p for remote sensing systems »,
    *Optical Engineering* 38(7), 1999, p. 1229 et suiv.,
    doi:10.1117/1.602169. Les sources citantes donnent la dernière page
    1240 ou 1241.
20. F. O. Huck, C. L. Fales, S. K. Park, R. W. Samms, « Image-plane processing
    for improved computer vision », *Optical Information Processing for
    Aerospace Applications II*, NASA Conference Publication 2302, 1984.
    Densité d'information comme figure de mérite ; repliement comme bruit.
21. J. C. Leachtenauer, W. Malila, J. Irvine, L. Colburn, N. Salvaggio,
    « General image-quality equation for infrared imagery », *Applied Optics*
    39(26), 4826–4828, 2000, doi:10.1364/AO.39.004826.
22. S. Han, J. Kerekes, S. Higbee, L. Siegel, « Simulation techniques for
    image utility analysis », *Proc. SPIE* 10644, 106440P, 2018,
    doi:10.1117/12.2305163. Coefficients de la GIQE 5 (tableau 5), optimum
    de NIIRS vers $Q \approx 1{,}5$.
23. M. A. Ali, A. Omer, F. Eltohamy, M. Hanafy, « Evaluation of jitter
    vibration-induced image interpretability degradation for remote sensing
    data using GIQE », *Journal of Physics: Conference Series* 2616, 012045,
    2023, doi:10.1088/1742-6596/2616/1/012045. GIQE 5 avec GSD en mètres.
24. L. Jaffe, M. Zelinski, W. Sakla, « Remote sensor design for visual
    recognition with convolutional neural networks », *IEEE Transactions on
    Geoscience and Remote Sensing* 57(11), 9090–9108, 2019,
    doi:10.1109/TGRS.2019.2925813. Hypothèses de la GIQE 5 (pas de
    rehaussement générique, $1 \le Q \le 2$) ; synthèse de Fiete [19].
25. J. W. Goodman, *Introduction to Fourier Optics*, 4e éd., W. H. Freeman,
    2017, ch. 7. OTF d'un système limité par la diffraction à pupille
    circulaire.
