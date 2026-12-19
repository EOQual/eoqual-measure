"""
Pont sur l'eau vu par un capteur, à MTF vraie connue.

Scène : un plan d'eau (niveau, gradient lent, texture fine) traversé par un
tablier rectiligne de largeur et d'orientation quelconques, avec, en
option, l'ombre portée du tablier sur l'eau, des véhicules et des marquages
longitudinaux sur le tablier. La scène est construite sur une grille
``supersample`` fois plus fine que le capteur, convoluée par une PSF
optique gaussienne, intégrée sur le pixel (moyenne par blocs), puis
éventuellement rehaussée par un noyau discret au pas du pixel (traitement
sol) et bruitée.

La MTF vraie est celle du système le long de la normale au pont :
MTF optique × ouverture du pixel × rehaussement, évaluée à la fréquence
``f`` (cycles par pixel) dans la direction de la normale. Voir
docs/technique/mtf/pont.md.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from numpy.typing import NDArray
from scipy.ndimage import gaussian_filter
from scipy.signal import fftconvolve

from eoqual.core.optics import mtf as core_mtf

__all__ = ["SyntheticBridge"]


@dataclass
class SyntheticBridge:
    """
    Générateur d'images d'un pont sur l'eau à vérité connue.

    Toutes les longueurs sont en pixels du capteur. L'axe du pont passe
    par le centre de l'image (décalé de ``offset``) et fait l'angle
    ``angle_deg`` avec les colonnes : 0° donne un pont vertical, 90° un
    pont horizontal.

    Parameters
    ----------
    shape :
        Taille de l'image (lignes, colonnes).
    width :
        Largeur du tablier, en pixels (largeur au sol / GSD).
    angle_deg :
        Orientation du pont par rapport aux colonnes, en degrés.
    offset :
        Décalage de l'axe du pont le long de sa normale, en pixels.
    sigma_optics :
        Écart-type de la PSF optique gaussienne isotrope, en pixels.
    sharpening :
        Coefficient ``a`` d'un rehaussement séparable ``[-a, 1 + 2a, -a]``
        appliqué au pas du pixel après l'échantillonnage (produit
        restauré). 0 : pas de rehaussement.
    water, deck :
        Luminances de l'eau et du tablier (DN). Un tablier plus sombre que
        l'eau est permis.
    water_gradient :
        Pente de la luminance de l'eau le long de la normale au pont
        (DN par pixel).
    water_texture :
        Écart-type (DN) d'une texture lente de l'eau (bruit gaussien lissé
        à 3 pixels).
    shadow_offset, shadow_width, shadow_depth :
        Ombre portée du tablier : bande parallèle au pont dont le centre
        est à ``shadow_offset`` pixels de l'axe du pont le long de la
        normale, de largeur ``shadow_width``, qui abaisse l'eau de
        ``shadow_depth`` DN. ``shadow_width = 0`` : pas d'ombre.
    vehicles_per_100px :
        Nombre moyen de véhicules par 100 pixels de pont ; chacun est un
        rectangle de 0,8 × 0,4 pixel, plus clair que le tablier de
        ``vehicle_contrast`` DN.
    lane_markings :
        Nombre de marquages longitudinaux (lignes fines de 0,05 pixel,
        plus claires de ``marking_contrast`` DN) répartis sur le tablier.
    noise_sigma :
        Écart-type du bruit gaussien additif (DN).
    supersample :
        Facteur de la grille fine de la scène (pair).
    seed :
        Graine du générateur aléatoire.
    """

    shape: tuple[int, int] = (128, 48)
    width: float = 3.0
    angle_deg: float = 5.0
    offset: float = 0.0
    sigma_optics: float = 0.5
    sharpening: float = 0.0
    water: float = 100.0
    deck: float = 200.0
    water_gradient: float = 0.0
    water_texture: float = 0.0
    shadow_offset: float = 0.0
    shadow_width: float = 0.0
    shadow_depth: float = 0.0
    vehicles_per_100px: float = 0.0
    vehicle_contrast: float = 150.0
    lane_markings: int = 0
    marking_contrast: float = 60.0
    noise_sigma: float = 1.0
    supersample: int = 16
    seed: int = 0
    rng: np.random.Generator = field(init=False, repr=False)

    def __post_init__(self) -> None:
        if self.supersample < 2 or self.supersample % 2:
            raise ValueError("supersample doit être pair et ≥ 2.")
        if self.width <= 0:
            raise ValueError("La largeur du tablier doit être positive.")
        self.rng = np.random.default_rng(self.seed)

    # -- géométrie --------------------------------------------------------
    @property
    def normal(self) -> NDArray[np.float64]:
        """Normale unitaire au pont (composantes colonne, ligne)."""
        a = np.deg2rad(self.angle_deg)
        return np.array([np.cos(a), -np.sin(a)])

    def _fine_coords(self) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        """Distance à l'axe (normale) et abscisse le long du pont, grille fine."""
        ny, nx = self.shape
        s = self.supersample
        y = (np.arange(ny * s) + 0.5) / s - ny / 2
        x = (np.arange(nx * s) + 0.5) / s - nx / 2
        yy, xx = np.meshgrid(y, x, indexing="ij")
        n = self.normal
        d = xx * n[0] + yy * n[1] - self.offset
        t = -xx * n[1] + yy * n[0]
        return d, t

    @staticmethod
    def _band(d: NDArray[np.float64], center: float, width: float, step: float) -> NDArray[np.float64]:
        """Couverture (0 à 1) d'une bande [center ± width/2], antirepliée sur la grille fine."""
        return np.clip((width / 2 - np.abs(d - center)) / step + 0.5, 0.0, 1.0)

    # -- scène ------------------------------------------------------------
    def scene(self) -> NDArray[np.float64]:
        """Luminance de la scène sur la grille fine, avant optique."""
        s = self.supersample
        step = 1.0 / s
        d, t = self._fine_coords()
        img = self.water + self.water_gradient * d
        if self.water_texture > 0:
            tex = gaussian_filter(self.rng.standard_normal(d.shape), 3.0 * s)
            img = img + self.water_texture * tex / tex.std()
        if self.shadow_width > 0:
            img = img - self.shadow_depth * self._band(d, self.shadow_offset, self.shadow_width, step)
        deck = self._band(d, 0.0, self.width, step)
        img = img * (1 - deck) + self.deck * deck
        for k in range(self.lane_markings):
            pos = -self.width / 2 + (k + 1) * self.width / (self.lane_markings + 1)
            img = img + self.marking_contrast * self._band(d, pos, 0.05, step) * deck
        if self.vehicles_per_100px > 0:
            length = float(np.ptp(t))
            n_veh = self.rng.poisson(self.vehicles_per_100px * length / 100)
            for _ in range(n_veh):
                tc = self.rng.uniform(t.min(), t.max())
                dc = self.rng.uniform(-self.width / 2 + 0.2, self.width / 2 - 0.2) if self.width > 0.4 else 0.0
                veh = self._band(t, tc, 0.8, step) * self._band(d, dc, 0.4, step)
                img = img + self.vehicle_contrast * veh
        return img

    def _optics_kernel(self) -> NDArray[np.float64]:
        s = self.supersample
        sig = self.sigma_optics * s
        half = int(np.ceil(5 * sig)) + 1
        u = np.arange(-half, half + 1)
        g = np.exp(-u**2 / (2 * sig**2))
        g /= g.sum()
        return np.outer(g, g)

    def noiseless(self) -> NDArray[np.float64]:
        """Image au pas du capteur, sans bruit (optique, pixel, rehaussement)."""
        s = self.supersample
        fine = self.scene()
        if self.sigma_optics > 0:
            pad = int(np.ceil(5 * self.sigma_optics * s)) + 1
            fine = np.pad(fine, pad, mode="edge")
            fine = fftconvolve(fine, self._optics_kernel(), mode="same")[pad:-pad, pad:-pad]
        ny, nx = self.shape
        img = fine.reshape(ny, s, nx, s).mean(axis=(1, 3))
        if self.sharpening:
            a = self.sharpening
            k = np.array([-a, 1 + 2 * a, -a])
            img = np.pad(img, 1, mode="edge")
            img = np.apply_along_axis(lambda v: np.convolve(v, k, "same"), 0, img)
            img = np.apply_along_axis(lambda v: np.convolve(v, k, "same"), 1, img)[1:-1, 1:-1]
        return img

    def generate(self) -> NDArray[np.float64]:
        """Image bruitée au pas du capteur."""
        img = self.noiseless()
        if self.noise_sigma > 0:
            img = img + self.noise_sigma * self.rng.standard_normal(img.shape)
        return img

    # -- vérité -----------------------------------------------------------
    def mtf_true(self, f: NDArray[np.float64] | float) -> NDArray[np.float64]:
        """
        MTF du système le long de la normale au pont, à ``f`` cycles par pixel.

        Produit de la MTF optique (gaussienne isotrope), de l'ouverture du
        pixel carré projetée sur la normale et du rehaussement discret.
        """
        f = np.asarray(f, dtype=float)
        fx = f * abs(self.normal[0])
        fy = f * abs(self.normal[1])
        mtf = core_mtf.gaussian_mtf(f, self.sigma_optics)
        mtf = mtf * core_mtf.pixel_mtf(fx) * core_mtf.pixel_mtf(fy)
        if self.sharpening:
            a = self.sharpening
            h = lambda u: 1 + 2 * a - 2 * a * np.cos(2 * np.pi * u)  # noqa: E731
            mtf = mtf * np.abs(h(fx) * h(fy))
        return mtf
