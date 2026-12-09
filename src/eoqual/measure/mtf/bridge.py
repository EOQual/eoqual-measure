"""
MTF sur pont (méthode « pulse ») : un tablier rectiligne sur l'eau sert de
cible, sans donnée annexe (largeur, position et orientation estimées sur
l'image).

Le profil perpendiculaire au pont est la convolution de la LSF du système
par la cible (créneau du tablier, plus l'ombre portée si elle est
détectée). Deux voies donnent la MTF :

- **pulse** : transformée de Fourier du profil divisée par le spectre de
  la cible, valable hors des zéros de ce spectre ;
- **bords** : LSF de chaque rive, isolée par une fenêtre, quand le tablier
  est assez large pour que les deux rives ne se recouvrent pas.

Les deux voies sont combinées fréquence par fréquence selon leurs
incertitudes, obtenues par bootstrap sur des tronçons du pont. Voir
docs/technique/mtf/pont.md.

Exemple
-------
>>> from eoqual.measure.mtf import measure_mtf_bridge
>>> res = measure_mtf_bridge(roi)            # zone contenant un tronçon de pont sur l'eau
>>> res.width, res.mtf_nyquist, res.u_mtf_nyquist, res.regime
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Literal, Sequence

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import least_squares
from scipy.special import ndtr

__all__ = [
    "MIN_WIDTH_PX",
    "BridgeMTFResult",
    "bridge_feasibility",
    "combine_bridge_mtf",
    "measure_mtf_bridge",
]

ShadowMode = Literal["auto", "on", "off"]

_SQRT2PI = np.sqrt(2 * np.pi)

#: Largeur minimale du tablier (pixels) pour que largeur et flou se
#: séparent sur l'image seule (étude : docs/technique/mtf/pont.md).
MIN_WIDTH_PX = 1.5


# ---------------------------------------------------------------------------
# Modèle du profil
# ---------------------------------------------------------------------------
def _pixel_esf(u: NDArray[np.float64], s: float) -> NDArray[np.float64]:
    """Réponse à un échelon d'une LSF gaussienne (σ = s) ⊗ pixel unité."""
    def prim(v: NDArray[np.float64]) -> NDArray[np.float64]:
        # Primitive de Φ(v/s) : v·Φ(v/s) + s·φ(v/s)
        return v * ndtr(v / s) + s * np.exp(-0.5 * (v / s) ** 2) / _SQRT2PI
    return prim(u + 0.5) - prim(u - 0.5)


def _ringed_esf(u: NDArray[np.float64], s: float, ring: float) -> NDArray[np.float64]:
    """
    Réponse à un échelon de la LSF modèle : gaussienne ⊗ pixel ⊗ [-a, 1+2a, -a].

    Le noyau symétrique au pas du pixel couvre les produits restaurés
    (``a > 0`` : rehaussement, lobes négatifs) et un flou résiduel
    (``a < 0``) ; ``a = 0`` donne la gaussienne ⊗ pixel.
    """
    e = _pixel_esf(u, s)
    if ring == 0:
        return e
    return (1 + 2 * ring) * e - ring * (_pixel_esf(u - 1, s) + _pixel_esf(u + 1, s))


def _band(x: NDArray[np.float64], center: float, width: float, s: float, ring: float) -> NDArray[np.float64]:
    """Bande [center ± width/2] vue à travers la LSF modèle."""
    return _ringed_esf(x - center + width / 2, s, ring) - _ringed_esf(x - center - width / 2, s, ring)


# Paramètres : [A, c, w, s, b0, b1, a] puis, avec ombre, [A_ombre, e_ombre, w_ombre].
# L'ombre est sur l'eau, à côté du tablier : e_ombre est l'écart signé entre
# le bord du tablier et le bord de l'ombre (|e| ≥ 0 ; signe = côté). Le
# centre de l'ombre s'en déduit, ce qui interdit tout chevauchement.
def _shadow_geometry(p: NDArray[np.float64]) -> tuple[float, float, float]:
    """Amplitude, centre et largeur de l'ombre à partir des paramètres."""
    c, w = p[1], p[2]
    a_s, e, w_s = p[7:10]
    side = 1.0 if e >= 0 else -1.0
    return a_s, c + side * (w / 2 + abs(e) + w_s / 2), w_s


def _profile_model(p: NDArray[np.float64], x: NDArray[np.float64], shadow: bool) -> NDArray[np.float64]:
    amp, c, w, s, b0, b1, ring = p[:7]
    y = b0 + b1 * x + amp * _band(x, c, w, s, ring)
    if shadow:
        a_s, c_s, w_s = _shadow_geometry(p)
        y = y - a_s * _band(x, c_s, w_s, s, ring)
    return y


def _target_spectrum(p: NDArray[np.float64], f: NDArray[np.float64], shadow: bool) -> NDArray[np.complex128]:
    """Spectre de la cible (créneau du tablier, moins l'ombre), en DN·pixel."""
    amp, c, w = p[0], p[1], p[2]
    t = amp * w * np.sinc(w * f) * np.exp(-2j * np.pi * f * c)
    if shadow:
        a_s, c_s, w_s = _shadow_geometry(p)
        t = t - a_s * w_s * np.sinc(w_s * f) * np.exp(-2j * np.pi * f * c_s)
    return t


def _lsf(x: NDArray[np.float64], s: float, ring: float) -> NDArray[np.float64]:
    """LSF modèle (non normalisée) : gaussienne ⊗ pixel ⊗ [-a, 1+2a, -a]."""
    def g(v):
        return ndtr((v + 0.5) / s) - ndtr((v - 0.5) / s)
    return (1 + 2 * ring) * g(x) - ring * (g(x - 1) + g(x + 1))


def _lsf_fwhm(s: float, ring: float = 0.0) -> float:
    """Largeur à mi-hauteur du lobe central de la LSF modèle."""
    x = np.linspace(0, 3 + 6 * s, 4001)
    lsf = _lsf(x, s, ring)
    below = np.flatnonzero(lsf < lsf[0] / 2)
    if below.size == 0:
        return float("nan")
    i = below[0]
    return float(2 * np.interp(lsf[0] / 2, [lsf[i], lsf[i - 1]], [x[i], x[i - 1]]))


# ---------------------------------------------------------------------------
# Résultat
# ---------------------------------------------------------------------------
@dataclass
class BridgeMTFResult:
    """
    MTF mesurée sur un pont.

    Les fréquences sont en cycles par pixel le long de la normale au pont
    (0,5 = Nyquist). La MTF est celle du système, pixel compris.

    Attributes
    ----------
    frequency :
        Fréquences d'évaluation.
    mtf, u_mtf, valid :
        MTF combinée (pulse et bords), son incertitude-type et le masque
        des fréquences où elle est mesurable. Hors du masque, ``mtf`` vaut
        NaN.
    mtf_pulse, u_pulse, valid_pulse :
        Voie pulse : profil divisé par le spectre de la cible, valable où
        ce spectre dépasse ``min_target`` fois sa valeur à fréquence nulle.
    mtf_edge, u_edge, valid_edge :
        Voie bords : LSF de chaque rive isolée ; valable si le tablier est
        assez large (``edges_used`` vide sinon).
    mtf_model :
        MTF du modèle de LSF ajusté (résumé ; la MTF combinée ne dépend
        pas de la forme de ce modèle, seulement de la largeur du tablier).
    width, u_width :
        Largeur du tablier estimée (pixels).
    sigma_lsf, ring, fwhm_lsf, u_fwhm_lsf :
        Paramètres de la LSF modèle, gaussienne (écart-type ``sigma_lsf``)
        ⊗ pixel ⊗ noyau ``[-a, 1+2a, -a]`` (``ring`` = a : positif pour un
        produit rehaussé), et largeur à mi-hauteur de son lobe central
        (pixels), corrigée de la largeur du tablier.
    angle_deg :
        Orientation du pont par rapport aux colonnes (0° : vertical).
    contrast, noise, snr :
        Contraste tablier − eau (DN), écart-type du bruit estimé sur l'eau,
        rapport des deux.
    shadow :
        Ombre détectée (``{"offset", "width", "depth"}``, en pixels et DN,
        offset relatif à l'axe du pont), ou None.
    edges_used :
        Rives exploitées par la voie bords (``"gauche"``, ``"droite"``).
    length, phase_span :
        Longueur de pont exploitée (pixels) et écart maximal entre les
        distances distinctes des pixels à l'axe, près de l'axe (pixels) ;
        au-delà du pas des classes (1/``oversample``), un avertissement
        signale un profil mal suréchantillonné.
    regime :
        ``"ligne"`` (tablier de moins de :data:`MIN_WIDTH_PX` pixels : non
        fiable), ``"pulse"`` ou ``"bords séparés"`` (voir
        :func:`bridge_feasibility`).
    profile_x, profile_y, model_y :
        Profil suréchantillonné (distance à l'axe, médiane par classe,
        fond retiré) et modèle ajusté, pour tracé et contrôle.
    warnings :
        Avertissements de mesure.
    """

    frequency: NDArray[np.float64]
    mtf: NDArray[np.float64]
    u_mtf: NDArray[np.float64]
    valid: NDArray[np.bool_]
    mtf_pulse: NDArray[np.float64]
    u_pulse: NDArray[np.float64]
    valid_pulse: NDArray[np.bool_]
    mtf_edge: NDArray[np.float64]
    u_edge: NDArray[np.float64]
    valid_edge: NDArray[np.bool_]
    mtf_model: NDArray[np.float64]
    width: float
    u_width: float
    sigma_lsf: float
    ring: float
    fwhm_lsf: float
    u_fwhm_lsf: float
    angle_deg: float
    contrast: float
    noise: float
    snr: float
    shadow: dict | None
    edges_used: list[str]
    length: float
    phase_span: float
    regime: str
    profile_x: NDArray[np.float64]
    profile_y: NDArray[np.float64]
    model_y: NDArray[np.float64]
    warnings: list[str] = field(default_factory=list)

    def value_at(self, f: float) -> float:
        """MTF combinée à la fréquence ``f`` (NaN si non mesurable)."""
        return _interp_valid(self.frequency, self.mtf, self.valid, f)

    def uncertainty_at(self, f: float) -> float:
        """Incertitude-type de la MTF combinée à ``f``."""
        return _interp_valid(self.frequency, self.u_mtf, self.valid, f)

    @property
    def mtf_nyquist(self) -> float:
        """MTF à Nyquist (0,5 cycle par pixel), NaN si non mesurable."""
        return self.value_at(0.5)

    @property
    def u_mtf_nyquist(self) -> float:
        """Incertitude-type de la MTF à Nyquist."""
        return self.uncertainty_at(0.5)

    def frequency_at(self, level: float = 0.5) -> float:
        """Première fréquence où la MTF combinée passe sous ``level`` (MTF50 par défaut)."""
        f, m, ok = self.frequency, self.mtf, self.valid
        for i in range(1, f.size):
            if ok[i] and ok[i - 1] and m[i - 1] >= level > m[i]:
                return float(np.interp(level, [m[i], m[i - 1]], [f[i], f[i - 1]]))
        return float("nan")


def _interp_valid(f: NDArray, y: NDArray, ok: NDArray, f0: float) -> float:
    i = np.searchsorted(f, f0)
    lo, hi = max(i - 1, 0), min(i, f.size - 1)
    if not (ok[lo] and ok[hi]):
        return float("nan")
    return float(np.interp(f0, f[lo:hi + 1], y[lo:hi + 1])) if hi > lo else float(y[lo])


# ---------------------------------------------------------------------------
# Géométrie
# ---------------------------------------------------------------------------
def _find_line(img: NDArray[np.float64]) -> tuple[NDArray, NDArray, float]:
    """Axe du pont par analyse en composantes principales des pixels clairs."""
    ny, nx = img.shape
    rr, cc = np.mgrid[0:ny, 0:nx]
    top = np.quantile(img, 0.995)
    if top <= 0:
        raise ValueError("Aucun pont détecté : pas de structure plus claire (ou plus sombre) que l'eau.")
    sel = img > 0.5 * top
    pts = np.column_stack([cc[sel], rr[sel]]).astype(float)
    wts = img[sel]
    for _ in range(4):
        p0 = np.average(pts, axis=0, weights=wts)
        cov = np.cov((pts - p0).T, aweights=wts)
        evals, evecs = np.linalg.eigh(cov)
        u = evecs[:, 1]
        n = np.array([-u[1], u[0]])
        d = (pts - p0) @ n
        mad = 1.4826 * np.median(np.abs(d - np.median(d))) + 0.5
        keep = np.abs(d - np.median(d)) < 3 * mad
        if keep.all():
            break
        pts, wts = pts[keep], wts[keep]
    elong = float(np.sqrt(evals[1] / max(evals[0], 1e-12)))
    if u[1] < 0:  # orientation canonique : le long du pont vers les lignes croissantes
        u = -u
    return p0, u, elong


def _coords(shape: tuple[int, int], p0: NDArray, u: NDArray) -> tuple[NDArray, NDArray]:
    ny, nx = shape
    rr, cc = np.mgrid[0:ny, 0:nx]
    pts = np.column_stack([cc.ravel(), rr.ravel()]).astype(float) - p0
    n = np.array([-u[1], u[0]])
    return pts @ n, pts @ u


def _binned(d: NDArray, v: NDArray, half: float, step: float) -> tuple[NDArray, NDArray, NDArray]:
    """Profil médian par classes de largeur ``step`` sur [-half, half]."""
    edges = np.arange(-half, half + step / 2, step)
    idx = np.digitize(d, edges) - 1
    ok = (idx >= 0) & (idx < edges.size - 1)
    idx, v = idx[ok], v[ok]
    order = np.argsort(idx, kind="stable")
    idx, v = idx[order], v[order]
    bounds = np.searchsorted(idx, np.arange(edges.size))
    x, y, n = [], [], []
    for k in range(edges.size - 1):
        seg = v[bounds[k]:bounds[k + 1]]
        if seg.size:
            x.append((edges[k] + edges[k + 1]) / 2)
            y.append(np.median(seg))
            n.append(seg.size)
    return np.asarray(x), np.asarray(y), np.asarray(n, dtype=float)


# ---------------------------------------------------------------------------
# Ajustement et voies de mesure
# ---------------------------------------------------------------------------
def _fit(x: NDArray, y: NDArray, n: NDArray, p_init: NDArray, shadow: bool, half: float,
         ring: bool = False) -> NDArray:
    """
    Ajuste le modèle du profil (moindres carrés robustes, pondérés par les effectifs des classes).

    ``ring`` : le paramètre de rehaussement ``a`` est libre ; sinon il
    reste à sa valeur initiale.
    """
    lo = [0.0, -half, 0.02, 0.05, -np.inf, -np.inf, -0.3]
    hi = [np.inf, half, 2 * half, 6.0, np.inf, np.inf, 0.6]
    if shadow:
        # Écart au bord du tablier : du côté choisi à l'initialisation
        # (un changement de côté traverserait le tablier).
        if p_init[8] >= 0:
            lo += [0.0, 0.0, 0.2]
            hi += [np.inf, half, 2 * half]
        else:
            lo += [0.0, -half, 0.2]
            hi += [np.inf, -0.0, 2 * half]
    lo, hi = np.array(lo, float), np.array(hi, float)
    p_full = np.array(p_init[:lo.size], dtype=float)
    free = np.ones(lo.size, bool)
    if not ring:
        free[6] = False
    p0 = np.clip(p_full[free], lo[free] + 1e-9, hi[free] - 1e-9)
    wts = np.sqrt(n)

    def expand(q):
        pp = p_full.copy()
        pp[free] = q
        return pp
    scale = 3.0 * np.median(wts) * _noise_scale(y, x, p_full, shadow)
    res = least_squares(lambda q: wts * (_profile_model(expand(q), x, shadow) - y), p0,
                        bounds=(lo[free], hi[free]), loss="soft_l1", f_scale=scale)
    return expand(res.x)


def _noise_scale(y: NDArray, x: NDArray, p: NDArray, shadow: bool) -> float:
    r = y - _profile_model(p, x, shadow)
    return float(1.4826 * np.median(np.abs(r - np.median(r))) + 1e-9)


def _one_sided(x: NDArray, r: NDArray, par: NDArray) -> bool:
    """
    Le creux résiduel autour du tablier est-il d'un seul côté ?

    Une ombre portée n'est que d'un côté du pont ; le lobe négatif d'un
    rehaussement (produit restauré) creuse les deux côtés également.
    """
    c, w = par[1], par[2]
    reach = w / 2 + 3 * np.sqrt(par[3] ** 2 + 1 / 12) + max(w, 4.0)
    left = -np.sum(np.clip(r[(x < c - w / 2) & (x > c - reach)], None, 0))
    right = -np.sum(np.clip(r[(x > c + w / 2) & (x < c + reach)], None, 0))
    return bool(abs(left - right) > 0.5 * (left + right + 1e-12))


def _lsf_spectrum(par: NDArray[np.float64], f: NDArray[np.float64]) -> NDArray[np.float64]:
    """TF (réelle, signée) de la LSF modèle normalisée : gaussienne ⊗ pixel ⊗ [-a, 1+2a, -a]."""
    s, ring = par[3], par[6]
    return (np.exp(-2 * np.pi ** 2 * s ** 2 * f ** 2) * np.sinc(f)
            * (1 + 2 * ring - 2 * ring * np.cos(2 * np.pi * f)))


def _pulse_mtf(x, p_prof, par, shadow, f, step):
    """
    Voie pulse : |P(f)| / |T(f)|.

    Le profil est décomposé en modèle ajusté + résidu. La TF du modèle est
    exacte (T·H) ; seule celle du résidu, petit, est calculée sur les
    classes. La MTF reste celle des données (la TF est linéaire), sans
    l'erreur d'échantillonnage des classes sur la partie dominante.
    """
    phase = np.exp(-2j * np.pi * np.outer(f, x))
    resid = p_prof - (_profile_model(par, x, shadow) - (par[4] + par[5] * x))
    tc = _target_spectrum(par, f, shadow)
    pf = np.abs(tc * _lsf_spectrum(par, f) + (phase @ resid) * step)
    tf = np.abs(tc)
    m = pf / np.maximum(tf, 1e-12)
    t0 = np.abs(_target_spectrum(par, np.array([0.0]), shadow))[0]
    if t0 >= 0.5 * tf.max() and m[0] > 0:
        m = m / m[0]
    return m, tf / max(tf.max(), 1e-12)


def _edge_windows(par, shadow, half):
    """
    Rives exploitables et demi-largeurs de fenêtre (côté tablier, côté eau).

    Côté tablier, la fenêtre se limite au support de la LSF, pour ne pas
    capter la structure du tablier (marquages, véhicules, garde-corps) ;
    côté eau, homogène, elle s'étend davantage. Vide si le tablier est trop
    étroit pour séparer les deux rives.
    """
    c, w, s = par[1], par[2], par[3]
    s_eff = np.sqrt(s ** 2 + 1 / 12)
    h_in = 3 * s_eff + 1.0
    if w / 2 < h_in:
        return [], (h_in, h_in)
    h_out = max(h_in, min(w / 2, 2 * h_in))
    edges = [("gauche", c - w / 2, 1.0), ("droite", c + w / 2, -1.0)]
    if shadow:
        a_s, c_s, w_s = _shadow_geometry(par)
        edges = [e for e in edges if abs(c_s - e[1]) > h_out + w_s / 2 + h_in]
    edges = [e for e in edges if abs(e[1]) + h_out <= half]
    return edges, (h_in, h_out)


def _edge_mtf(x, p_prof, par, shadow, edges, hw, f, step):
    """
    Voie bords : LSF de chaque rive.

    Comme pour la voie pulse, le profil est décomposé en modèle + résidu :
    la LSF modèle de la rive a une TF exacte (A·H), sans fenêtre ; seule la
    dérivée du résidu est fenêtrée autour de la rive (fenêtre courte côté
    tablier, plus longue côté eau) et corrigée de la différence centrée.
    """
    if not edges:
        return np.full(f.size, np.nan)
    resid = p_prof - (_profile_model(par, x, shadow) - (par[4] + par[5] * x))
    q = np.gradient(resid, step)
    phase = np.exp(-2j * np.pi * np.outer(f, x))
    hmod = par[0] * _lsf_spectrum(par, f)
    corr = np.abs(np.sinc(2 * f * step))  # dérivée par différences centrées
    out = []
    h_in, h_out = hw
    for _, xe, sgn in edges:
        # sgn > 0 : rive gauche, tablier à droite (x > xe) ; sgn < 0 : l'inverse
        inside = (x - xe) * sgn > 0
        u = np.clip(np.abs(x - xe) / np.where(inside, h_in, h_out), 0, 1)
        win = np.where(u < 0.5, 1.0, 0.5 * (1 + np.cos(np.pi * (u - 0.5) / 0.5)))
        lf = np.abs(hmod * np.exp(-2j * np.pi * f * xe) + (phase @ (sgn * q * win)) * step / np.maximum(corr, 1e-12))
        if lf[0] <= 0:
            return np.full(f.size, np.nan)
        out.append(lf / lf[0])
    return np.mean(out, axis=0)


def _model_mtf(s: float, ring: float, f: NDArray) -> NDArray:
    h = 1 + 2 * ring - 2 * ring * np.cos(2 * np.pi * f)
    return np.exp(-2 * np.pi ** 2 * s ** 2 * f ** 2) * np.abs(np.sinc(f) * h)


# ---------------------------------------------------------------------------
# Mesure
# ---------------------------------------------------------------------------
def measure_mtf_bridge(
    image: NDArray,
    *,
    oversample: int = 4,
    half_width: float | None = None,
    shadow: ShadowMode = "auto",
    ringing: ShadowMode = "auto",
    angle_bias_deg: float = 0.0,
    min_target: float = 0.2,
    frequencies: NDArray | None = None,
    n_boot: int = 50,
    n_segments: int | None = None,
    seed: int = 0,
) -> BridgeMTFResult:
    """
    Mesure la MTF du système sur une zone contenant un tronçon de pont sur l'eau.

    La zone doit contenir un seul tablier rectiligne qui la traverse, sur
    de l'eau de part et d'autre, sans rive ni berge. Largeur, position,
    orientation et polarité (tablier plus clair ou plus sombre que l'eau)
    sont estimées sur l'image.

    Parameters
    ----------
    image :
        Zone 2D (une bande).
    oversample :
        Classes du profil par pixel (pas 1/``oversample``).
    half_width :
        Demi-étendue du profil autour de l'axe (pixels). Par défaut, la
        demi-largeur du tablier plus 10 pixels.
    shadow :
        ``"auto"`` : ombre ajustée si elle améliore nettement le modèle ;
        ``"on"`` / ``"off"`` : imposée ou exclue.
    ringing :
        Paramètre de rehaussement ``a`` de la LSF modèle : ``"auto"``
        (libéré s'il améliore nettement l'ajustement, par exemple sur un
        produit restauré), ``"on"`` ou ``"off"`` (a = 0).
    angle_bias_deg :
        Erreur ajoutée à l'orientation estimée du pont, en degrés (0 par
        défaut). Sert aux études de sensibilité à la précision de l'angle
        (docs/technique/mtf/pont.md) ; pas à la mesure.
    min_target :
        Voie pulse : fréquences retenues où le spectre de la cible dépasse
        cette fraction de son maximum.
    frequencies :
        Fréquences d'évaluation (cycles par pixel) ; par défaut 0 à 1 par
        pas de 0,005.
    n_boot :
        Tirages du bootstrap par tronçons (incertitudes).
    n_segments :
        Nombre de tronçons le long du pont ; par défaut un tronçon par
        6 pixels de longueur, entre 8 et 40.
    seed :
        Graine du bootstrap.

    Returns
    -------
    BridgeMTFResult
    """
    img = np.asarray(image, dtype=float)
    if img.ndim != 2 or min(img.shape) < 16:
        raise ValueError("Image 2D d'au moins 16 × 16 pixels attendue.")
    if oversample < 1:
        raise ValueError("oversample doit être ≥ 1.")
    step = 1.0 / oversample
    f = np.arange(0, 1.0 + 1e-9, 0.005) if frequencies is None else np.asarray(frequencies, float)
    warnings: list[str] = []

    # Polarité et fond
    med = float(np.median(img))
    hi = np.quantile(img, 0.995) - med
    lo = med - np.quantile(img, 0.005)
    polarity = 1.0 if hi >= lo else -1.0
    work = polarity * (img - med)

    # Axe, puis affinage par tronçons
    p0, u, elong = _find_line(work)
    if elong < 3:
        raise ValueError(f"Aucune structure linéaire nette (élongation {elong:.1f} < 3).")
    d, t = _coords(img.shape, p0, u)
    vals = work.ravel()
    for _ in range(3):
        xb, yb, _n = _binned(d, vals, min(40.0, max(img.shape) / 2), 0.5)
        base = np.median(np.r_[yb[:6], yb[-6:]])
        top = yb.max() - base
        above = xb[yb - base > 0.5 * top]
        w0 = max(float(np.ptp(above)) + 0.5, 0.5)
        near = np.abs(d) < w0 / 2 + 3
        seg_edges = np.linspace(t[near].min(), t[near].max(), 9)
        tc, dc = [], []
        for a, b in zip(seg_edges[:-1], seg_edges[1:]):
            m = near & (t >= a) & (t < b)
            wv = np.clip(vals[m] - base, 0, None)
            if wv.sum() > 0:
                tc.append((a + b) / 2)
                dc.append(np.average(d[m], weights=wv))
        slope, icpt = np.polyfit(tc, dc, 1)
        n = np.array([-u[1], u[0]])
        p0 = p0 + icpt * n
        ang = np.arctan(slope)
        u = np.array([u[0] * np.cos(ang) - u[1] * np.sin(ang), u[0] * np.sin(ang) + u[1] * np.cos(ang)])
        u /= np.linalg.norm(u)
        d, t = _coords(img.shape, p0, u)
        if abs(icpt) < 0.01 and abs(slope) < 1e-4:
            break

    # Affinage : position du profil modèle ajustée tronçon par tronçon (les
    # tronçons coupés par le bord de l'image sont écartés), puis droite.
    half = float(half_width) if half_width is not None else w0 / 2 + 10.0
    for _ in range(4):
        sel = np.abs(d) <= half
        xb, yb, nb = _binned(d[sel], vals[sel], half, step)
        far = np.abs(xb) > w0 / 2 + 4
        b0g = float(np.median(yb[far])) if far.any() else 0.0
        pg = _fit(xb, yb, nb, np.array([max(yb.max() - b0g, 1e-6), 0.0, w0, 0.6, b0g, 0.0, 0.0]), False, half)
        w0 = float(pg[2])
        t_sel, d_sel, v_sel = t[sel], d[sel], vals[sel]
        core = np.abs(d_sel - pg[1]) < pg[2] / 2 + 2
        nseg_g = int(np.clip(np.ptp(t_sel[core]) / 12, 4, 16))
        seg_edges = np.linspace(t_sel[core].min(), t_sel[core].max(), nseg_g + 1)
        tc, dc, wc = [], [], []
        for a, b in zip(seg_edges[:-1], seg_edges[1:]):
            m = (t_sel >= a) & (t_sel < b)
            if m.sum() < 20 or np.ptp(d_sel[m]) < 1.8 * half:  # tronçon tronqué par le bord
                continue
            dm, vm = d_sel[m], v_sel[m]

            def res(q, dm=dm, vm=vm):
                pp = pg.copy()
                pp[0], pp[1], pp[4] = q
                return _profile_model(pp, dm, False) - vm
            fit = least_squares(res, [pg[0], pg[1], pg[4]], loss="soft_l1",
                                f_scale=3 * _noise_scale(v_sel, d_sel, pg, False))
            tc.append(np.mean(t_sel[m]))
            dc.append(fit.x[1])
            wc.append(m.sum())
        if len(tc) < 3:
            break
        slope, icpt = np.polyfit(tc, dc, 1, w=np.sqrt(wc))
        n = np.array([-u[1], u[0]])
        p0 = p0 + icpt * n
        ang = np.arctan(slope)
        u = np.array([u[0] * np.cos(ang) - u[1] * np.sin(ang), u[0] * np.sin(ang) + u[1] * np.cos(ang)])
        u /= np.linalg.norm(u)
        d, t = _coords(img.shape, p0, u)
        if abs(icpt) < 1e-3 and abs(slope) < 1e-5:
            break

    if angle_bias_deg:
        # Erreur d'orientation imposée : rotation de l'axe autour de son centre
        b = np.radians(angle_bias_deg)
        u = np.array([u[0] * np.cos(b) - u[1] * np.sin(b), u[0] * np.sin(b) + u[1] * np.cos(b)])
        d, t = _coords(img.shape, p0, u)

    half = float(half_width) if half_width is not None else w0 / 2 + 10.0
    sel = np.abs(d) <= half
    d_s, t_s, v_s = d[sel], t[sel], vals[sel]
    length = float(np.ptp(t_s[np.abs(d_s) < w0 / 2 + 1])) if np.any(np.abs(d_s) < w0 / 2 + 1) else 0.0
    angle_deg = float(np.degrees(np.arctan2(u[0], u[1])))
    # Suréchantillonnage effectif : écart maximal entre distances distinctes
    # près de l'axe. Un pont aligné sur la grille, ou à un angle de pente
    # rationnelle simple (45° : distances espacées de 1/√2 pixel), laisse
    # des trous plus larges qu'une classe : le profil se replie.
    core = np.unique(np.round(d_s[np.abs(d_s) < w0 / 2 + 3], 6))
    phase_span = float(np.max(np.diff(core))) if core.size > 1 else float("inf")
    if phase_span > step:
        warnings.append(f"Profil mal suréchantillonné : distances espacées jusqu'à {phase_span:.2f} pixel "
                        f"(classe : {step:.2f}) ; pont aligné sur la grille ou à un angle de pente "
                        "rationnelle simple (45°…). MTF non fiable.")

    # Ajustement du modèle sur le profil complet
    xb, yb, nb = _binned(d_s, v_s, half, step)
    tails = np.abs(xb) > w0 / 2 + 4
    b0 = float(np.median(yb[tails])) if tails.any() else 0.0
    p_init = np.array([max(yb.max() - b0, 1e-6), 0.0, w0, 0.6, b0, 0.0, 0.0])
    par = _fit(xb, yb, nb, p_init, False, half)

    def bic(p, sh, k):
        res = nb * (yb - _profile_model(p, xb, sh)) ** 2
        s2 = np.sum(res) / nb.sum()
        return xb.size * np.log(s2) + k * np.log(xb.size)

    # Rehaussement : libéré s'il améliore nettement l'ajustement (produit
    # restauré). Laissé à 0 sinon : libre, il se compense avec la largeur
    # et le flou sur un tablier étroit.
    use_ring = ringing == "on"
    if ringing in ("auto", "on"):
        par_r = _fit(xb, yb, nb, par, False, half, ring=True)
        if ringing == "on" or bic(par_r, False, 7) < bic(par, False, 6) - 10:
            par, use_ring = par_r, True
    use_shadow = shadow == "on"
    if shadow in ("auto", "on"):
        r = yb - _profile_model(par, xb, False)
        j = int(np.argmin(r))
        side = 1.0 if xb[j] >= par[1] else -1.0
        gap0 = max(abs(xb[j] - par[1]) - par[2] / 2 - 1.0, 0.0)
        ps_init = np.r_[par, max(-r[j], 1e-6), side * max(gap0, 1e-3), 2.0]
        par_s = _fit(xb, yb, nb, ps_init, True, half, ring=use_ring)
        if shadow == "on":
            par = par_s
        else:
            k0 = 6 + use_ring
            if bic(par_s, True, k0 + 3) < bic(par, False, k0) - 10 and _one_sided(xb, r, par):
                par, use_shadow = par_s, True

    def measure(xx, yy, pp):
        prof = yy - (pp[4] + pp[5] * xx)
        mp, tgt = _pulse_mtf(xx, prof, pp, use_shadow, f, step)
        edges, hw = _edge_windows(pp, use_shadow, half)
        me = _edge_mtf(xx, prof, pp, use_shadow, edges, hw, f, step)
        return mp, tgt, me, edges

    mtf_p, target, mtf_e, edges = measure(xb, yb, par)

    # Bootstrap par tronçons
    rng = np.random.default_rng(seed)
    nseg = n_segments or int(np.clip(length / 6, 8, 40))
    seg_id = np.clip(((t_s - t_s.min()) / (np.ptp(t_s) + 1e-9) * nseg).astype(int), 0, nseg - 1)
    groups = [np.flatnonzero(seg_id == k) for k in range(nseg)]
    boot_p, boot_e, boot_w, boot_s, boot_a = [], [], [], [], []
    for _ in range(n_boot):
        pick = np.concatenate([groups[k] for k in rng.integers(0, nseg, nseg)])
        xr, yr, nr = _binned(d_s[pick], v_s[pick], half, step)
        pr = _fit(xr, yr, nr, par, use_shadow, half, ring=use_ring)
        mp, _, me, _ = measure(xr, yr, pr)
        boot_p.append(mp)
        boot_e.append(me)
        boot_w.append(pr[2])
        boot_s.append(pr[3])
        boot_a.append(pr[6])
    boot_p, boot_e = np.array(boot_p), np.array(boot_e)
    u_p = np.std(boot_p, axis=0, ddof=1)
    u_e = np.std(boot_e, axis=0, ddof=1) if edges else np.full(f.size, np.nan)

    valid_p = target >= min_target
    valid_e = np.isfinite(mtf_e) & np.isfinite(u_e) if edges else np.zeros(f.size, bool)
    wp = np.where(valid_p, 1 / np.maximum(u_p, 1e-12) ** 2, 0.0)
    we = np.where(valid_e, 1 / np.maximum(np.nan_to_num(u_e, nan=np.inf), 1e-12) ** 2, 0.0)
    wsum = wp + we
    valid = wsum > 0
    with np.errstate(invalid="ignore", divide="ignore"):
        comb = (wp * mtf_p + we * np.nan_to_num(mtf_e)) / wsum
        boot_c = (wp * boot_p + we * np.nan_to_num(boot_e)) / wsum
    u_c = np.std(boot_c, axis=0, ddof=1)
    comb = np.where(valid, comb, np.nan)
    u_c = np.where(valid, u_c, np.nan)

    # Résumés
    model_full = _profile_model(par, xb, use_shadow)
    resid = yb - model_full
    far = np.abs(xb - par[1]) > par[2] / 2 + 4
    noise_pix = vals[sel][np.abs(d_s - par[1]) > par[2] / 2 + 4] - (par[4] + par[5] * d_s[np.abs(d_s - par[1]) > par[2] / 2 + 4])
    noise = float(1.4826 * np.median(np.abs(noise_pix - np.median(noise_pix)))) if noise_pix.size else float("nan")
    contrast = float(par[0])
    s_fit, ring_fit = float(par[3]), float(par[6])
    fw = _lsf_fwhm(s_fit, ring_fit)
    u_fw = float(np.nanstd([_lsf_fwhm(s, a) for s, a in zip(boot_s, boot_a)], ddof=1))
    width = float(par[2])
    u_width = float(np.std(boot_w, ddof=1))
    regime = "bords séparés" if edges else ("ligne" if width < MIN_WIDTH_PX else "pulse")
    if regime == "ligne":
        warnings.append(f"Tablier de {width:.2f} pixel (< {MIN_WIDTH_PX}) : largeur et flou se confondent "
                        "sans largeur connue ; MTF biaisée (surestimée de 5 à 35 % à Nyquist en simulation).")
    if not far.any():
        warnings.append("Profil trop court pour estimer le fond : augmenter half_width.")
    shadow_info = None
    if use_shadow:
        a_s, c_s, w_s = _shadow_geometry(par)
        shadow_info = {"offset": float(c_s - par[1]), "width": float(w_s), "depth": float(a_s)}

    return BridgeMTFResult(
        frequency=f, mtf=comb, u_mtf=u_c, valid=valid,
        mtf_pulse=np.where(valid_p, mtf_p, np.nan), u_pulse=np.where(valid_p, u_p, np.nan), valid_pulse=valid_p,
        mtf_edge=np.where(valid_e, mtf_e, np.nan), u_edge=np.where(valid_e, u_e, np.nan), valid_edge=valid_e,
        mtf_model=_model_mtf(s_fit, ring_fit, f),
        width=width, u_width=u_width, sigma_lsf=s_fit, ring=ring_fit, fwhm_lsf=fw, u_fwhm_lsf=u_fw,
        angle_deg=angle_deg, contrast=contrast * polarity, noise=noise,
        snr=float(contrast / noise) if noise > 0 else float("inf"),
        shadow=shadow_info, edges_used=[e[0] for e in edges],
        length=length, phase_span=phase_span, regime=regime,
        profile_x=xb - par[1], profile_y=yb - (par[4] + par[5] * xb), model_y=model_full - (par[4] + par[5] * xb),
        warnings=warnings,
    )


# ---------------------------------------------------------------------------
# Combinaison et faisabilité
# ---------------------------------------------------------------------------
def combine_bridge_mtf(results: Sequence[BridgeMTFResult]) -> tuple[NDArray, NDArray, NDArray, NDArray]:
    """
    Combine plusieurs mesures (ponts ou tronçons) par moyenne pondérée.

    Chaque mesure contribue aux fréquences où elle est valide, avec un
    poids 1/u². Des ponts de largeurs différentes comblent ainsi les zéros
    du spectre de la cible les uns des autres.

    Returns
    -------
    frequency, mtf, u_mtf, valid
    """
    if not results:
        raise ValueError("Aucune mesure à combiner.")
    f = results[0].frequency
    for r in results[1:]:
        if r.frequency.shape != f.shape or not np.allclose(r.frequency, f):
            raise ValueError("Les mesures doivent partager la même grille de fréquences.")
    num = np.zeros(f.size)
    den = np.zeros(f.size)
    for r in results:
        w = np.where(r.valid, 1 / np.maximum(np.nan_to_num(r.u_mtf, nan=np.inf), 1e-12) ** 2, 0.0)
        num += w * np.nan_to_num(r.mtf)
        den += w
    valid = den > 0
    with np.errstate(invalid="ignore", divide="ignore"):
        return f, np.where(valid, num / den, np.nan), np.where(valid, 1 / np.sqrt(den), np.nan), valid


def bridge_feasibility(width_m: float, gsd_m: float, fwhm_lsf_px: float = 1.3,
                       min_target: float = 0.2, frequencies: NDArray | None = None) -> dict:
    """
    Prévoit, avant toute mesure, ce qu'un pont permet pour une GSD donnée.

    Trois régimes selon la largeur du tablier en pixels, ``w = width_m / gsd_m`` :

    - ``"ligne"`` (w < :data:`MIN_WIDTH_PX`) : largeur et flou ne se
      séparent pas sans donnée annexe ; mesure non fiable ;
    - ``"pulse"`` : MTF par division par le spectre du créneau, valable
      hors des zéros de ``sinc(w f)`` ;
    - ``"bords séparés"`` : les deux rives sont assez éloignées pour une
      mesure de bord chacune, sur toute la bande ; la voie pulse s'y ajoute.

    Parameters
    ----------
    width_m, gsd_m :
        Largeur approximative du tablier et GSD du capteur (mètres).
    fwhm_lsf_px :
        Largeur à mi-hauteur attendue de la LSF du système (pixels).
    min_target :
        Seuil de la voie pulse (voir :func:`measure_mtf_bridge`).
    frequencies :
        Fréquences examinées (cycles par pixel) ; par défaut 0 à 1.

    Returns
    -------
    dict
        ``width_px``, ``regime``, ``pulse_band`` (masque des fréquences où
        la voie pulse est valable), ``edges`` (voie bords disponible),
        ``nyquist`` (Nyquist mesurable), ``usable`` (mesure possible).
    """
    if width_m <= 0 or gsd_m <= 0:
        raise ValueError("Largeur et GSD doivent être positives.")
    f = np.arange(0, 1.0 + 1e-9, 0.005) if frequencies is None else np.asarray(frequencies, float)
    w = width_m / gsd_m
    # FWHM de gaussienne ⊗ pixel → s_eff = √(s² + 1/12) ≈ FWHM / 2,3548
    s_eff = max(fwhm_lsf_px / 2.3548, np.sqrt(1 / 12))
    edges = w / 2 >= 3 * s_eff + 1.0
    usable = w >= MIN_WIDTH_PX
    band = (np.abs(np.sinc(w * f)) >= min_target) & usable
    i_nyq = int(np.argmin(np.abs(f - 0.5)))
    regime = "bords séparés" if edges else ("pulse" if usable else "ligne")
    return {"width_px": float(w), "regime": regime, "pulse_band": band, "edges": bool(edges),
            "nyquist": bool(edges or band[i_nyq]), "usable": bool(usable)}
