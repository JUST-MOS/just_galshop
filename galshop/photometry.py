"""Direct photon-response AB integrals and optional survey effects."""
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np
from numba import njit

from .stellar import LINES

LINE_CENTERS = np.array(list(LINES.values()), dtype=float)


# SDSS main v2, (5-sigma magnitude, floor [mag], exponent slope).
V2 = {"u": (21.03, .02, .248), "g": (22.78, .01, .322),
      "r": (22.53, .01, .321), "i": (22.18, .01, .314), "z": (20.43, .02, .329)}
PC = 3.08567758e18  # cm


@dataclass(frozen=True)
class Filter:
    """Custom band. Increasing vacuum Angstroms and dimensionless R in d ln wavelength."""
    name: str
    wave: np.ndarray
    response: np.ndarray

    def weights(self):
        """Return quadrature nodes and normalized weights including lambda squared."""
        w = np.asarray(self.wave, dtype=float)
        t = np.asarray(self.response, dtype=float)
        if w.ndim != 1 or t.shape != w.shape or len(w) < 2 or not np.all(np.diff(w) > 0):
            raise ValueError("Response requires matching vectors and increasing wavelengths")
        # Keep custom knots even for bands narrower than the SDSS 1 Angstrom grid.
        grid = np.union1d(w, np.arange(np.ceil(w[0]), w[-1]))
        response = np.interp(grid, w, t)
        log_wave = np.log(grid)
        half = np.diff(log_wave) / 2
        coeff = (np.r_[half, 0.] + np.r_[0., half]) * response
        return grid, coeff * grid**2 / np.trapz(response, log_wave)


class _SDSS(Filter):
    """Only the original FSPS responses qualify for automatic survey presets."""


@lru_cache(None)
def sdss(bands="ugriz"):
    """Load named SDSS bands as vacuum Angstrom grids and photon responses."""
    with np.load(str(Path(__file__).parent / "assets" / "sdss.npz")) as data:
        filters = []
        for name in bands:
            wave = data["wave_" + name]
            response = data["response_" + name]
            wave.flags.writeable = response.flags.writeable = False
            filters.append(_SDSS(name, wave, response))
    return tuple(filters)


@lru_cache(None)
def _distances(cosmology):
    """Return the production redshift and luminosity distance [cm] grid."""
    grid = np.linspace(0., 2., 2000)
    return grid, cosmology.model().luminosityDistance(grid) * (PC*1e6 / (cosmology.H0/100))


@njit(nogil=True, boundscheck=True)
def _integrate(seds, picks, redshifts, wave, wavelengths, weights):
    """Integrate indexed L_lambda rows at redshifts on one weighted observer grid."""
    out = np.empty(len(picks))
    for i in range(len(picks)):
        a = 1. + redshifts[i]
        sed = seds[picks[i]]
        j = np.searchsorted(wave, wavelengths[0]/a, side="right") - 1
        left = wave[j]*a
        right = wave[j+1]*a
        slope = (sed[j+1] - sed[j]) / (right - left)
        total = 0.
        for k in range(len(weights)):
            w = wavelengths[k]
            while w > right:
                j += 1
                left = right
                right = wave[j+1]*a
                slope = (sed[j+1] - sed[j]) / (right - left)
            total += weights[k] * (sed[j] + slope * (w - left))
        out[i] = total
    return out


@njit(nogil=True, boundscheck=True)
def _add_lines(total, luminosity, centers, fwhm, picks, redshifts, wavelengths, weights):
    """Add integrated line contributions to continuum totals in place.

    Each pick selects a template's line luminosities in Lsun. Evaluate the
    rest-frame Gaussian (centres and FWHM in Angstrom) on the observed
    filter grid using the same weights and redshift convention as _integrate.
    Only tails below machine precision relative to the peak are omitted.
    """
    eps = np.finfo(np.float64).eps
    zmax = np.sqrt(-2.0 * np.log(eps))
    sigma = fwhm / 2.355
    half_width = sigma * zmax
    norm = 1.0 / (sigma * np.sqrt(2.0 * np.pi))
    nlines = centers.shape[0]
    for i in range(total.shape[0]):
        scale = 1.0 + redshifts[i]
        row = picks[i]
        acc = total[i]
        for j in range(nlines):
            low_obs = (centers[j] - half_width) * scale
            high_obs = (centers[j] + half_width) * scale
            if high_obs <= wavelengths[0] or low_obs >= wavelengths[-1]:
                continue
            low = np.searchsorted(wavelengths, low_obs)
            high = np.searchsorted(wavelengths, high_obs)
            if low >= high:
                continue
            lum = luminosity[row, j]
            for k in range(low, high):
                delta = wavelengths[k] / scale - centers[j]
                x = delta / sigma
                acc += weights[k] * lum * norm * np.exp(-0.5 * x * x)
        total[i] = acc


def magnitudes(wave, seds, picks, z, filters, cosmology=None, *, absolute=False,
               line_luminosity=None, line_fwhm=10.):
    """Return uncalibrated AB arrays keyed by band for selected rest Lsun/Å spectra.

    z is one observation redshift per row. Absolute uses z=0.1 at 10 pc.
    For separate lines supply integrated Lsun per template in LINES order,
    and a common rest-frame FWHM in Angstrom. The SED then holds continuum.
    Complete wavelength coverage is required by the direct integration kernel.
    """
    picks = np.asarray(picks, dtype=np.intp)
    if np.any((picks < 0) | (picks >= len(seds))) or seds.shape[1] != len(wave):
        raise ValueError("SED index or wavelength dimension mismatch")
    if line_luminosity is not None:
        if line_luminosity.shape != (len(seds), len(LINE_CENTERS)) or line_fwhm <= 0:
            raise ValueError("Supply one luminosity per template and line and a positive FWHM")
    if absolute:
        z = np.full(len(picks), .1)
        distance = 10.*PC
    else:
        z = np.asarray(z, dtype=float)
        if z.shape != picks.shape or not np.all(z > 0):
            raise ValueError("Apparent magnitudes require a positive z_obs per spectrum")
        if cosmology is None:
            raise ValueError("Apparent magnitudes require the simulation cosmology")
        distance = np.interp(z, *_distances(cosmology))
        high = z > 2.
        if high.any():
            distance[high] = cosmology.model().luminosityDistance(z[high]) * PC*1e6/(cosmology.H0/100)
    factor = 1e-10 * 3.846e33 / (299792458 * 4 * np.pi * 3631e-23)
    # Use vector/vector division. NumPy 1.21.2 here can flag a zero in
    # scalar/vector SIMD division even for a constant positive denominator.
    scale = np.full_like(z, factor) / ((1+z) * distance**2)
    out = {}
    for band in filters:
        w, weights = band.weights()
        if w[0] < wave[0]*(1+z.max()) or w[-1] > wave[-1]*(1+z.min()):
            raise ValueError("Incomplete redshifted SED coverage for " + band.name)
        total = _integrate(seds, picks, z, wave, w, weights)
        if line_luminosity is not None:
            _add_lines(total, line_luminosity, LINE_CENTERS, line_fwhm, picks, z, w, weights)
        out[band.name] = -2.5*np.log10(total * scale)
    return out


def calibration(model, gt, lgMs):
    """Return the common November zero point for type gt and physical log mass."""
    a, b = model.cal_red
    c, d = model.cal_blue
    return np.where(gt == 0, a, c) + np.where(gt == 0, b, d)*(lgMs - model.cal_pivot)


def v2_error(mag, band, params=V2):
    """Return v2-model scatter [mag] from params (m5, floor, slope) for apparent magnitudes mag and band."""
    return _v2_from_params(mag, params[band])


def _v2_from_params(mag, params):
    """Return v2-model scatter [mag] from (m5, floor, slope) params for apparent magnitudes mag."""
    m5, floor, slope = params
    phot = (2.5/np.log(10.)/5.) * 10.**(slope*(mag-m5))
    return np.sqrt(floor**2 + phot**2).astype(np.float32)


def observe(cat, filters, *, ec=False, noise=False, z0=.1, sigma_max=1., seed=42,
            ec_pair=(1.8, .8), noise_params=V2):
    """Return a shallow copy with optional EC columns then independent noisy apparent mags.

    ec: True (SDSS preset ec_pair), dict band -> [Q_red, Q_blue] or None.
    False: no EC. True requests SDSS preset; dicts map names.
    noise: True (SDSS v2 preset from noise_params for _SDSS bands only), dict
    band -> [m5, floor, slope] (explicit Gaussian model for any band), or callable sigma(mag). Missing dict
    entries disable that effect for that band.
    """
    out = dict(cat)
    rng = np.random.default_rng(seed)
    for band in filters:
        key = band.name
        if (ec is True or noise is True) and not isinstance(band, _SDSS):
            raise ValueError("Use explicit EC/noise dictionaries for custom filter " + key)
        q = ec_pair if ec is True else (ec or {}).get(key)
        mag = cat["m_" + key]
        if q is not None:
            shift = np.where(cat["gt"] == 0, q[0], q[1]) * (cat["z"]-z0)
            mag = mag - shift
            out["m_" + key + "_ec"] = mag
            out["M_" + key + "_ec"] = cat["M_" + key] - shift
        nspec = noise is True or (isinstance(noise, dict) and key in noise)
        if nspec:
            if noise is True:
                sig = v2_error(mag, key, noise_params)
            elif callable(noise[key]):
                sig = np.asarray(noise[key](mag))
            else:
                sig = _v2_from_params(mag, noise[key])
            # Production injection window. Non-detections keep their input value.
            use = sig <= sigma_max
            observed = mag.copy()
            observed[use] += rng.normal(size=int(use.sum())).astype(np.float32)*sig[use]
            out["m_" + key + "_obs"] = observed
            out["sigma_" + key] = sig
    return out
