"""SFH and rest-frame L_lambda from tabulated SSPs and empirical SDSS lines."""
from pathlib import Path

import h5py
import numpy as np
from scipy.linalg import cholesky
from scipy.special import gamma, gammainc

LINES = {"Ha": 6563, "Hb": 4861, "OII3727": 3727, "OIII5007": 5007,
         "NII6584": 6584, "SII6717": 6717, "SII6731": 6731, "OIII4959": 4959,
         "NeIII3869": 3869, "HeI5876": 5876, "OI6300": 6300}
META = np.round(np.arange(-1.2, .8, .01), 2)


def grids(data):
    """Return wavelengths [Å] and decreasing lookback ages [Gyr] from data.ssp directory or HDF5 file."""
    ssp = Path(data.ssp)
    if ssp.is_file():
        with h5py.File(ssp, "r") as f:
            return f["wave"][:], f["age"][:]
    with h5py.File(ssp / "Spec_Z_0.00.h5", "r") as f:
        return f["wave"][:], f["age"][:]


def _ssp(data, key):
    """Return SSP spectrum [Lsun/Å/Msun_initial] for data.ssp and metallicity key."""
    ssp = Path(data.ssp)
    if ssp.is_file():
        with h5py.File(ssp, "r") as f:
            return f[f"spec/{key:.2f}"][:]
    with h5py.File(ssp / f"Spec_Z_{key:.2f}.h5", "r") as f:
        return f["spec"][:]


def _linear(pair, offset):
    """Evaluate an intercept/slope pair at a log mass offset."""
    return pair[0] + pair[1]*offset


def _blue_shape(s0, kappa, tau, t0, target, returned):
    """Return s0 and kappa at target log sSFR using the 800-point grid."""
    upper = t0/tau
    grid = np.linspace(.01, 8., 800)
    original = gamma(kappa+1)*gammainc(kappa+1, upper)
    log_sfr = grid*np.log(upper)-upper
    log_integral = np.log(gamma(grid+1)) + np.log(gammainc(grid+1, upper))
    log_mass = np.log(tau*(1-returned)) + log_integral
    ssfr = (log_sfr-log_mass)/np.log(10.)-9.
    i = np.argmin(np.abs(ssfr-target))
    return s0-np.log10(np.exp(log_integral[i])/original), grid[i]


def histories(mass, gt, age, model, rng):
    """Draw SFH [Msun/yr], Av [mag], log Z/Zsun for mass [log Msun], gt (type), age [Gyr], model, rng.

    age is a decreasing lookback-age SSP grid in Gyr. rng is a local RandomState.
    Preserve the order shape -> intrinsic DRW -> correlated dust and metallicity.
    """
    s = model.stellar
    p = (s.red, s.blue)[gt]
    # age decreases in lookback [Gyr]; -age is increasing integration time.
    # Only time differences enter; no global age offset.
    time = -age
    n = len(mass)
    dm = mass - s.pivot
    # One scatter per call on purpose: amplitudes are properties of the mass bin.
    center = np.mean(mass) - s.pivot
    s0 = _linear(p.s0, dm)
    k = _linear(p.kappa, dm)
    t0 = 10.**(np.log10(p.t0[0]) + p.t0[1]*dm)  # Fitted shape parameter [Gyr]
    tau = 10.**(np.log10(p.tau[0]) + p.tau[1]*dm)
    scatter = _linear(p.shape_scatter, center)
    if gt == 0:
        # Sample fitted shape parameter t0, preserving the smooth analytic integral.
        new = 10.**(np.log10(t0) + rng.normal(0, scatter, n))
        s0 -= np.log10(gammainc(k+1, new/tau) / gammainc(k+1, t0/tau))
        t0 = new
    else:
        # Varying kappa to meet different sSFR.
        target = rng.normal(_linear(s.sfms, mass-10.), scatter, n)
        for i in range(n):
            s0[i], k[i] = _blue_shape(s0[i], k[i], tau[i], t0[i], target[i], s.returned)
    relative = (t0[:, None] - age) / tau[:, None]
    # Delayed exponential is defined only after onset.
    log_sfh = np.full_like(relative, -np.inf)
    np.log(relative, out=log_sfh, where=relative > 0)
    sfh = 10.**s0[:, None] * np.exp(log_sfh*k[:, None] - relative)
    sigma = _linear(p.drw_scatter, center)
    if sigma > 0:
        cov = sigma**2 * np.exp(-np.abs(np.subtract.outer(time, time))/p.drw_tau)
        cov += np.eye(len(time))*1e-10  # Small diagonal regularization for Cholesky
        drw = cholesky(cov, lower=True) @ rng.normal(size=(len(time), n))
        # Apply scatter in log space and renormalize.
        sfh = 10.**(np.log10(np.maximum(sfh, 1e-10)) + drw.T)

    # Match surviving stellar mass on the SSP age grid even without DRW.
    formed = np.log10(np.trapz(sfh, time)*(1-s.returned)) + 9
    sfh *= 10.**(mass-formed)[:, None]

    a, b = _linear(p.Av_scatter, center), _linear(p.Z_scatter, center)
    cross = p.rho * a * b
    da, dz = rng.multivariate_normal([0, 0], [[a*a, cross], [cross, b*b]], n).T
    # Original bin_to_theta and bin_to_spec_para bounds, before and after scatter.
    av = np.maximum(_linear(p.Av, dm), 0.) + da
    metallicity = _linear(p.lgZ, dm) + dz
    return sfh, np.maximum(av, 0.), np.clip(metallicity, -1.2, .8)


def _line_grid(path):
    """Read a corrected grid [10^42 erg/s], applying the original four-neighbour rule."""
    raw = np.genfromtxt(path, delimiter=",")[1:, 1:]
    values = raw.copy()
    for i, j in zip(*np.where(~np.isfinite(raw))):
        neighbours = []
        for x, y in ((i-1, j), (i+1, j), (i, j-1), (i, j+1)):
            if 0 <= x < raw.shape[0] and 0 <= y < raw.shape[1] and np.isfinite(raw[x, y]):
                neighbours.append(raw[x, y])
        values[i, j] = np.mean(neighbours) if len(neighbours) >= 2 else 0.
    return values


def _nearest(values, edges):
    """Return nearest bin-centre indices for an array of physical log quantities."""
    centers = .5*(edges[:-1]+edges[1:])
    return np.abs(values[:, None] - centers).argmin(axis=1)


def spectra(data, wave, age, sfh, av, metallicity, model, *, separate_lines=False):
    """Convolve sfh [Msun/yr] with SSPs for data, wave, age [Gyr], av [mag], metallicity, model.

    Return log mass [Msun], log sSFR [1/yr], mass-weighted age [Gyr] and
    rest L_lambda [Lsun/Å]. Use separate_lines=True on compact grids to
    return continuum and integrated line_luminosity [Lsun] in LINES order.
    The legacy combined spectrum requires resolved nebular profiles.
    """
    s = model.stellar
    # age decreases in lookback [Gyr]; -age is increasing integration time.
    # Only time differences enter; no global age offset.
    time = -age
    integral = np.trapz(sfh, time)
    mass = np.log10(integral*1e9*(1-s.returned))
    ssfr = np.log10(sfh[:, -1]) - mass
    age_mw = np.trapz((time[-1]-time)*sfh, time) / integral
    # SSP weighting uses gradient dt [yr], distinct from the SFH mass integral.
    dm = sfh * (np.abs(np.gradient(age))*1e9)
    sed = np.empty((len(mass), len(wave)))
    keys = np.array([META[np.argmin(abs(META-round(z, 2)))] for z in metallicity])
    for key in np.unique(keys):
        idx = np.flatnonzero(keys == key)
        sed[idx] = dm[idx] @ _ssp(data, key)
    # Charlot & Fall (2000) attenuation of the stellar continuum.
    sed *= np.exp(-av[:, None]/1.086 * (wave/5500.)**s.dust_index)
    if s.line_scale:
        # Quenched galaxies set to 1 dex below SFMS for the line lookup only.
        line_ssfr = np.maximum(ssfr, _linear(s.sfms, mass-10.) - 1.)
        row = _nearest(mass, np.arange(8.4, 12.01, .2))
        col = _nearest(line_ssfr, np.arange(-13., -7.95, .2))
        line_luminosity = np.empty((len(mass), len(LINES)))
        for j, (line, center) in enumerate(LINES.items()):
            grid = _line_grid(Path(data.lines) / (line + "_corrected_flux_grid.csv"))
            line_luminosity[:, j] = s.line_scale*grid[row, col]*1e42/3.828e33
            if not separate_lines:
                # Original high-resolution path for direct spectral comparisons.
                profile = np.exp(-.5*((wave-center)/(s.line_fwhm/2.355))**2)
                profile /= np.trapz(profile, wave)
                sed += line_luminosity[:, j, None]*profile
    out = dict(lgMs=mass, sfr=ssfr, age_mw=age_mw, sed=sed)
    if separate_lines and s.line_scale:
        out["line_luminosity"] = line_luminosity
    return out
