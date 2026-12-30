"""Vectorized iHOD sampling, following the 2026-12-23 production equations."""
from functools import lru_cache

import numpy as np
from scipy.special import erfc, lambertw

from .geometry import select, sky


def inverse_shmr(ms, p, h):
    """Map log stellar mass [Msun/h²] to log M200b [Msun/h] for HOD p."""
    # The original h=0.72 fits are stored in physical Msun.
    logh = np.log10(h)
    logm = ms - (p.ms0 + 2*logh)
    m = 10.**logm
    return p.mh1 + logh + p.beta*logm + m**p.delta / (1 + m**(-p.gamma)) - .5


@lru_cache(None)
def _table(p, h):
    """Return the SHMR interpolation grid keyed by HOD parameters and model h."""
    ms = np.linspace(0., 14., 28001)
    return inverse_shmr(ms, p, h), ms


def central(mh, p, h):
    """Return median log stellar mass and scatter in dex given log M200b."""
    mean = np.interp(mh, *_table(p, h))
    sigma = (p.sigma + p.eta*np.maximum(mh - (p.mh1 + np.log10(h)), 0.)) * np.log10(np.e)
    return mean, sigma


def occupation(ms, mh, p, h):
    """Return mean Nsat above log stellar threshold ms at log host mass mh."""
    return _occupation(ms, mh, p, h, *central(mh, p, h))


def _occupation(ms, mh, p, h, mean, sigma):
    """Evaluate Nsat(ms, mh) with the host SHMR mean and scatter already tabulated."""
    ncen = .5 * erfc((ms - mean) / sigma * np.sqrt(.5))
    # ZM15 (23–24): both 10^12 h^-2 Msun pivots expressed in h^-1 Msun.
    pivot = p.satellite_pivot + np.log10(h)
    offset = inverse_shmr(ms, p, h) - pivot
    sat = np.log10(p.B_sat) + p.beta_sat * offset + pivot
    cut = np.log10(p.B_cut) + p.beta_cut * offset + pivot
    return ncen * 10.**((mh-sat)*p.alpha_sat) * np.exp(-10.**(cut-mh))


def draw_masses(mass, model, seed):
    """For one batch of M200b and one seed return central/satellite Ms and local host indices."""
    p, h = model.hod, model.h
    rng = np.random.RandomState(seed)
    m = np.log10(mass)
    mean, sigma = central(m, p, h)
    cen = 10.**rng.normal(mean, sigma)
    means = _occupation(model.log_sat_min, m, p, h, mean, sigma)
    counts = rng.poisson(means)
    host = np.repeat(np.arange(len(m)), counts)
    mh = m[host]
    target = (1. - rng.random_sample(len(host))) * means[host]
    # Nsatc decreases monotonically. Failed fsolve calls used to return initial guesses.
    lo = np.full(len(host), model.log_sat_min, dtype=float)
    hi = np.full(len(host), 13.)
    mean_h, sigma_h = mean[host], sigma[host]
    if np.any(_occupation(hi, mh, p, h, mean_h, sigma_h) > target):
        raise ArithmeticError("Satellite mass inversion needs a larger upper bracket")
    for _ in range(42):
        mid = (lo + hi) / 2.
        below = _occupation(mid, mh, p, h, mean_h, sigma_h) > target
        lo = np.where(below, mid, lo)
        hi = np.where(below, hi, mid)
    return cen, 10.**((lo+hi)/2.), host


def _nfw(cmax, n, rng):
    """Return n sorted draws of r/rs up to cmax, using the Cs cumulative law."""
    u = np.sort(rng.random_sample(n) * (np.log(1 + cmax) - cmax/(1 + cmax)))
    # Invert log(1+c)-c/(1+c)=u on c>=0 with the real principal branch.
    return -1. / lambertw(-np.exp(-1. - u)).real - 1.


def _positions(host, cdm, rs, table, fc, seed):
    """Draw xyz satellite offsets in comoving Mpc/h given hosts, NFW table and batch seed."""
    rng = np.random.RandomState(seed)
    # Same truncated NFW lookup as Rsat and independent isotropic directions.
    size = np.searchsorted(table, fc * cdm[host])
    if np.any(size == 0):
        raise ArithmeticError("Empty NFW sampling interval")
    pick = (rng.random_sample(len(host)) * size).astype(np.intp)
    r = rs[host] * table[pick] / fc
    u = rng.uniform(-1., 1., len(host))
    phi = rng.uniform(0., 2.*np.pi, len(host))
    xy = r * np.sqrt(1. - u**2)
    return xy * np.cos(phi), xy * np.sin(phi), r*u


def populate(halos, model):
    """Realise mapped host rows as a dict of galaxies, all centrals then satellites.

    Ms is linear Msun/h². halo_id refers to the original input. z_pos is the
    Cartesian coordinate, z_obs includes RSD. Catalogue cuts are applied later.
    """
    cat = select(halos, model)
    mass = cat["mass"]
    n = len(mass)
    if not n:
        raise ValueError("No halos pass the host selection")
    p = model.hod
    rho = model.geometry.model().rho_m(0)
    r200 = (3*mass / (800*np.pi*rho))**(1/3) / 1000
    cdm = r200 / cat["rs"]
    count = min(model.batches, n)
    starts = np.arange(count+1) * (n//count) + np.minimum(np.arange(count+1), n % count)
    # Same SeedSequence.spawn order as the shared-memory batches.
    streams = np.random.SeedSequence(model.seeds.batches).spawn(2*count)
    seeds = [int(s.generate_state(1)[0]) for s in streams]
    cen = np.empty(n)
    sats, hosts = [], []
    for i, (lo, hi) in enumerate(zip(starts, starts[1:])):
        cen[lo:hi], sat, host = draw_masses(mass[lo:hi], model, seeds[i])
        sats.append(sat)
        hosts.append(host + lo)
    index = np.concatenate([np.arange(n)] + hosts)
    gal = dict(Ms=np.concatenate([cen] + sats), halo_id=cat["halo_id"][index],
               Mh_200m=mass[index], gala_id=np.arange(len(index)))
    if "source_row" in cat:
        gal["source_row"] = cat["source_row"][index]
    gal["name"] = np.where(gal["gala_id"] < n, b"c", b"s")
    rng = np.random.RandomState(model.seeds.galaxy)
    types = []
    for m, (q, mu) in ((mass, p.q_c), (mass[index[n:]], p.q_s)):
        fred = 1. - np.exp(-(m / (10.**q * model.h))**mu)
        types.append(((np.sign(fred - rng.random_sample(len(m))) + 1.)*.5).astype(int))
    gal["isred"] = np.concatenate(types)
    table = _nfw(cdm.max(), p.n_nfw, rng)
    for key, axis in zip(("x", "y", "z_pos"), "xyz"):
        gal[key] = cat[axis][index]
    start = n
    for host, seed in zip(hosts, seeds[count:]):
        offsets = _positions(host, cdm, cat["rs"], table, p.fc, seed)
        for key, offset in zip(("x", "y", "z_pos"), offsets):
            gal[key][start:start+len(host)] += offset
        start += len(host)
    if model.draw_random_positions:
        # Snapshot production sampled three Rand coordinates before velocities.
        for _ in range(3):
            rng.random_sample(len(index))
    for key in ("vx", "vy", "vz"):
        gal[key] = cat[key][index]
    for sl, alpha in ((slice(0, n), p.alpha_c), (slice(n, None), p.alpha_s)):
        sigma = cat["vrms"][index[sl]] * alpha * np.sqrt(1/3)
        draws = rng.normal(size=(3, len(sigma)))
        for key, draw in zip(("vx", "vy", "vz"), draws):
            gal[key][sl] += sigma * draw
    gal.update(sky(gal, model, cat.get("z_cos")))
    return gal
