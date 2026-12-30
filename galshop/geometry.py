"""Input mappings and observer-frame geometry, following model/hod.py."""
from functools import lru_cache

import numpy as np
from scipy.interpolate import interp1d

FIELDS = ("mass", "rs", "vrms", "x", "y", "z", "vx", "vy", "vz")


def _column(source, spec, rows):
    """Return selected rows of a scalar dataset or one mapped vector component."""
    if isinstance(spec, (list, tuple)):
        data, col = source[spec[0]], spec[1]
        return np.asarray(data[rows]) if col is None else np.asarray(data[rows, col])
    return np.asarray(source[spec][rows])


def read_halos(source, model, *, fields=None, rs_unit="Mpc/h", rows=slice(None)):
    """Read dict or HDF5 columns over a contiguous slice with partial field mapping.

    Return linear M200m [Msun/h], comoving xyz and rs [Mpc/h], physical
    velocities [km/s], optional central z_cos, host ID and original row index.
    """
    fields = fields or {}
    if rows.step not in (None, 1):
        raise ValueError("rows.step must be 1 or None")

    unknown = set(fields).difference(FIELDS, ("halo_id", "z_cos"))
    if unknown:
        raise KeyError(f"Unknown halo fields: {sorted(unknown)}")
    reps = fields.get("mass", "mass")
    n_total = len(source[reps[0]]) if isinstance(reps, (list, tuple)) else len(source[reps])
    source_row = (
        np.asarray(source["source_row"][rows], dtype=np.int64)
        if isinstance(source, dict) and "source_row" in source
        else np.arange(*rows.indices(n_total), dtype=np.int64)
    )

    out = {}
    for name in FIELDS:
        out[name] = _column(source, fields.get(name, name), rows).astype(float, copy=False)
    out["rs"] = out["rs"] / {"kpc/h": 1000.0, "Mpc/h": 1.0}[rs_unit]
    if "z_cos" in fields or (not fields and "z_cos" in source):
        out["z_cos"] = _column(source, fields.get("z_cos", "z_cos"), rows).astype(float, copy=False)

    if "halo_id" in fields or "halo_id" in source:
        out["halo_id"] = _column(source, fields.get("halo_id", "halo_id"), rows)
    else:
        out["halo_id"] = source_row.copy()
    out["source_row"] = source_row
    return out


@lru_cache(None)
def _chi_to_z(geometry, dense=False):
    """Return simulation chi [Mpc/h] to cosmological redshift interpolation."""
    grid = np.linspace(0., 1.5, 30000) if dense else np.linspace(0., 3., 10000)
    chi = geometry.model().comovingDistance(0., grid)
    return interp1d(chi, grid, bounds_error=False, fill_value="extrapolate")


def select(halos, model):
    """Return host columns above the linear M200m threshold, preserving order."""
    if model.name != "observer":
        return model.reference_select(halos)
    keep = halos["mass"] > 10.**model.log_host_min
    return {key: val[keep] for key, val in halos.items()}


def sky(gal, model, central_z=None):
    """Return RA/Dec [deg] and redshifts from galaxy positions and peculiar velocities.

    Positions are comoving Mpc/h and velocities physical km/s. An optional
    central_z vector replaces distance redshifts for the leading centrals only.
    """
    if model.name != "observer":
        return model.reference_sky(gal, central_z)
    x = gal["x"] - model.observer[0]
    y = gal["y"] - model.observer[1]
    z = gal["z_pos"] - model.observer[2]
    chi = np.sqrt(x * x + y * y + z * z)
    zcos = _chi_to_z(model.geometry)(chi)
    if central_z is not None:
        zcos[:len(central_z)] = central_z
    if model.rsd:
        vx, vy, vz = gal["vx"], gal["vy"], gal["vz"]
        zobs = zcos + (1.0 + zcos) * (vx * x + vy * y + vz * z) / chi / 299792.458
    else:
        zobs = zcos
    ra = np.degrees(np.arctan2(y, x)) % 360.0
    dec = np.degrees(np.arctan2(z, np.hypot(x, y)))
    isin = np.ones_like(chi, dtype=bool)
    return {"ra": ra, "dec": dec, "z_cos": zcos, "z_obs": zobs, "isin": isin}


def random_catalog(gal, settings):
    """Build legacy random catalog from galaxy z_obs.

    Args:
        gal: dict with 'z_obs' vector (dimensionless redshift).
        settings: dict with 'multiplier' (int), 'seed' (int),
            'ra' (two-element degrees bounds, may be unwrapped across 360),
            'dec' (two-element degrees bounds).

    Returns:
        dict with 'ra' (degrees, mod 360), 'dec' (degrees), 'z_obs' (dimensionless).
    """
    ra_bounds = settings['ra']
    dec_bounds = settings['dec']
    if ra_bounds is None or dec_bounds is None or len(ra_bounds) != 2 or len(dec_bounds) != 2:
        raise ValueError("ra and dec bounds must each have two elements")
    n = len(gal['z_obs']) * settings['multiplier']
    rng = np.random.RandomState(settings['seed'])
    ra = rng.uniform(ra_bounds[0], ra_bounds[1], size=n) % 360.0
    dec = rng.uniform(dec_bounds[0], dec_bounds[1], size=n)
    z_obs = rng.choice(gal['z_obs'], size=n, replace=True)
    return {'ra': ra, 'dec': dec, 'z_obs': z_obs}
