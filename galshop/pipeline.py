"""High-level, in-memory catalogues and per-bin streaming."""
from concurrent.futures import ThreadPoolExecutor
from functools import partial
from time import monotonic

import numpy as np

from .geometry import read_halos
from .hod import populate
from .photometry import _SDSS, _distances, calibration, magnitudes, observe, sdss
from .pool import assign, mass_edge, selected_seds
from .stellar import grids


def _filters(filters):
    """Resolve the default SDSS filters or return a tuple with unique output keys."""
    bands = sdss() if filters is None else tuple(filters)
    names = [band.name for band in bands]
    columns = {name + suffix for name in names for suffix in ("", "_ec", "_obs")}
    if not names or len(columns) != 3*len(names):
        raise ValueError("Specify at least one filter and unique band names")
    return bands


def _render_chunk(sl, wave, sed, local, z, bands, model, shift, out, lines, line_fwhm):
    """Write apparent AB columns for slice sl from indexed SEDs and z; lines are integrated solar luminosity and line_fwhm rest Angstrom. Return None."""
    apparent = magnitudes(wave, sed, local[sl], z[sl], bands, model.geometry,
                          line_luminosity=lines, line_fwhm=line_fwhm)
    for key, m in apparent.items():
        out["m_"+key][sl] = m + shift[sl] if model.calibration else m


def _render(pool, picks, z, wave, bands, model, chunk, workers):
    """Return calibrated columns for pool and picks at redshift z using rest-Angstrom wave and bands, with line luminosity in integrated solar luminosity."""
    if chunk <= 0 or workers <= 0:
        raise ValueError("chunk and workers must be positive")
    sed, local, lines, stored_fwhm = selected_seds(pool["sed"], picks, pool.get("line_luminosity"))
    line_fwhm = stored_fwhm if stored_fwhm is not None else model.stellar.line_fwhm
    unique, inverse = np.unique(local, return_inverse=True)
    absolute = magnitudes(wave, sed, unique, None, bands, absolute=True,
                          line_luminosity=lines, line_fwhm=line_fwhm)
    out = {key: pool[key][picks] for key in ("gt", "lgMs", "sfr", "age_mw")}
    out.update(pool_index=picks, z=z)
    shift = None
    if model.calibration:
        mass_term = calibration(model, out["gt"], out["lgMs"])
        shift = mass_term + model.apparent_delta
    for band in bands:
        # Custom filters share the apparent-magnitude offset for M and m.
        mag = absolute[band.name][inverse]
        if model.calibration:
            delta = model.absolute_delta if isinstance(band, _SDSS) else model.apparent_delta
            mag += mass_term + delta
        out["M_"+band.name] = mag
        out["m_"+band.name] = np.empty(len(z))
    if model.geometry is None:
        raise ValueError("Photometry requires simulation cosmology.H0 and cosmology.Om0")
    _distances(model.geometry)  # Initialise the Colossus interpolation before starting threads.
    render = partial(_render_chunk, wave=wave, sed=sed, local=local, z=z, bands=bands,
                     model=model, shift=shift, out=out, lines=lines, line_fwhm=line_fwhm)
    slices = (slice(i, i+chunk) for i in range(0, len(z), chunk))
    if workers == 1 or len(z) <= chunk:
        for sl in slices:
            render(sl)
    else:
        with ThreadPoolExecutor(max_workers=workers) as executor:
            for _ in executor.map(render, slices):
                pass
    return out


def replay(mock, model, library, filters=None, *, cache=None, chunk=8192, workers=1, log=None):
    """Recompute a nonempty Mock slice using only bin_index, pool_index, gala_id and z.

    Return the 18 catalogue columns for ugriz, preserving input order. The
    library must be the one that generated the row indices.
    """
    bands = _filters(filters)
    wave, _ = grids(library.data)
    out = {key: np.asarray(mock[key]) for key in ("bin_index", "gala_id")}
    start = monotonic()
    bins = np.unique(out["bin_index"])
    for i, b in enumerate(bins, 1):
        rows = np.flatnonzero(out["bin_index"] == b)
        if log is not None:
            log.info("Photometry %d/%d (relative bin %d), %d galaxies, %.3f s elapsed",
                     i, len(bins), int(b), len(rows), monotonic() - start)
        pool = library.bin(model, model.first_bin + int(b), cache)
        block = _render(pool, np.asarray(mock["pool_index"])[rows], np.asarray(mock["z"])[rows],
                        wave, bands, model, chunk, workers)
        for key, values in block.items():
            if key not in out:
                out[key] = np.empty(len(out["gala_id"]), dtype=values.dtype)
            out[key][rows] = values
    return out


def iter_assignment(gal, model, library, cache=None):
    """Yield (b, ids, picks, pool) for complete occupied mass bins; gal Ms is linear Msun/h^2, b relative, picks pool indices."""
    rank_rng = np.random.default_rng(model.seeds.rank)
    blue_rng = np.random.RandomState(model.seeds.blue)
    # Express physical edges in the catalogue unit Msun/h^2, keeping [lo, hi).
    edges = mass_edge(model.first_bin + np.arange(model.n_bins + 1))
    indices = np.searchsorted(10.**edges * model.h**2, gal["Ms"], side="right") - 1
    for b in range(model.n_bins):
        rows = np.flatnonzero((indices == b) & gal["isin"])
        if not len(rows):
            continue
        pool = library.bin(model, model.first_bin + b, cache)
        ids, picks = assign(gal, rows, pool, model, rank_rng, blue_rng)
        yield b, ids, picks, pool


def iter_photometry(gal, model, library, filters=None, *, cache=None, chunk=8192, workers=1):
    """Yield noiseless Mock dictionaries for complete occupied mass bins of a populated Gala.

    Inputs: gal, model, library, filters; cache, chunk, workers.
    Outputs: Mock dictionaries with photometry in library band units and gal arrays.
    chunk controls only the apparent integration. Red ranks always span the
    entire bin and central/satellite class, independent of chunk size.
    """
    bands = _filters(filters)
    wave, _ = grids(library.data)
    for b, ids, picks, pool in iter_assignment(gal, model, library, cache):
        block = _render(pool, picks, gal["z_obs"][ids], wave, bands, model, chunk, workers)
        block["bin_index"] = np.full(len(ids), b, dtype=np.int64)
        block.update({k: v[ids] for k, v in gal.items()})
        yield block


def assignment(gal, model, library):
    """Return concatenated assignment arrays for all isin galaxies.

    Inputs: gal with gala_id, Ms (linear Msun/h^2), isin; model; library.
    Outputs: dict gala_id, bin_index (relative), pool_index, gt, lgMs (physical
    log10 solar), sfr (log10 sSFR), age_mw (Gyr).
    """
    parts = []
    for b, ids, picks, pool in iter_assignment(gal, model, library):
        parts.append({
            "gala_id": gal["gala_id"][ids],
            "bin_index": np.full(len(ids), b, dtype=np.int64),
            "pool_index": picks,
            "gt": pool["gt"][picks],
            "lgMs": pool["lgMs"][picks],
            "sfr": pool["sfr"][picks],
            "age_mw": pool["age_mw"][picks],
        })
    if not parts or sum(len(p["gala_id"]) for p in parts) != np.count_nonzero(gal["isin"]):
        mass = np.log10(gal["Ms"][gal["isin"]] / model.h**2)
        raise ValueError(f"HOD log10 stellar mass range [{mass.min():.4f}, {mass.max():.4f}] "
                         "in physical Msun is outside the template grid. Extend sfh.settings "
                         "first_bin/n_bins and rebuild the library.")
    return {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}


def generate(source, model, library, filters=None, *, fields=None, rs_unit="Mpc/h",
             rows=slice(None), cache=None, chunk=8192, workers=1, ec=False, noise=False,
             z0=.1, sigma_max=1.):
    """Generate a galaxy catalogue from halo columns or an open HDF5 group.

    See read_halos for units and mapping. A Library selects archive vs full
    recalculation. Return arrays with baseline M/m and optional observe columns.
    """
    bands = _filters(filters)
    halos = read_halos(source, model, fields=fields, rs_unit=rs_unit, rows=rows)
    gal = populate(halos, model)
    blocks = list(iter_photometry(gal, model, library, bands, cache=cache, chunk=chunk,
                                  workers=workers))
    if not blocks:
        raise ValueError("No galaxies in the survey volume and requested mass bins")
    cat = {k: np.concatenate([b[k] for b in blocks]) for k in blocks[0]}
    return observe(cat, bands, ec=ec, noise=noise, z0=z0, sigma_max=sigma_max,
                   seed=model.seeds.noise)
