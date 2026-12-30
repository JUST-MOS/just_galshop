"""Mass-binned SED libraries and rank-correlated template assignment."""
from dataclasses import dataclass
from pathlib import Path

import h5py
import numpy as np
from scipy.special import ndtri
from scipy.stats import rankdata

from .config import Data, Stellar
from .products import check_bin
from .photometry import magnitudes, sdss
from .stellar import grids, histories, spectra


@dataclass(frozen=True)
class Rebuild:
    """Generate a fresh library with per_type rows of each population per bin."""
    per_type: int = 5000
    seed: int = 0


def rank_indices(sim_mh, pool_colors, rho, rng):
    """Map log halo masses to g-r pool indices at target Spearman rho.

    rng is a NumPy Generator. Returned int64 indices sample with replacement.
    """
    sim_mh = np.asarray(sim_mh, dtype=float)
    pool_colors = np.asarray(pool_colors, dtype=float)
    n, size = len(sim_mh), len(pool_colors)
    if n == 0:
        return np.empty(0, dtype=np.int64)
    if n == 1:
        return rng.integers(0, size, size=1)

    rho_p = 2. * np.sin(np.pi * float(rho) / 6.)
    # Standard normal inverse CDF on the open interval of empirical quantiles.
    scores = ndtri((rankdata(sim_mh, method="average") - .5) / n)
    if np.isclose(rho_p, 1., atol=1e-9):
        target = scores
    elif np.isclose(rho_p, 0., atol=1e-9):
        target = rng.standard_normal(n)
    else:
        target = rho_p*scores + np.sqrt(1. - rho_p**2)*rng.standard_normal(n)
    ranks = (rankdata(target, method="average") - 1.) / (n-1)
    mapped = np.round(ranks * (size-1)).astype(np.int64)
    return np.argsort(pool_colors)[np.clip(mapped, 0, size-1)]


def mass_edge(index):
    """Return the lower log10(Mstar/Msun) boundary of absolute bin index or indices."""
    return (80 + index) / 10.


def draw_bin(data, model, index, rebuild):
    """Draw one bin with independent seeds, red first.

    Return SFH [Msun/yr], Av [mag], log Z/Zsun, type and target log10 Msun.
    """
    _, age = grids(data)
    # Independent, reproducible bins even when the input occupies a subset.
    seq = np.random.SeedSequence([rebuild.seed, index])
    rng = np.random.RandomState(int(seq.generate_state(1)[0]))
    lower, upper = mass_edge(index), mass_edge(index + 1)
    blocks = []
    for gt in (0, 1):
        mass = rng.uniform(lower, upper, rebuild.per_type)
        sfh, av, metal = histories(mass, gt, age, model, rng)
        blocks.append({
            "sfh": sfh,
            "av": av,
            "metal": metal,
            "gt": np.full(len(mass), gt, dtype=int),
            "target_lgMs": mass,
        })
    return {key: np.concatenate([b[key] for b in blocks]) for key in blocks[0]}


def synthesize_bin(data, model, history, bands=None):
    """Inputs data, model, history from draw_bin, optional (g,r) Filter tuple bands; returns pool arrays and gr (mag) for red rows."""
    wave, age = grids(data)
    blocks = []
    for gt in (0, 1):
        mask = history["gt"] == gt
        block = spectra(data, wave, age, history["sfh"][mask], history["av"][mask], history["metal"][mask], model)
        block["gt"] = history["gt"][mask]
        blocks.append(block)
    pool = {key: np.concatenate([b[key] for b in blocks]) for key in blocks[0]}
    # Rank in SDSS g-r irrespective of the requested output filters.
    idx = np.flatnonzero(history["gt"] == 0)
    filters = bands if bands is not None else sdss("gr")
    mags = magnitudes(wave, pool["sed"], idx, None, filters, absolute=True)
    pool["gr"] = mags["g"] - mags["r"]
    return pool


def build_bin(data, model, index, rebuild):
    """Inputs data, model, index, rebuild; returns spectra pool with gr (mag) for red rows."""
    history = draw_bin(data, model, index, rebuild)
    return synthesize_bin(data, model, history)


@dataclass(frozen=True)
class Library:
    """Read physical-mass bins or regenerate them from SSPs with Rebuild."""
    data: Data
    rebuild: Rebuild = None

    def bin(self, model, index, cache=None):
        """Get one full-bin metadata table and a path or fresh spectra. Optional dict caches builds."""
        if self.rebuild is None:
            path = Path(self.data.pool) / f"bin_{index:03d}.h5"
            with h5py.File(path, "r") as f:
                check_bin(f, index)
                pool = {k: f[k][:] for k in ("lgMs", "sfr", "age_mw", "gt")}
                if not np.all(f["bin_idx"][:] == index):
                    raise ValueError("Archive bin index mismatch")
                if "gr" in f:
                    pool["gr"] = f["gr"][:]
                else:
                    if model.stellar != Stellar():
                        raise ValueError("Archived spectra require fiducial Stellar. Use Rebuild.")
                    pool["gr"] = (f["M_g"][:] - f["M_r"][:])[pool["gt"] == 0]
                pool["sed"] = path
            return pool
        key = (self, model.stellar, index)
        if cache is not None and key in cache:
            return cache[key]
        pool = build_bin(self.data, model, index, self.rebuild)
        if cache is not None:
            cache[key] = pool
        return pool


def selected_seds(source, picks):
    """Return selected spectra and their local row map without large HDF5 fancy indexing."""
    rows, mapping = np.unique(picks, return_inverse=True)
    if isinstance(source, Path):
        with h5py.File(source, "r") as f:
            ds = f["sed"]
            if len(rows) > len(ds)//2:
                return ds[:], picks
            values = np.empty((len(rows), ds.shape[1]), dtype=ds.dtype)
            # Read sparse selections in contiguous runs, in increasing order.
            breaks = np.r_[0, np.flatnonzero(np.diff(rows) != 1)+1, len(rows)]
            for a, b in zip(breaks, breaks[1:]):
                values[a:b] = ds[rows[a]:rows[b-1]+1]
            return values, mapping
    return source, picks


def assign(gal, rows, pool, model, rank_rng, blue_rng):
    """Assign one complete bin, returning galaxy and pool row indices in production order."""
    red = rows[gal["isred"][rows] == 1]
    blue = rows[gal["isred"][rows] == 0]
    candidates = np.flatnonzero(pool["gt"] == 0)
    ids, picks = [], []
    for name, rho in zip((b"c", b"s"), model.rank):
        idx = red[gal["name"][red] == name]
        rank = rank_indices(np.log10(gal["Mh_200m"][idx]), pool["gr"], rho, rank_rng)
        ids.append(idx)
        picks.append(candidates[rank])
    # Blue (unchanged, random).
    ids.append(blue)
    picks.append(blue_rng.choice(np.flatnonzero(pool["gt"] == 1), len(blue), replace=True))
    return np.concatenate(ids), np.concatenate(picks)
