"""Build a portable simple stellar population grid from high-resolution spectra."""
from itertools import chain
from pathlib import Path

import h5py
import numpy as np
from scipy.integrate import cumulative_trapezoid

from .stellar import META


def rebin(wave, spectra, edges):
    """Return mean L_lambda in vacuum Angstrom bins, integrating linear segments.

    wave and edges increase in Angstrom. The last axis of spectra is wavelength.
    """
    wave = np.asarray(wave, dtype=np.float64)
    spectra = np.asarray(spectra, dtype=np.float64)
    edges = np.asarray(edges, dtype=np.float64)
    if wave.ndim != 1 or edges.ndim != 1 or spectra.ndim not in (1, 2):
        raise ValueError("wave/edges must be 1D and spectra 1D or 2D")
    if wave.size < 2 or edges.size < 2 or spectra.shape[-1] != wave.size:
        raise ValueError("spectra wavelength axis must match wave and arrays need at least two samples")
    if np.any(np.diff(wave) <= 0) or np.any(np.diff(edges) <= 0):
        raise ValueError("wave and edges must be strictly increasing")
    if edges[0] < wave[0] or edges[-1] > wave[-1]:
        raise ValueError("edges must be fully covered by wave")

    cum = cumulative_trapezoid(spectra, wave, axis=-1, initial=0.0)
    idx = np.searchsorted(wave, edges, side="right") - 1
    # Use the last full segment so an exact upper endpoint interpolates at t=1.
    if edges[-1] == wave[-1]:
        idx[-1] = wave.size - 2

    dx = wave[idx + 1] - wave[idx]
    t = (edges - wave[idx]) / dx
    y0 = np.take(spectra, idx, axis=-1)
    y1 = np.take(spectra, idx + 1, axis=-1)
    partial = dx * (y0 * t + 0.5 * (y1 - y0) * t**2)
    cum_edges = np.take(cum, idx, axis=-1) + partial
    return (cum_edges[..., 1:] - cum_edges[..., :-1]) / np.diff(edges)


def write_ssp(output, age, records, edges=None, metadata=None) -> None:
    """Write a new SSP file from age [Gyr] and (logZ, wave, spectra) records.

    Spectra are age by wavelength in Lsun/Angstrom/initial Msun. Optional
    edges set rest-frame vacuum Angstrom bins. Metadata become attributes.
    """
    age = np.asarray(age, dtype=np.float64)
    if age.ndim != 1 or not np.all(np.diff(age) < 0):
        raise ValueError("age must be a decreasing vector")

    edges_arr = None if edges is None else np.asarray(edges, dtype=np.float64)
    if edges_arr is not None:
        if edges_arr.ndim != 1 or edges_arr.size < 2:
            raise ValueError("edges must be 1D with at least two values")
        if np.any(np.diff(edges_arr) <= 0):
            raise ValueError("edges must be strictly increasing")

    it = iter(records)
    try:
        first = next(it)
    except StopIteration:
        raise ValueError("records must not be empty")

    native_wave = np.asarray(first[1], dtype=np.float64)
    if native_wave.ndim != 1:
        raise ValueError("wave must be 1D")

    if edges_arr is None:
        wave_out = native_wave
    else:
        wave_out = 0.5 * (edges_arr[:-1] + edges_arr[1:])

    with h5py.File(output, "x") as f:
        f.create_dataset("wave", data=wave_out)
        f.create_dataset("age", data=age)
        if edges_arr is not None:
            f["edges"] = edges_arr
        spec_group = f.create_group("spec")
        if metadata is not None:
            for key, value in metadata.items():
                f.attrs[key] = value

        for key, wave, spectra in chain((first,), it):
            wave = np.asarray(wave, dtype=np.float64)
            spectra = np.asarray(spectra, dtype=np.float64)
            if wave.ndim != 1 or spectra.ndim != 2:
                raise ValueError("wave must be 1D and spectra 2D")
            if spectra.shape != (age.size, wave.size):
                raise ValueError("spectra shape must be (len(age), len(wave))")
            if not np.array_equal(wave, native_wave):
                raise ValueError("native wave must be the same for all records")

            if edges_arr is None:
                out = spectra
            else:
                out = rebin(wave, spectra, edges_arr)

            spec_group.create_dataset(
                f"{float(key):.2f}",
                data=out.astype(np.float32) if edges_arr is not None else out,
                compression="gzip",
                compression_opts=2,
                shuffle=True,
            )


def _iter_records(folder, age):
    """Yield (float key, wave [Angstrom], spec [Lsun/Angstrom/initial Msun]) from folder for age [Gyr]."""
    for key in META:
        path = Path(folder) / f"Spec_Z_{float(key):.2f}.h5"
        with h5py.File(path, "r") as h5:
            table_age = h5["age"][...]
            if not np.array_equal(table_age, age):
                raise ValueError(f"Age grid mismatch for Z={float(key):.2f}")
            wave = h5["wave"][...]
            spec = h5["spec"][...]
        yield float(key), wave, spec


def pack_tables(folder, output, *, python_fsps_version="0.4.3"):
    """Pack Paper I Spec_Z_*.h5 tables into a new 20 Å file. Return None.

    For other inputs, supply the python-fsps version used to generate them.
    Ages are in Gyr and spectra in Lsun/Angstrom/initial Msun.
    """
    first = Path(folder) / f"Spec_Z_{float(META[0]):.2f}.h5"
    with h5py.File(first, "r") as h5:
        age = h5["age"][...]
    edges = np.arange(2000.0, 11600.0 + 20.0, 20.0)
    metadata = {
        "provenance": "precomputed FSPS continuum tables",
        "python_fsps_version": python_fsps_version,
        "units": "Lsun/Angstrom/initial Msun",
    }
    write_ssp(output, age, _iter_records(folder, age), edges=edges, metadata=metadata)
