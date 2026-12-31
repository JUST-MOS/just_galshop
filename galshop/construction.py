from pathlib import Path
import numpy as np
from . import log as log_module, pool, products, stellar


def indices(model):
    """Return the absolute template bin indices for the configured mass range."""
    return range(model.first_bin, model.first_bin + model.n_bins)


def path_for(folder, index):
    """Return the HDF5 path for one absolute bin index."""
    return Path(folder) / f"bin_{index:03d}.h5"


def ensure_library(folder, model):
    """Raise if the supplied library does not cover every configured mass bin."""
    missing = [
        index for index in indices(model)
        if not products.available(path_for(folder, index), bin_index=index)
    ]
    if missing:
        bins = ", ".join(str(index) for index in missing)
        raise ValueError(
            f"Missing library bins: {bins}. Run `galshop sfh` then `galshop sed`, "
            "or correct `assign.settings.sed_library`."
        )


def build_histories(folder, model, data, rebuild, log):
    """Save independent SFH bins [Msun/yr] using Rebuild parameters. Return the folder."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    for index in indices(model):
        path = path_for(folder, index)
        if products.available(path, bin_index=index):
            continue
        log.info(f"History bin {index}")
        columns = pool.draw_bin(data, model, index, rebuild)
        products.write_table(path, columns, bin_index=index)
    return folder


def build_spectra(folder, hist_folder, model, data, bands, log):
    """Save rest SEDs [Lsun/Å] per history bin, plus the grid. Return the folder."""
    folder = Path(folder)
    hist_folder = Path(hist_folder)
    folder.mkdir(parents=True, exist_ok=True)

    model_indices = indices(model)
    first_history = products.read_table(path_for(hist_folder, model_indices[0]), bin_index=model_indices[0])
    per_type = len(first_history["gt"]) // 2
    wave, age = stellar.grids(data)
    log_module.log_library(log, len(model_indices), per_type, len(wave))

    if not products.available(folder / "grid.h5"):
        products.write_table(folder / "grid.h5", {"wave": wave, "age": age})

    for index in model_indices:
        path = path_for(folder, index)
        if products.available(path, bin_index=index):
            continue
        log.info(f"Spectrum bin {index}")
        history = products.read_table(path_for(hist_folder, index), bin_index=index)
        result = pool.synthesize_bin(data, model, history, bands)
        result["continuum"] = result.pop("sed")
        if "line_luminosity" in result:
            result["line_fwhm"] = model.stellar.line_fwhm
            result["line_wavelength"] = np.array(list(stellar.LINES.values()), dtype=float)
        result["bin_idx"] = np.full(len(result["gt"]), index, dtype=int)
        products.write_table(path, result, bin_index=index)
    return folder
