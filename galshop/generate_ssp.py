"""Generate SSP tables with FSPS from a YAML configuration."""

import argparse
from pathlib import Path

import h5py
import numpy as np
import yaml

from .ssp import write_ssp
from .stellar import META

_AGE_FILE = Path(__file__).parent / "assets" / "ssp20.h5"


def _edges(step):
    """Return vacuum-Angstrom edges 2000 to 11600 inclusive for step (Angstrom), or None for native."""
    if step is None:
        return None
    if step <= 0 or 9600 % step:
        raise ValueError("step_angstrom must be a positive exact divisor of 9600")
    return np.arange(2000, 11600 + step, step)


def _records(sp, age):
    """Yield (key, wave in Angstrom, spectra in FSPS per-AA flux units) over ages in Gyr."""
    for key in META:
        print(f"Generating log10(Z/Zsun) = {key:.2f}", flush=True)
        sp.params["logzsol"] = float(key)
        spectra = []
        for t in age:
            wave, spec = sp.get_spectrum(tage=float(t), peraa=True)
            spectra.append(spec)
        yield key, wave, np.array(spectra)


def generate(config_path):
    """Generate SSP output from YAML config_path with output relative to YAML; return None."""
    config_path = Path(config_path)
    with config_path.open() as f:
        cfg = yaml.safe_load(f)

    required = {
        "sfh": 0,
        "zcontinuous": 1,
        "vactoair_flag": False,
        "add_neb_emission": False,
        "add_neb_continuum": False,
    }
    for name, value in required.items():
        if cfg["fsps"].get(name) != value:
            raise ValueError(f"fsps.{name} must be {value!r}")

    output = config_path.parent / cfg["output"]
    if output.exists():
        raise FileExistsError(output)
    step = cfg["step_angstrom"]
    edges = _edges(step)

    with h5py.File(str(_AGE_FILE), "r") as h5:
        age = h5["age"][:]

    import fsps
    sp = fsps.StellarPopulation(**cfg["fsps"])
    metadata = {
        "fsps_parameters": str(cfg["fsps"]),
        "python_fsps_version": str(fsps.__version__),
        "units": "Lsun/Angstrom/initial Msun",
        "step_angstrom": str(step),
    }
    records = _records(sp, age)
    write_ssp(output, age, records, edges=edges, metadata=metadata)


def main(argv=None):
    """Parse argv and generate an SSP file from the given YAML config path; return None."""
    parser = argparse.ArgumentParser(description="Generate SSP tables with FSPS.")
    parser.add_argument("config", type=Path, help="YAML configuration path")
    args = parser.parse_args(argv)
    generate(args.config)


if __name__ == "__main__":
    main()
