import sys
from pathlib import Path


import h5py
import numpy as np
import yaml


def check(config_path):
    """Validate galshop auto quickstart from config_path; returns None on success."""
    config_path = Path(config_path).resolve()
    with open(config_path) as f:
        cfg = yaml.safe_load(f)
    workdir = (config_path.parent / cfg["workdir"]).resolve()
    assert not workdir.exists(), f"workdir already exists: {workdir}"

    blocked = {"fsps", "model"}
    for name in blocked:
        sys.modules[name] = None
    from galshop.__main__ import main
    main(["auto", str(config_path)])

    h5_files = sorted(workdir.rglob("*.h5"))
    assert h5_files, "no HDF5 files produced"
    mtimes_before = {p: p.stat().st_mtime_ns for p in h5_files}

    galaxies_h5 = workdir / "galaxies.h5"
    assert galaxies_h5.is_file(), f"missing {galaxies_h5}"
    with h5py.File(galaxies_h5, "r") as f:
        for ds in ("gala_id", "Ms", "source_row"):
            assert ds in f, f"galaxies.h5 missing {ds}"
        assert "sed" not in f
        gala_ids = f["gala_id"][:]
        assert len(gala_ids) == 691, "unexpected Quick start galaxy count"
        masses = f["Ms"][:]

    sfh_glob = list((workdir / "sfh-lib").glob("bin_*.h5"))
    sed_glob = list((workdir / "sed-lib").glob("bin_*.h5"))
    assert len(sfh_glob) == len(sed_glob) == cfg["sfh"]["settings"]["n_bins"]
    assert sfh_glob, "no sfh-lib/bin_*.h5"
    assert sed_glob, "no sed-lib/bin_*.h5"
    for p in sfh_glob:
        with h5py.File(p, "r") as f:
            assert "sfh" in f, f"{p} missing sfh"
    for p in sed_glob:
        with h5py.File(p, "r") as f:
            assert f['continuum'].shape == (200, 480)
            assert np.isfinite(f['continuum'][()]).all()
            assert f['line_luminosity'].shape == (200, 11)
            assert np.isfinite(f['line_luminosity'][()]).all()  # solar luminosities
            assert np.isscalar(f['line_fwhm'][()]) and f['line_fwhm'][()] == 10.
            assert f['gr'].shape == (100,)
            assert np.isfinite(f['gr'][()]).all()
            assert "gt" in f, f"{p} missing gt"

    assign_h5 = workdir / "assignment.h5"
    assert assign_h5.is_file(), f"missing {assign_h5}"
    with h5py.File(assign_h5, "r") as f:
        for ds in ("gala_id", "bin_index", "pool_index", "gt"):
            assert ds in f, f"assignment.h5 missing {ds}"
        assert "sed" not in f
        a_ids = f["gala_id"][:]
        bin_index = f["bin_index"][:]
        pool_index = f["pool_index"][:]
        gt = f["gt"][:]

    phot_h5 = workdir / "photometry.h5"
    assert phot_h5.is_file(), f"missing {phot_h5}"
    with h5py.File(phot_h5, "r") as f:
        for ds in ("gala_id", "M_g", "m_g", "M_r", "m_r"):
            assert ds in f, f"photometry.h5 missing {ds}"
        assert "sed" not in f
        p_ids = f["gala_id"][:]
        for band in (prefix + b for prefix in ("M_", "m_") for b in "ugriz"):
            arr = f[band][:]
            assert np.all(np.isfinite(arr)), f"non-finite {band}"

    assert len(set(gala_ids.tolist())) == len(gala_ids), "duplicate galaxy gala_id"
    assert sorted(gala_ids.tolist()) == sorted(p_ids.tolist()), "photo/gal id mismatch"
    assert sorted(gala_ids.tolist()) == sorted(a_ids.tolist()), "assign/gal id mismatch"
    assert len(p_ids) == len(gala_ids) == len(a_ids), "id length mismatch"

    order = np.argsort(gala_ids)
    galaxy_mass = masses[order[np.searchsorted(gala_ids[order], a_ids)]]
    first_bin = cfg["sfh"]["settings"]["first_bin"]
    for b in np.unique(bin_index):
        tpl = workdir / "sed-lib" / f"bin_{int(first_bin) + int(b):03d}.h5"
        assert tpl.is_file(), f"missing template {tpl}"
        with h5py.File(tpl, "r") as tf:
            assert tf.attrs["physical_mass_bin"] == first_bin + b
            tpl_gt = tf["gt"][:]
        mask = bin_index == b
        pools = pool_index[mask]
        assigned_gt = gt[mask]
        lg_mass = np.log10(galaxy_mass[mask] / (cfg["cosmology"]["H0"] / 100.)**2)
        lower = (80 + first_bin + int(b)) / 10.
        assert np.all((lg_mass >= lower) & (lg_mass < lower + .1))
        assert np.array_equal(assigned_gt, tpl_gt[pools]), (
            f"gt mismatch for bin {b}"
        )

    main(["auto", str(config_path)])
    for p, mt in mtimes_before.items():
        assert p.is_file(), f"missing after rerun: {p}"
        assert p.stat().st_mtime_ns == mt, f"mtime changed on rerun: {p}"


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    check(sys.argv[1])
