#!/usr/bin/env python3
import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import galshop as api
from galshop.pool import draw_bin

BANDS = tuple("ugriz")
COLOURS = ("u-g", "g-r", "r-i", "i-z")
PERCENTILES = (50, 95, 99, 100)


def colour_diffs(d):
    """Return colour differences [bin,template,z,4] in mag from band differences d [bin,template,z,5] in mag."""
    return d[..., :-1] - d[..., 1:]


def report_group(label, d, z_grid, first_bin, template_start):
    """Print abs-error percentiles and signed medians in mmag for d [bin,template,z,band] in mag; z_grid is dimensionless; returns None."""
    band_abs = np.abs(d) * 1.0e3
    colours = colour_diffs(d)
    colour_abs = np.abs(colours) * 1.0e3

    band_pct = np.percentile(
        band_abs.reshape(-1, len(BANDS)), PERCENTILES, axis=0
    )
    colour_pct = np.percentile(
        colour_abs.reshape(-1, len(COLOURS)), PERCENTILES, axis=0
    )
    bias = np.median(d.reshape(-1, len(BANDS)), axis=0) * 1.0e3

    print("\n[" + label + "]")
    print("abs err percentiles mmag: 50 95 99 100")
    for j, band in enumerate(BANDS):
        print("band {:s}: {}".format(
            band, " ".join("{:.6g}".format(v) for v in band_pct[:, j])
        ))
    for j, colour in enumerate(COLOURS):
        print("colour {:s}: {}".format(
            colour, " ".join("{:.6g}".format(v) for v in colour_pct[:, j])
        ))
    print("median signed bias mmag: " + " ".join(
        "{}={:+.6g}".format(band, bias[j]) for j, band in enumerate(BANDS)
    ))

    idx = np.unravel_index(np.argmax(colour_abs), colour_abs.shape)
    ib, it, iz, ic = idx
    print(
        "worst colour location: absolute bin={} template={} z={:.3f} color={} err={:.6g} mmag".format(
            first_bin + ib,
            template_start + it,
            z_grid[iz],
            COLOURS[ic],
            colour_abs[idx],
        )
    )


def compare_assignments(config_path, native_path):
    """Print rank changes and photometry residuals for a completed quick start and native SSP path."""
    from galshop.pipeline import iter_assignment
    from galshop.photometry import calibration

    p = api.Pipeline(config_path)
    m = p.model
    cat = p.catalog()
    gal = api.read_table(p.workdir / 'galaxies.h5')
    lib = p._library()
    native = api.Data(Path(native_path), Path(p.cfg['data']['lines']))
    w, a = api.grids(native)

    class _BinHelper:
        """Template-pool helper for iter_assignment."""
        def bin(self, model, i, cache=None):
            """Return template pool for bin i; model and cache are inputs, output gr is in mag."""
            hist = api.read_table(p.sfh_dir / f'bin_{i:03d}.h5')
            pool = api.spectra(native, w, a, hist['sfh'], hist['av'],
                               hist['metal'], model, separate_lines=False)
            pool['gt'] = hist['gt']
            red = np.flatnonzero(pool['gt'] == 0)
            amag = api.magnitudes(w, pool['sed'], red, None,
                                  api.sdss('gr'), absolute=True)
            pool['gr'] = amag['g'] - amag['r']
            return pool

    helper = _BinHelper()
    filters = api.sdss()
    order = np.argsort(cat['gala_id'])
    cat_ids = cat['gala_id'][order]

    changed_assignments = 0
    changed_argsort_positions = 0
    ranks = 0
    seen = 0
    band_diffs = {'fixed': [], 'reassigned': []}

    for b, ids, picks, pool in iter_assignment(gal, m, helper):
        old_order = np.argsort(lib.bin(m, m.first_bin + b)['gr'])
        ranks += len(old_order)
        new_order = np.argsort(pool['gr'])
        changed_argsort_positions += int(
            np.count_nonzero(old_order != new_order)
        )

        gids = gal['gala_id'][ids]
        pos = np.searchsorted(cat_ids, gids)
        assert np.array_equal(cat_ids[pos], gids)
        aligned = order[pos]
        assert np.all(cat['bin_index'][aligned] == b)

        fixed = cat['pool_index'][aligned]
        changed_assignments += int(np.count_nonzero(fixed != picks))
        seen += len(ids)

        z = cat['z_obs'][aligned]
        for label, ps in (('fixed', fixed), ('reassigned', picks)):
            mags = api.magnitudes(w, pool['sed'], ps, z, filters, m.geometry)
            corr = calibration(m, pool['gt'][ps], pool['lgMs'][ps]) + m.apparent_delta
            band_diffs[label].append(np.column_stack([
                mags[k] + corr - cat['m_' + k][aligned] for k in BANDS
            ]))

    assert seen == len(cat['gala_id']) == np.count_nonzero(gal['isin'])
    print(f"Changed ranks in occupied bins: {changed_argsort_positions}/{ranks}")
    print(f"Changed templates: {changed_assignments}/{seen}")
    for label, residuals in band_diffs.items():
        d = np.concatenate(residuals)
        assert d.shape == (seen, len(BANDS)) and np.isfinite(d).all()
        print(f"{label} |residual| in mmag (P50, P95, P99, max)")
        print("magnitudes", np.percentile(np.abs(d) * 1000, PERCENTILES))
        print("colours", np.percentile(np.abs(colour_diffs(d)) * 1000, PERCENTILES))
    p.close()


def main():
    """Run CLI validation from command-line inputs and report to stdout; return differences [bin,template,z,band] in mag."""
    parser = argparse.ArgumentParser(
        description="Compare compact and native SSP photometry."
    )
    parser.add_argument(
        "native", type=Path, help="high-resolution SSP HDF5 file or directory"
    )
    parser.add_argument("--first-bin", type=int, default=8)
    parser.add_argument("--count", type=int, default=37)
    parser.add_argument("--per-type", type=int, default=16)
    parser.add_argument("--save", type=Path, default=None)
    parser.add_argument("--quickstart", type=Path,
                        help="compare assignments in a completed quick start instead of running the grid")
    args = parser.parse_args()
    if args.quickstart:
        return compare_assignments(args.quickstart, args.native)

    pipeline = api.Pipeline({})
    model = pipeline.model

    lines = Path(pipeline.cfg["data"]["lines"])
    data = api.Data(
        ssp=Path(pipeline.cfg["data"]["ssp"]),
        lines=lines,
    )
    native_data = api.Data(ssp=args.native, lines=lines)

    wave, age = api.grids(data)
    native_wave, native_age = api.grids(native_data)
    assert np.array_equal(age, native_age)

    z_grid = np.arange(1, 91, dtype=np.float64) * 0.005
    z01_index = 19  # z = 0.1
    assert np.isclose(z_grid[z01_index], 0.1, rtol=0.0, atol=1.0e-15)

    n_template = 2 * args.per_type
    picks = np.repeat(np.arange(n_template), z_grid.size)
    z_picks = np.tile(z_grid, n_template)

    diffs = np.empty(
        (args.count, n_template, z_grid.size, len(BANDS)),
        dtype=np.float64,
    )
    filters = api.sdss()
    cosmo = api.LCDM()

    for ib, index in enumerate(
        range(args.first_bin, args.first_bin + args.count)
    ):
        hist = draw_bin(
            data, model, index, api.Rebuild(args.per_type, 7)
        )

        compact = api.spectra(
            data,
            wave,
            age,
            hist["sfh"],
            hist["av"],
            hist["metal"],
            model,
            separate_lines=True,
        )
        reference = api.spectra(
            native_data,
            native_wave,
            native_age,
            hist["sfh"],
            hist["av"],
            hist["metal"],
            model,
            separate_lines=False,
        )

        mag_compact = api.magnitudes(
            wave,
            compact["sed"],
            picks,
            z_picks,
            filters,
            cosmo,
            line_luminosity=compact["line_luminosity"],
        )
        mag_reference = api.magnitudes(
            native_wave,
            reference["sed"],
            picks,
            z_picks,
            filters,
            cosmo,
            line_luminosity=None,
        )

        d = np.stack(
            [mag_compact[b] - mag_reference[b] for b in BANDS], axis=-1
        ).reshape(n_template, z_grid.size, len(BANDS))
        assert np.isfinite(d).all()
        diffs[ib] = d

        unique_picks = np.arange(n_template)
        abs_compact = api.magnitudes(
            wave,
            compact["sed"],
            unique_picks,
            None,
            filters,
            cosmo,
            line_luminosity=compact["line_luminosity"],
            absolute=True,
        )
        abs_reference = api.magnitudes(
            native_wave,
            reference["sed"],
            unique_picks,
            None,
            filters,
            cosmo,
            line_luminosity=None,
            absolute=True,
        )
        abs_diff = np.stack(
            [abs_compact[b] - abs_reference[b] for b in BANDS], axis=-1
        ).reshape(n_template, len(BANDS))
        assert np.isfinite(abs_diff).all()
        np.testing.assert_allclose(
            abs_diff,
            d[:, z01_index, :],
            rtol=0.0,
            atol=1.0e-10,
        )

    assert np.isfinite(diffs).all()

    half = diffs.shape[1] // 2
    report_group(
        "quiescent", diffs[:, :half], z_grid, args.first_bin, 0
    )
    report_group(
        "star-forming", diffs[:, half:], z_grid, args.first_bin, half
    )
    report_group(
        "all pooled", diffs, z_grid, args.first_bin, 0
    )

    print("Pooled |residual| in mmag (P50, P95, P99, max)")
    print("magnitudes", np.percentile(np.abs(diffs) * 1000, PERCENTILES))
    print("colours", np.percentile(np.abs(colour_diffs(diffs)) * 1000, PERCENTILES))
    if args.save is not None:
        with open(args.save, "xb") as handle:
            np.save(handle, diffs)

    return diffs


if __name__ == "__main__":
    main()
