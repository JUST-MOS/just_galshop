# Scientific parameters

[default.yaml](../galshop/default.yaml) lists the equations, parameter values and units. Supply only the keys you want to change. The default HOD follows the iHOD prescription of Zu & Mandelbaum (2015) with the adopted model calibration.

## Simulation cosmology and mass units

Set `cosmology` to the parent simulation. GalSHOP uses it for the distance–redshift relation, the mean density in $R_{200\mathrm{m}}$, and the luminosity distance at the observed redshift.

The halo catalogue and HOD thresholds use $h^{-1}M_\odot$ for halos and $h^{-2}M_\odot$ for stars. For simulation $h=H_0/100$, a galaxy with catalogue mass `Ms` has physical mass `Ms / h**2` in solar masses.

The HOD parameters `mh1`, `ms0`, `satellite_pivot` and the masses in `q_c` and `q_s` are log10 **physical** solar masses. The defaults convert the [iHOD](https://arxiv.org/abs/1505.02781) and [halo quenching](https://arxiv.org/abs/1509.06758) fits once using their reference $h=0.72$. The SHMR and its scatter share the same halo mass scale. The satellite pivot in equations 23–24 of the iHOD paper is $10^{12}/0.72^2$ solar masses. `B_sat` and `B_cut` are dimensionless factors. The central scatter is specified in natural log units and converted to dex.

## Build a library

1. `galshop sfh config.yaml` draws mass-dependent histories for both types. Quiescent galaxies scatter in log onset lookback time, star-forming galaxies in log specific SFR. A damped random walk adds variability. The model draws dust attenuation and metallicity jointly.
2. `galshop sed config.yaml` integrates each history against SSP spectra, attenuates the stellar continuum and stores empirical line luminosities separately. The photometry stage integrates both components through each band.

Each template bin spans 0.1 dex in **physical** stellar mass. The lower edge is `8 + first_bin / 10` (inclusive) and the upper edge is `8 + (first_bin + n_bins) / 10` (exclusive). Bin IDs run from 0 to 47. The default range is [8.8, 12.5). The satellite threshold does not limit central masses. Cover the full range of galaxy masses at assignment.

The sampled quiescent onset lookback time `t0` in Gyr is a fitted parameter of the star formation history shape and may exceed the age of the Universe. Synthesis uses only the supplied simple stellar population ages, and `t0` should not be interpreted as a physical formation redshift.

## Optional data overrides

The [bundled data](ssp.md) cover the default settings. To replace them, supply matching grids.

- Set `sed.settings.ssp` to a directory of `Spec_Z_{metal:.2f}.h5` tables. The zero-metallicity-offset file contains `wave` in vacuum Å and descending lookback `age` in Gyr. Each file provides `spec[age, wavelength]` in Lsun/Å per initial solar mass. The interpolation grid uses log10(Z/Zsun) from −1.20 to 0.79 in 0.01 dex steps, selecting the nearest table.
- A single HDF5 file with `wave`, `age` and `spec/{metal:.2f}` also works. The default uses the single-file format. Use a fresh work directory after changing input spectra.
- To replace the bundled line tables, supply a directory of `*_corrected_flux_grid.csv` tables in `sed.settings.lines`. Each line uses a grid of luminosities in 10⁴² erg/s over physical log stellar mass and log specific SFR. See [stellar.py](../galshop/stellar.py) for the line list and exact grid. Set `line_scale: 0.0` to omit the lines.
- `line_fwhm` is the rest-frame Gaussian width at half maximum in Å. The default is 10 Å. Use a response grid fine enough to resolve narrower lines.

## Reuse

`assign.model.rank` sets the target Spearman correlations between halo mass and rest-frame SDSS g−r for quiescent centrals and satellites. Star-forming galaxies sample templates with replacement. Changing the output filters can reuse the assignment. Changes to the stellar model can change g−r and require a fresh library and assignment.

A GalSHOP library includes `grid.h5` and one file per mass bin. Point `assign.settings.sed_library` at this directory. Explicit library paths are read-only. The same library can serve simulations with different cosmologies. SFH and SED construction use the supplied SSP age grid and require no cosmology.

When migrating from the previous mass convention, start in a fresh `workdir` and rebuild both libraries. Each new bin file carries a `physical_mass_bin` attribute. Old bin IDs cannot be reused to assign spectra. Remove `physics` and `sfh.model.z_fit` from old YAML files and use the physical HOD pivots in the current defaults.
