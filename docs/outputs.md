# Read the catalogue

Each HDF5 dataset at the file root holds one column. Join the galaxy tables by `gala_id`. Assignment changes the row order. `Pipeline.catalog()` returns the joined columns in photometry order without writing a second catalogue.

| Product | Columns | Meaning |
|---|---|---|
| `galaxies.h5` | `gala_id`, `source_row`, `halo_id` | Galaxy ID in this realization, original halo row, persistent halo ID or row number |
| | `name`, `isred` | Byte string c or s for central or satellite. 1 in isred means quiescent. |
| | `Mh_200m`, `Ms` | Linear halo mass [Msun/h] and HOD stellar mass [Msun/h²] |
| | `x, y, z_pos`, `vx, vy, vz` | Comoving coordinates [Mpc/h] and physical peculiar velocities [km/s] |
| | `ra, dec`, `z_cos, z_obs` | Angles [deg], cosmological and observed redshifts |
| `assignment.h5` | `bin_index`, `pool_index` | Relative mass bin and zero-based template row |
| | `gt`, `lgMs`, `sfr`, `age_mw` | Template type (0 quiescent, 1 star-forming), physical log10 mass [Msun], log10 specific SFR [yr⁻¹], mass-weighted age [Gyr] |
| `photometry.h5` | `M_b`, `m_b` | Reference and apparent AB magnitude in each band b |
| `mock.h5` | `M_b_ec`, `m_b_ec`, `m_b_obs`, `sigma_b` | Optional corrected magnitudes, noisy apparent magnitude and estimated uncertainty [mag] |
| `random.h5` | `ra, dec, z_obs` | Independent angular samples and resampled galaxy redshifts, with no galaxy join key |

The historical `sfr` column stores **log specific SFR**. The assigned template and the HOD galaxy share a 0.1 dex bin in physical stellar mass. Compare template `lgMs` with `log10(Ms / h**2)` for the galaxy. Their individual masses may differ.

## Retrieve one spectrum

The same template may serve several galaxies. Use the relative bin and row IDs to read a rest-frame spectrum in Lsun/Å.

```python
from galshop import Pipeline, read_spectrum

with Pipeline('examples/quickstart/config.yaml') as p:
    cat = p.catalog()
    b = p.model.first_bin + int(cat['bin_index'][0])
    row = int(cat['pool_index'][0])
    wave, sed = read_spectrum(p.sed_dir, b, row)
```

New bins store `continuum` (Lsun/Å) and, when enabled, `line_luminosity` (Lsun), `line_wavelength` and `line_fwhm` (rest Å). For spectra with separate lines, `read_spectrum` samples the continuum and Gaussian profiles at 1 Å intervals by default. You can pass your own vacuum wavelength vector as `wave`. Interpolation preserves the resolution limit of the input continuum.

The same row in `sfh-lib/bin_NNN.h5` gives the corresponding history in Msun/yr. A shared SED library can be used without the original SFH files.

## Optional randoms

Set `random.enabled` to `true` and give `random.ra` and `random.dec` as pairs of limits in degrees. `auto` runs this step immediately after `hod`. The limits apply only to the random points.

Each point gets the observed redshift of a galaxy drawn at random from `galaxies.h5`. A galaxy can be drawn more than once. The resulting redshift distribution follows the catalogue in expectation, including fluctuations from large-scale structure.

The sampler draws RA and sin(Dec) independently and uniformly, giving constant density per unit solid angle inside the rectangle. It returns both coordinates in degrees. For clustering measurements, adapt the randoms to your survey mask and radial selection function.
