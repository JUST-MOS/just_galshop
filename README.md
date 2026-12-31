# GalSHOP

**Gal**axy **S**ynthesis from **H**alo **O**ccupation and Stellar **P**opulations

GalSHOP connects the galaxy–halo relation to observable colours and luminosities. It populates dark matter halos with galaxies, assigns stellar populations at fixed stellar mass and integrates their spectra through your filters.

**Input** — A [halo catalogue](docs/halo_catalog.md) with **halo mass** $M_{200\mathrm{m}}$, **comoving NFW scale radius** $r_s$, **comoving positions**, **physical peculiar velocities** and **3D dark matter velocity dispersion** (`vrms`). Specify the observer position, cosmology and [filter responses](docs/filters.md). GalSHOP builds a galaxy spectral energy distribution (SED) library from bundled data by default. You can also [supply your own library](docs/ssp.md).

**Output** — **Multiband magnitudes**, including apparent magnitudes at the observed redshift and absolute magnitudes referenced to $z=0.1$, together with galaxy positions, velocities, redshifts, stellar masses, quenching states and template IDs.

**Cost benchmark** — Using a precomputed SED library, the production pipeline generated SDSS *ugriz* photometry for **173 million galaxies in 16.3 minutes** on one node with up to 30 logical CPUs. The mock spans $2.79\,(h^{-1}\,\mathrm{Gpc})^3$ and $8.5 \leq \log_{10}[M_\star/(h^{-2}M_\odot)] < 12.2$. The timing includes halo preparation, galaxy population and catalogue I/O.

## Quick start

From the repository root, install the package into an existing Python environment.

```bash
python -m pip install .
galshop auto examples/quickstart/config.yaml
```

With the dependencies already installed, the equivalent source command is `python -m galshop auto examples/quickstart/config.yaml`.

The [example](examples/quickstart/config.yaml) populates 345 Bolshoi halos and gives SDSS *ugriz* magnitudes for 691 galaxies with the supplied seeds. It builds a galaxy SED library from the bundled 20 Å simple stellar population (SSP) spectra and 11 empirical emission lines. No FSPS installation or data download is required.

Read the catalogue and print the first five $g-r$ colours.

```python
from galshop import Pipeline

with Pipeline("examples/quickstart/config.yaml") as survey:
    cat = survey.catalog()

colours = cat["m_g"] - cat["m_r"]
print(colours[:5])
```

## From halos to photometry

| Stage | Science | Product |
|---|---|---|
| `hod` | Populate halos with centrals and satellites using the iHOD model of [Zu & Mandelbaum (2015)](https://doi.org/10.1093/mnras/stv2062). Draw stellar masses and assign quenching states as a function of halo mass. | `galaxies.h5` |
| `random` | Sample a rectangle uniformly in solid angle by drawing RA and sin(Dec) uniformly. Resample observed galaxy redshifts with replacement. | `random.h5` |
| `sfh` | Draw star formation histories, dust attenuation and metallicity at fixed stellar mass for quiescent and star-forming galaxies. | `sfh-lib/` |
| `sed` | Combine SSP spectra with each history, attenuate the continuum and store emission line luminosities separately. | `sed-lib/` |
| `assign` | Match galaxies to templates by stellar mass and type. Correlate quiescent $g-r$ with halo mass separately for centrals and satellites. | `assignment.h5` |
| `photometry` | Integrate the continuum and Gaussian emission lines through each filter at the reference and observed redshifts. | `photometry.h5` |
| `observe` | Optionally apply evolution corrections and photometric noise. | `mock.h5` (extra columns and IDs) |

Join the galaxy tables by `gala_id`. Spectra stay in the library. [Retrieve a spectrum](docs/outputs.md) by its mass bin and template row.

You can use the catalogue to measure the projected two-point correlation function $w_p(r_p)$ in colour or luminosity bins, or to run a photometric cluster finder.

Apply your own survey footprint. The optional [random catalogue](docs/outputs.md#optional-randoms) uses a rectangular window that only affects the random points.

## Run your own catalogue

```bash
galshop init --full config.yaml
# Set your inputs, model and workdir in config.yaml.
galshop status config.yaml
galshop auto config.yaml
```

Use `galshop init config.yaml` for a short template. The [full defaults](galshop/default.yaml) separate file paths and sampling controls under `settings` from physical parameters under `model`. Relative paths start at the YAML file's directory.

- **Resume** with `auto`. It saves the initial resolved configuration in `workdir/config.full.yaml` and a detailed log per invocation in `workdir/logs/`. It reuses existing products without comparing settings. Choose a new work directory after changing parameters.
  If a write was interrupted, move the incomplete file aside before resuming.
- **Share a library** by setting `assign.settings.sed_library` to its directory. The [library bins](docs/parameters.md) use physical stellar masses and must cover the full galaxy sample. Rebuild older libraries in a fresh work directory. Without this setting, `auto` builds missing local bins under `workdir/sed-lib/`. The [shared-library example](examples/mock.yaml) uses the quick start results.
- **Preview** with `galshop auto config.yaml --dry-run`. Individual commands create new files and do not overwrite existing catalogues.

### Run stages individually

For a fresh run, the commands below reproduce the stages of `auto`. Skip `sfh` and `sed` when using a shared library.

```bash
galshop hod config.yaml
# galshop random config.yaml    # optional, with angular limits
galshop sfh config.yaml
galshop sed config.yaml
galshop assign config.yaml
galshop photometry config.yaml
# galshop observe config.yaml   # optional, with evolution corrections or noise
```

Each stage also has a Python method, such as `survey.hod()`. See [independent library construction](examples/rebuild.py) and [changing filters at fixed assignment](examples/reobserve.py).

## Requirements and layout

Python 3.7–3.12 with NumPy 1.x, SciPy, h5py, Colossus, Numba and PyYAML. See [pyproject.toml](pyproject.toml) for version constraints.

Paper I used the original 5,994-point spectra. With the bundled 20 Å grid, the median absolute difference in adjacent SDSS colours was **0.075 mmag** at fixed template, with a 95th percentile of **0.311 mmag** over $0.005 \le z \le 0.45$. Nearly equal $g-r$ colours can swap ranks and change the template assigned to an individual galaxy. See [accuracy checks](docs/tests.md), [SSP and library options](docs/ssp.md) and [custom filters](docs/filters.md).

| Directory | Contents |
|---|---|
| `galshop/` | Configuration, geometry, HOD, stellar populations, template assignment, photometry and pipeline stages |
| `examples/` | Quick start inputs, shared library, modified dust law and custom filter |
| `docs/` | [Halo input](docs/halo_catalog.md) · [Filters](docs/filters.md) · [Model and libraries](docs/parameters.md) · [Output columns](docs/outputs.md) |
| `tests/` | Portable tests and an independent [quick start check](docs/tests.md) |

## Tests

```bash
python -m unittest discover -s tests -v
```

## Citation and license

See [citation information](CITATION.md). The MIT license covers the software. Simulation data, spectra and filter curves have separate terms. Confirm redistribution rights before sharing example data.
