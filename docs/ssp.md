# Choose a stellar population library

## Use the bundled spectra

The default run needs no FSPS installation. GalSHOP uses 260 ages and 200 metallicities. It integrates the piecewise-linear native SSP spectrum in 20 Å rest-frame bins from 2,000 to 11,600 Å and stores the mean luminosity density at each bin centre.

GalSHOP stores 11 empirical emission line luminosities separately. It evaluates their Gaussian profiles on the filter integration grid, so the 20 Å continuum spacing does not set the line width. The default rest-frame FWHM is 10 Å. Set `sed.model.line_scale` to `0` before building the library to omit emission lines. See [broadband accuracy](tests.md#broadband-accuracy) before using narrow filters.

The pipeline handles line integration automatically. If you call `galshop.spectra` directly with the 20 Å grid, pass `separate_lines=True`. Give `galshop.magnitudes` the returned continuum (`sed`), the integrated `line_luminosity` array and the model's `line_fwhm`. The older combined-spectrum mode requires a wavelength grid that resolves each line.

## Generate a new SSP grid

Set up FSPS data using the [python-fsps installation guide](https://python-fsps.readthedocs.io/en/latest/installation/) and edit [examples/ssp.yaml](../examples/ssp.yaml). Install the optional extra and run the generator from the repository root.

```shell
python -m pip install '.[fsps]'
python -m galshop.generate_ssp examples/ssp.yaml
```

The output defaults to `examples/custom_ssp.h5`. The generator calls FSPS for 52,000 age and metallicity pairs, so allow time for this step. Set `step_angstrom` to `null` for native resolution. Use a new output path for each run. Check the IMF, dust settings and mass calibration before replacing the defaults.

## Supply your own SSP grid

To use your generated grid or another compatible file, override `sed.settings.ssp` in the pipeline YAML. Paths are relative to the config file. See the [parameter guide](parameters.md) for format.

```yaml
sed:
  settings:
    ssp: path/to/external_ssp.h5
```

## Reuse a galaxy SED library

Set `assign.settings.sed_library` for a shared galaxy SED library built by `galshop sed`. This library must be a directory containing `grid.h5` and per-bin files. Match the physical mass bins in your configuration to the library. `auto` skips the SFH and SED stages.

```yaml
assign:
  settings:
    sed_library: path/to/sed_library
```
