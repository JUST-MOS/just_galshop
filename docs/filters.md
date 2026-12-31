# Supply a filter response

Use two whitespace-separated columns. The first is strictly increasing vacuum wavelength in Å. The second is dimensionless photon response. Here is [a simple example](../examples/demo.dat).

```text
4800 0
5000 1
5600 1
5800 0
```

```yaml
photometry:
  settings:
    filters: [g, {demo: demo.dat}]
```

A bare SDSS name (`u g r i z`) loads a bundled SDSS response. A mapping reads a text file relative to the YAML file. Each band needs a unique name. Template ranking always uses SDSS g and r. You can override those two curves with `sed.settings.rank_filters`.

The AB flux density is ∫R fν d ln λ / ∫R d ln λ with a zero point of 3631 Jy. The redshifted spectrum must cover both endpoints of every response, including zero-response knots. Check coverage at each observed redshift and at z = 0.1. The packaged continuum covers 2010–11590 Å at the bin centres. Narrow filters may require higher resolution even when the wavelength range is sufficient.

- `M_demo` uses the spectrum shifted to z = 0.1 and placed at 10 pc.
- `m_demo` uses the observed redshift and luminosity distance.

The default calibration adds `a + b (lgMs − 10.4) − 2.5 log10(1.1)` once to both magnitudes. Custom bands inherit this common offset. They have no independent survey calibration.

Set `photometry.model.calibration` to `false` to skip the full offset for all bands. This leaves the integrated AB magnitudes unchanged before optional evolution and noise. To tune the coefficients and offsets, see the [parameter table](../galshop/default.yaml).

## Evolution and noise

Both effects default to off. The value `true` uses SDSS presets and requires built-in SDSS responses. For custom bands use explicit parameters. These numbers illustrate the format only.

```yaml
observe:
  model:
    ec: {demo: [1.0, 0.5]}
    noise: {demo: [22.0, 0.02, 0.3]}
```

EC subtracts Q × (z_obs − z0) from both magnitudes. The pair gives Q for quiescent and star-forming galaxies, respectively. Noise uses [5σ depth, error floor, slope] on the corrected apparent magnitude. Bands omitted from either mapping skip that effect. The [parameter table](../galshop/default.yaml) gives the formula and injection limit.
