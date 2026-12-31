# End-user tests

The `tests/` directory holds portable synthetic tests that need no external data. Run them with the following command.

```
python -m unittest discover -s tests -v
```

These tests are separate from the real quickstart example. To exercise the product write path, run the following once on a fresh source checkout, where the target workdir does not yet exist.

```
python -B -I tests/check_quickstart.py examples/quickstart/config.yaml
```

This runs the auto mode twice and checks IDs, finite AB magnitudes, and HDF5 timestamps. Optional FSPS and project-specific imports are blocked. Use a new work directory to repeat the check.

## Broadband accuracy

Paper I used spectra sampled at 5,994 wavelengths. We compared the bundled 20 Å SSPs and separate line integrals against the original spectra with the same 11 lines sampled on the native grid. The test holds the SFH, metallicity and dust fixed for each template. It compares noiseless AB magnitudes before template ranking or assignment. A change in colour rank can change the template assigned to an individual galaxy.

We sampled 16 quiescent and 16 star-forming templates in each of 37 stellar mass bins spanning $8.8 \le \log_{10}(M_\star/M_\odot) < 12.5$. Each template was evaluated at 90 redshifts from 0.005 to 0.450 in steps of 0.005. The table gives absolute differences in **mmag** for this evenly sampled grid. It does not weight galaxies by their abundance.

| SDSS colour | Median | 95th percentile | 99th percentile | Maximum |
|---|---:|---:|---:|---:|
| u−g | 0.098 | 0.522 | 1.261 | 2.266 |
| g−r | 0.095 | 0.291 | 0.429 | 0.751 |
| r−i | 0.068 | 0.246 | 0.355 | 0.634 |
| i−z | 0.046 | 0.228 | 0.334 | 0.458 |

The largest colour difference occurred in a quiescent template at $z=0.35$. At $z\leq 0.30$ all four colour differences stayed below 0.79 mmag in this sample. These results apply to SDSS broadband photometry. Check narrow bands and absorption features separately with spectra of sufficient resolution.

To repeat the comparison, provide the native SSP grid with matching ages, metallicities and model settings.

```bash
python -B tests/compare_photometry.py /path/to/native_ssp
```

## Template assignment

After running the quick start, use the same SFHs and galaxy catalogue to repeat the comparison with and without reranking. This check reads the saved products and requires the native SSPs.

```bash
python -B tests/compare_photometry.py /path/to/native_ssp --quickstart examples/quickstart/config.yaml
```

With template IDs held fixed, the largest differences were 0.156 mmag in apparent magnitude and 0.211 mmag in adjacent colour. When we repeated the assignment with the native spectra, two of the 1,700 quiescent templates in occupied mass bins swapped ranks in $g-r$. One of 691 galaxies changed template. The 95th percentile of absolute colour differences was 0.161 mmag, but the largest colour difference reached 28.2 mmag and the largest single-band difference reached 0.251 mag. These maxima reflect the change of template. To isolate the effect of spectral resolution, keep the assignment fixed.
