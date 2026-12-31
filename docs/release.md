# GalSHOP release checklist

The first release targets **0.1.0** with tag **v0.1.0**. CI runs checks only.

## Before tagging

- [ ] Confirm the redistribution terms for the [Quick start catalogue](../CITATION.md#quick-start-halo-catalogue). Record the applicable permission or replace the sample and update its checksum, documentation and expected galaxy count.
- [ ] Confirm the software authors and repository in `CITATION.cff` and `pyproject.toml`. Set the same final version in both files. Add the actual release date to the citation when known.
- [ ] Review the release diff and staged files. Check that local paths, generated catalogues and private regression fixtures are absent from the release.
- [ ] Run the [portable tests and Quick start](tests.md) from a fresh checkout. Confirm CI passes on Python 3.9, 3.11 and 3.12. Check the oldest supported Python separately before claiming compatibility.
- [ ] Verify the installed wheel includes the SSP grid, filter curves, 11 line tables and default YAML. Confirm the Quick start produces 691 galaxies and a second run preserves HDF5 timestamps.
- [ ] Check the scientific regressions against the reference catalogues and record any changes in observables or random streams.

## Publication

After approval, tag the reviewed commit and use that same commit for each public repository. Verify the tag target and release notes before publishing. Record the wheel checksum alongside any distributed wheel.

## Draft notes for 0.1.0

GalSHOP populates halos with galaxies, builds mass-binned SED libraries and computes multiband AB photometry. The Quick start uses bundled 20 Å SSPs and 11 emission lines. See [broadband accuracy](tests.md#broadband-accuracy) for the comparison with the original spectra.

Users of the development version should regenerate zero-DRW libraries and angular randoms in a fresh work directory. All SFHs now recover the target stellar mass on the SSP age grid. Randoms sample uniformly in solid angle within the requested rectangle. The new `photometry.model.calibration` switch defaults to the previous calibration. Existing products are reused without comparing settings.
