# Citing GalSHOP

Use [CITATION.cff](CITATION.cff) for the software citation. The Paper I citation is pending. For reproducibility, record the software revision, YAML configuration, input catalogue, library release, random seeds and filter provenance.

Please cite the simulation, stellar population models and survey response curves used in your analysis. The example uses a Bolshoi subsample, a rebinned [FSPS](https://github.com/cconroy20/fsps) stellar population grid, SDSS responses from python-fsps and empirical SDSS emission line tables. See the [data provenance and checksums](galshop/assets/README.md).

## Quick start halo catalogue

`examples/quickstart/halos.h5` contains 345 distinct halos from the original [Bolshoi simulation](https://arxiv.org/abs/1002.3660) at scale factor 0.90735. The parent catalogue uses [ROCKSTAR](https://arxiv.org/abs/1110.4372) and [Consistent Trees](https://arxiv.org/abs/1110.4370). The box is 250 comoving Mpc/h on a side, with Ωm = 0.27 and h = 0.70.

The example's `halo_id` gives the zero-based row in the distinct-host catalogue after the cut M200m > 10^10.6 Msun/h. Use it only within this sample lineage. The scale radius was converted from comoving kpc/h to comoving Mpc/h.

The GalSHOP MIT license covers the software. Redistribution permission for this particular halo catalogue remains unverified. Confirm the terms with the catalogue provider before redistributing the file.

SHA-256 of `halos.h5` is `f1bfb1f61d2c2812348ea27641ed6f8e71c8263ff97da5421997a14e2f227e16`.
