# Assets

- `ssp20.h5` was rebinned from FSPS spectra generated with python-fsps 0.4.3. The grid covers 260 ages in descending order and 200 metallicities. Each of the 480 rest-frame vacuum bins stores the mean luminosity density in Lsun per Angstrom per initial solar mass. The bins span 2000–11600 Å in steps of 20 Å. The original tables did not record the wrapper version, so the release metadata here reflect the author's confirmation.
- `sdss.npz` contains five responses obtained via python-fsps 0.4.3 on a 1 Angstrom grid.
- `lines/` contains the project's empirical SDSS grids for 11 emission lines. Luminosities are 10^42 erg/s, binned by log stellar mass and log specific SFR.

The [FSPS repository](https://github.com/cconroy20/fsps) provides the stellar population model and SDSS responses. Cite the models and survey data used in your work.

## Checksums (SHA-256)

```text
19a8494634f292f61d0110cfef457de6a5c6a76bbf3a90b92a35b4b6f2ff6a93  ssp20.h5
ce1b1e8d77f68715b58134d4f23eb7522a99fb666e7f05ea582276928768bdba  sdss.npz
```

## FSPS license

The MIT License (MIT)

Copyright (c) 2009-2021 Charlie Conroy & contributors.

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
