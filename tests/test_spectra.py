"""Photometry checks for bundled SSPs, line emission and flux-conserving bins."""
import io
from pathlib import Path
from unittest.mock import patch
import sys
import unittest

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import galshop as api
from galshop.pool import selected_seds
from galshop.ssp import rebin
from galshop.stellar import LINES


class TestSSP(unittest.TestCase):
    def test_rebin_triangular_absorption(self):
        """No inputs, returns None; checks exact bin means and flux conservation in native wavelength/flux units."""
        wave = np.array([0.0, 0.6, 1.4, 1.9, 2.5, 3.2, 3.9, 4.7, 5.0])
        flux = np.array([1.0, 1.0, 1.0, 0.2, 1.0, 1.0, 1.0, 1.0, 1.0])
        edges = np.array([0.0, 0.8, 1.7, 2.2, 3.0, 4.4, 5.0])
        expected = np.array([1.0, 0.92, 0.384, 0.925, 1.0, 1.0])
        out = rebin(wave, flux, edges)
        np.testing.assert_allclose(out, expected, rtol=0.0, atol=1e-12)
        area = float(np.sum(out * np.diff(edges)))
        self.assertAlmostEqual(area, 4.56, places=12)
        spectra2 = np.vstack((flux, 2.0 * flux))
        expected2 = np.vstack((expected, 2.0 * expected))
        out2 = rebin(wave, spectra2, edges)
        np.testing.assert_allclose(out2, expected2, rtol=0.0, atol=1e-12)

    def test_rebin_uncovered_raises(self):
        """No inputs, returns None; checks ValueError outside native wavelength coverage in native units."""
        wave = np.array([0.0, 1.0, 2.0])
        flux = np.array([1.0, 1.0, 1.0])
        with self.assertRaises(ValueError):
            rebin(wave, flux, np.array([0.0, 2.1]))


class TestLinePhotometry(unittest.TestCase):
    def test_line_magnitudes_against_dense_grid(self):
        """Test magnitudes(wave[A], seds[Lsun/A], picks, z, filters, line_lum[Lsun], fwhm[A]); returns AB mag dict."""
        fwhm = 10.0
        z1, z2 = 0.1, 0.2
        ha = LINES['Ha']
        ha_i = list(LINES).index('Ha')
        obs_ha1 = ha * (1.0 + z1)
        fw = np.linspace(obs_ha1 - 30.0, obs_ha1 + 30.0, 121)
        edge = (fw >= obs_ha1).astype(float)  # cuts Ha at z=.1; Ha at z=.2 lies outside
        ones = np.ones_like(fw)
        filters = [api.Filter('x', fw, edge), api.Filter('y', fw, ones)]

        picks = np.array([0, 1, 0, 1])
        z = np.array([0.1, 0.1, 0.2, 0.2])

        lo = fw[0] / (1.0 + z2) - 5.0
        hi = fw[-1] / (1.0 + z1) + 5.0
        wave_dense = np.arange(lo, hi + 0.02, 0.02)
        wave_coarse = np.linspace(lo, hi, 5)

        cont = np.array([1.0, 2.0])  # Lsun/A
        line_lum = np.zeros((2, len(LINES)))  # Lsun
        line_lum[:, ha_i] = [1000.0, 500.0]
        sigma = fwhm / 2.355
        prof = np.exp(-0.5 * ((wave_dense - ha) / sigma) ** 2)
        prof /= np.sqrt(2.0 * np.pi) * sigma
        sed_dense = cont[:, None] + line_lum[:, ha_i][:, None] * prof[None, :]
        sed_coarse = cont[:, None] * np.ones((1, wave_coarse.size))

        cosmo = api.LCDM()
        ref = api.magnitudes(wave_dense, sed_dense, picks, z, filters,
                             cosmology=cosmo, line_fwhm=fwhm)
        got = api.magnitudes(wave_coarse, sed_coarse, picks, z, filters,
                             cosmology=cosmo, line_luminosity=line_lum,
                             line_fwhm=fwhm)
        for name in ('x', 'y'):
            np.testing.assert_allclose(got[name], ref[name], rtol=0.0, atol=2e-5)

        ref_abs = api.magnitudes(wave_dense, sed_dense, picks, None, filters,
                                 cosmology=cosmo, absolute=True, line_fwhm=fwhm)
        got_abs = api.magnitudes(wave_coarse, sed_coarse, picks, None, filters,
                                 cosmology=cosmo, absolute=True,
                                 line_luminosity=line_lum, line_fwhm=fwhm)
        for name in ('x', 'y'):
            np.testing.assert_allclose(got_abs[name], ref_abs[name],
                                       rtol=0.0, atol=2e-5)


class TestBundledData(unittest.TestCase):
    """Check bundled SSP and SDSS data accessed through galshop.api."""

    def test_ssp_data(self):
        """Check SSP HDF5 from api.load_config({}): age (260, decreasing), wave centers (480, Å), spec/0.00 finite; returns None."""
        cfg = api.load_config({})
        ssp_path = Path(cfg["data"]["ssp"])
        self.assertTrue(ssp_path.is_file())
        with h5py.File(str(ssp_path), "r") as h5:
            age = h5["age"][...]
            self.assertEqual(age.shape, (260,))
            self.assertTrue(np.all(np.diff(age) < 0))
            wave = h5["wave"][...]
            self.assertEqual(wave.shape, (480,))
            np.testing.assert_allclose(wave, np.arange(2010, 11590 + 20, 20))
            spec = h5["spec"]
            self.assertEqual(len(spec.keys()), 200)
            data = spec["0.00"][...]
            self.assertEqual(data.shape, (260, 480))
            self.assertTrue(np.isfinite(data).all())

    def test_bundled_ssp_write(self):
        """Test write_ssp synthetic records (wave input units, age decreasing Gyr); returns None."""
        from galshop.ssp import write_ssp

        wave = np.array([1.0, 2.0, 3.0])
        records = [(-0.1, wave, np.ones((3, 3))), (0.0, wave, np.full((3, 3), 2.0))]
        age = np.array([2.0, 1.0, 0.0])  # Gyr, decreasing
        edges = np.array([1.0, 2.5, 3.0])
        for edges_ in (None, edges):
            buf = io.BytesIO()
            write_ssp(buf, age, records, edges=edges_)
            buf.seek(0)
            with h5py.File(buf, "r") as h5:
                assert {"-0.10", "0.00"} <= set(h5["spec"])
                expected_wave = wave if edges_ is None else np.array([1.75, 2.75])
                np.testing.assert_array_equal(h5["wave"][:], expected_wave)
                np.testing.assert_array_equal(h5["age"][:], age)
                np.testing.assert_array_equal(h5["spec/-0.10"][:], 1.)
                np.testing.assert_array_equal(h5["spec/0.00"][:], 2.)
                assert np.all(np.diff(h5["age"][:]) < 0)

    def test_sdss_curves(self):
        """Check api.sdss() returns five curves with increasing wave [Å] and positive peak response; returns None."""
        curves = api.sdss()
        self.assertEqual(len(curves), 5)
        for curve in curves:
            self.assertTrue(np.all(np.diff(curve.wave) > 0))
            self.assertGreater(curve.response.max(), 0)


class TestSelectedSEDs(unittest.TestCase):
    """Unit tests for selected_seds HDF5 indexing."""

    def test_selected_seds_indexing_sparse_and_dense(self):
        """Inputs: none; returns None; checks continuum (10,4), line_luminosity (10,11) integrated Lsun, and line_fwhm width 12 for sparse and dense picks."""
        orig_continuum = np.arange(10 * 4).reshape(10, 4)
        orig_lines = np.arange(10 * 11).reshape(10, 11)
        real_h5_file = h5py.File

        def make_file(*args, **kwargs):
            """Inputs: ignored HDF5 open args; returns fresh in-memory h5py.File with deterministic continuum (10,4), line_luminosity (10,11) integrated Lsun, and line_fwhm scalar 12."""
            handle = real_h5_file(io.BytesIO(), "w")
            handle.create_dataset("continuum", data=orig_continuum)
            handle.create_dataset("line_luminosity", data=orig_lines)
            handle.create_dataset("line_fwhm", data=12)
            handle.create_dataset("line_wavelength", data=list(LINES.values()))
            return handle

        with patch("galshop.pool.h5py.File", side_effect=make_file):
            for picks in ([7, 2, 2, 8], [9, 8, 0, 1, 2, 3, 4, 9]):
                continuum, local, lines, width = selected_seds(Path("bin.h5"), picks)
                np.testing.assert_array_equal(continuum[local], orig_continuum[picks])
                np.testing.assert_array_equal(lines[local], orig_lines[picks])
                self.assertEqual(width, 12)
