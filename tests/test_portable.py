"""Small synthetic inputs only. No production data, FSPS or disk output."""
import dataclasses
import io
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

import h5py
import numpy as np
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import galshop as api
from galshop.geometry import sky
from galshop import load_config, run, reobserve, read_catalog


class TestGalSHOPPipeline(unittest.TestCase):
    def make_cfg(self):
        """Return test configuration dict with top-level filters, data, observer, cosmology, and input sections."""
        return {
            'filters': [{'demo': str(Path(__file__).resolve().parents[1] / 'examples' / 'demo.dat')}],
            'data': {'ssp': 'ssp', 'pool': 'pool', 'version': 'v1'},
            'observer': [10., 20., 30.],
            'cosmology': {'H0': 70, 'Om0': .3},
            'input': {
                'fields': {'x': ['pos', 0], 'y': ['pos', 1], 'z': ['pos', 2], 'halo_id': 'id'},
                'start': 1,
                'stop': 5,
                'rs_unit': 'kpc/h',
            },
        }

    def make_source(self):
        """Return source array of 5 hosts. pos [Mpc/h], mass [Msun/h], rs [kpc/h], velocities [km/s]."""
        obs = np.array([10., 20., 30.])
        pos = obs[None, :] + np.tile([300., 0., 0.], (5, 1))
        return {
            'pos': pos, 'id': np.arange(5) + 1,
            'mass': np.full(5, 1e13), 'rs': np.full(5, 30.),
            'vrms': np.zeros(5), 'vx': np.zeros(5), 'vy': np.zeros(5), 'vz': np.zeros(5),
        }

    def setUp(self):
        """Prepare a fresh configuration for each test."""
        self.cfg = self.make_cfg()

    def use_test_spectra(self):
        """Substitute only the grid and library for interface tests."""
        import galshop.pipeline as pl
        import galshop.pool as pool
        grids = (np.array([2000., 8000.]), None)
        bin_ret = {
            'gt': np.array([0, 1]), 'lgMs': np.array([8., 9.]), 'sfr': np.array([1., 2.]),
            'age_mw': np.array([1., 2.]), 'gr': np.array([0.]),
            'sed': np.ones((2, 2)),
        }
        for p in (patch.object(pl, 'grids', return_value=grids),
                  patch.object(pool.Library, 'bin', return_value=bin_ret)):
            p.start()
            self.addCleanup(p.stop)

    def test_run_and_reobserve(self):
        """Run pipeline and reobserve; assert RA/Dec, gala_id/pool_index, version guards."""
        self.use_test_spectra()
        cfg = self.cfg
        src = self.make_source()
        cat = run(cfg, source=src)
        alt = [{'alt': cfg['filters'][0]['demo']}]
        cat2 = reobserve(cat, {'filters': alt, 'runtime': {'chunk': 1, 'workers': 2}})
        self.assertNotIn('m_demo', cat2)
        self.assertIn('m_demo', cat)
        with self.assertRaises(KeyError):
            load_config({'hod': {'sigm': 0.5}})
        np.testing.assert_array_equal(cat2['gala_id'], cat['gala_id'])
        np.testing.assert_array_equal(cat2['pool_index'], cat['pool_index'])
        np.testing.assert_array_equal(cat2['m_alt'], cat['m_demo'])
        np.testing.assert_array_equal(cat2['M_alt'], cat['M_demo'])

        with self.assertRaises(ValueError):
            reobserve(cat, {'data': {'version': 'v2'}})
        with self.assertRaises(ValueError):
            reobserve(cat, {'hod': {'sigma': .51}})

    def test_observation_ec_and_noise(self):
        """Assert custom EC and noise produce m_demo_ec and m_demo_obs columns."""
        self.use_test_spectra()
        cfg = self.make_cfg()
        cfg['observation'] = {'ec': {'demo': [1., 1.]}, 'noise': {'demo': [22.53, .01, .321]}}
        src = self.make_source()
        cat = run(cfg, source=src)
        np.testing.assert_allclose(cat['m_demo_ec'], cat['m_demo'] - (cat['z_obs'] - .1))
        self.assertIn('m_demo_obs', cat)

    def test_mapping(self):
        """Check original host rows, persistent IDs and +x centrals in degrees."""
        self.use_test_spectra()
        cat = run(self.cfg, source=self.make_source())
        central = cat['name'] == b'c'
        self.assertEqual(sorted(cat['source_row'][central]), [1, 2, 3, 4])
        np.testing.assert_array_equal(cat['halo_id'], self.make_source()['id'][cat['source_row']])
        np.testing.assert_array_equal(cat['ra'][central], 0.)
        np.testing.assert_array_equal(cat['dec'][central], 0.)
        np.testing.assert_array_equal(cat['z_cos'], cat['z_obs'])

    def test_roundtrip(self):
        """Write catalog to in-memory HDF5 via patched h5py.File and assert config and all columns roundtrip identically."""
        self.use_test_spectra()
        real_open = h5py.File
        buf = io.BytesIO()
        with patch.object(h5py, 'File', side_effect=lambda name, mode: real_open(buf, 'w' if mode == 'x' else 'r')):
            cat = run(dict(self.cfg, output={'path': 'x.h5'}), source=self.make_source())
            restored = read_catalog('x.h5')
        self.assertEqual(cat.config, restored.config)
        for col in cat:
            np.testing.assert_array_equal(cat[col], restored[col])
        self.assertIsNone(reobserve(restored, {}).config['output']['path'])

    def test_nested_config_sections_are_typed(self):
        """Check configured model sections map to LCDM, Stellar, HOD, Seeds instances and calibration values."""
        model = api.make_model(api.load_config(self.cfg))
        self.assertEqual(model.geometry, api.LCDM())
        self.assertEqual(model.stellar, api.Stellar())
        self.assertEqual(model.hod, api.HOD())
        self.assertEqual(model.seeds, api.Seeds())
        self.assertAlmostEqual(model.absolute_delta, -2.5 * np.log10(1.1))
        self.assertAlmostEqual(model.apparent_delta, -2.5 * np.log10(1.1))
        self.assertEqual(tuple(model.rank), (0.5, 0.5))

    def test_sfh_onset(self):
        """Check the fitted onset on an SSP age grid extending to 17 Gyr."""
        model = api.make_model(api.load_config({}), require_geometry=False)
        red = dataclasses.replace(
            model.stellar.red,
            t0=(16., 0.),
            shape_scatter=(0., 0.),
            drw_scatter=(0., 0.),
        )
        stellar = dataclasses.replace(model.stellar, red=red)
        model = dataclasses.replace(model, stellar=stellar)

        sfh, av, metal = api.histories(
            np.array([10.4]),
            0,
            np.array([17., 15., 14., 10., 1., 0.]),
            model,
            np.random.RandomState(1),
        )
        self.assertEqual(sfh.flat[0], 0.)  # age 17 Gyr
        self.assertGreater(sfh.flat[1], 0.)  # age 15 Gyr

    def test_sky_geometry_and_rsd(self):
        """Check sky coordinates in deg and redshift offsets for relative y/z offsets and +100 km/s radial velocity."""
        model = api.make_model(api.load_config(self.cfg))
        gal = np.rec.fromrecords(
            [(10., 320., 30., 0., 100., 0.),
             (10., 20., 330., 0., 0., 100.)],
            names=['x', 'y', 'z_pos', 'vx', 'vy', 'vz'])
        out = sky(gal, model, central_z=np.array([0.1]))
        self.assertAlmostEqual(out['ra'][0], 90.0)
        self.assertAlmostEqual(out['dec'][1], 90.0)
        self.assertAlmostEqual(out['z_obs'][0], 0.1 + (1 + 0.1) * 100 / 299792.458)
        model_norsd = dataclasses.replace(model, rsd=False)
        out_norsd = sky(gal, model_norsd, central_z=np.array([0.1]))
        self.assertAlmostEqual(out_norsd['z_obs'][0], 0.1)

    def test_rebuild_library_has_no_pool_and_tracks_version(self):
        """Check rebuild library leaves data.pool as None and changes when configured data version changes."""
        cfg = api.load_config(dict(self.cfg, library={'mode': 'rebuild'},
                                   stellar={'line_scale': 0.},
                                   data={'ssp': 'ssp', 'version': 'a'}))
        library = api.make_library(cfg)
        self.assertIsNone(library.data.pool)
        cfg_b = api.load_config(dict(self.cfg, library={'mode': 'rebuild'},
                                     stellar={'line_scale': 0.},
                                     data={'ssp': 'ssp', 'version': 'b'}))
        library_b = api.make_library(cfg_b)
        self.assertNotEqual(library, library_b)

    def test_in_memory_workflow(self):
        """Run YAML/HDF5 in-memory workflow and reobserve; compare m_demo catalogs (AB mag)."""
        self.use_test_spectra()
        from galshop.workflow import run, reobserve

        src = self.make_source()
        halo_buf = io.BytesIO()
        out_buf = io.BytesIO()
        alt_buf = io.BytesIO()
        real_open = h5py.File

        with real_open(halo_buf, 'w') as hf:
            for k, v in src.items():
                hf.create_dataset(k, data=v)

        buffers = {'in.h5': halo_buf, 'out.h5': out_buf, 'alt.h5': alt_buf}

        def fake_file(name, mode):
            """Map filename to in-memory buffer and open h5py.File in translated mode."""
            buf = buffers[Path(name).name]
            m = 'w' if mode in ('x', 'w') else 'r'
            return real_open(buf, m)

        yaml_main = yaml.safe_dump(dict(self.cfg, input=dict(self.cfg["input"], path="in.h5"), output={"path": "out.h5"}))
        yaml_alt = yaml.safe_dump({"output": {"path": "alt.h5"}})
        texts = {'run.yaml': yaml_main, 'other.yaml': yaml_alt}
        read_text = Path.read_text

        def fake_read_text(pself, *a, **kw):
            """Return canned YAML text keyed by file basename."""
            if pself.name in texts:
                return texts[pself.name]
            return read_text(pself, *a, **kw)

        with patch.object(h5py, 'File', side_effect=fake_file), \
             patch.object(Path, 'read_text', fake_read_text), patch('sys.stdout', io.StringIO()):
            run('run.yaml')
            reobserve('out.h5', 'other.yaml')
            out_buf.seek(0)
            alt_buf.seek(0)
            a = read_catalog('out.h5')['m_demo']
            b = read_catalog('alt.h5')['m_demo']
            self.assertTrue((a == b).all())

    def test_archive_layout(self):
        """Exercise the actual SSP grid and archive readers on synthetic HDF5 files."""
        real_open = h5py.File

        def fake_file(path, mode):
            """Open an in-memory h5py.File without disk access; path is the archive path, mode must be 'r', returns a populated h5py.File."""
            self.assertEqual(mode, 'r')
            name = Path(path).name
            f = real_open(io.BytesIO(), 'w')
            if name == 'Spec_Z_0.00.h5':
                f['wave'] = np.array([2000., 8000.])
                f['age'] = np.array([1., 0.])
            else:
                index = int(name.split('_')[1].split('.')[0])
                f.attrs['physical_mass_bin'] = index
                f['bin_idx'] = np.full(2, index)
                f['gt'] = np.array([0, 1])
                f['lgMs'] = np.array([10., 10.])
                f['sfr'] = np.array([-10., -9.])
                f['age_mw'] = np.array([1., .5])
                f['M_g'] = np.array([0., 0.])
                f['M_r'] = np.array([0., 0.])
                f['sed'] = np.ones((2, 2))
            return f

        with patch.object(h5py, 'File', side_effect=fake_file):
            cat = run(self.make_cfg(), source=self.make_source())
            replayed = reobserve(cat, {})
            for field in cat:
                np.testing.assert_array_equal(cat[field], replayed[field])
