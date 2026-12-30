from pathlib import Path
import unittest
from unittest.mock import patch, mock_open
import yaml

import numpy as np

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import galshop as api
from galshop.products import align
from galshop.settings import flatten, grouped


class TestStages(unittest.TestCase):
    """Tests pipeline status, config roundtrip, product alignment, and library validation."""

    def setUp(self):
        """Set quickstart config path and loaded config for tests."""
        self.config_path = Path(__file__).resolve().parents[1] / "examples" / "quickstart" / "config.yaml"
        self.cfg = api.load_config(self.config_path)

    def test_pipeline_status(self):
        """Verify Pipeline(config_path).status() returns a nonempty string."""
        with api.Pipeline(self.config_path) as p:
            status = p.status()
        self.assertIsInstance(status, str)
        self.assertTrue(status.strip())

    def test_config_roundtrip(self):
        """Verify flatten(grouped(cfg)) equals loaded config."""
        self.assertEqual(flatten(grouped(self.cfg)), self.cfg)

    def test_align_reorders_by_ids(self):
        """Verify align maps gala_id/z_obs rows to requested ids."""
        data = {
            "gala_id": np.array([42, 17, 30]),
            "z_obs": np.array([0.1, 0.3, 0.5]),
        }
        result = align(data, [17, 42])
        np.testing.assert_array_equal(result["gala_id"], np.array([17, 42]))
        np.testing.assert_allclose(result["z_obs"], np.array([0.3, 0.1]))

    def test_align_missing_id_raises_keyerror(self):
        """Verify align raises KeyError for an unknown gala_id."""
        data = {
            "gala_id": np.array([42, 17, 30]),
            "z_obs": np.array([0.1, 0.3, 0.5]),
        }
        with self.assertRaises(KeyError):
            align(data, [17, 99])

    def test_ensure_library_missing_bins_raises_valueerror(self):
        """Verify ensure_library raises ValueError for absent bin data."""
        missing = Path(__file__).resolve().parent / "_nonexistent_library"
        model = api.make_model(self.cfg)
        with self.assertRaises(ValueError):
            api.construction.ensure_library(missing, model=model)

    def test_random_catalog_reproducible(self):
        """Check deterministic angular samples and resampled redshifts."""
        from galshop.geometry import random_catalog
        gal = {"z_obs": np.array([0.1, 0.2, 0.3])}
        settings = {"multiplier": 10, "seed": 1}
        ra_range = np.array([-2.0, 2.0])
        dec_range = np.array([-2.0, 2.0])
        settings.update(ra=ra_range, dec=dec_range)
        cat = random_catalog(gal, settings)
        self.assertEqual(len(cat['ra']), len(gal["z_obs"]) * settings["multiplier"])
        self.assertTrue(np.all((cat["ra"] <= 2) | (cat["ra"] >= 358)))
        self.assertTrue(np.all((cat["dec"] >= dec_range[0]) & (cat["dec"] <= dec_range[1])))
        self.assertTrue(np.all(np.isin(cat["z_obs"], gal["z_obs"])))
        cat2 = random_catalog(gal, settings)
        np.testing.assert_array_equal(cat["ra"], cat2["ra"])
        np.testing.assert_array_equal(cat["dec"], cat2["dec"])
        np.testing.assert_array_equal(cat["z_obs"], cat2["z_obs"])

    def test_init_config_patch_open(self):
        """Check that full initialization creates a new annotated YAML."""
        from galshop.settings import init_config
        m = mock_open()
        with patch("galshop.settings.open", m, create=True):
            init_config("dummy.yaml", full=True)
        m.assert_called_once_with("dummy.yaml", "x", encoding="utf-8")
        written = "".join(call[0][0] for call in m().write.call_args_list)
        loaded = yaml.safe_load(written)
        self.assertIn("model", loaded["hod"])
        self.assertIn("settings", loaded["sfh"])
        self.assertIn("settings", loaded["photometry"])
