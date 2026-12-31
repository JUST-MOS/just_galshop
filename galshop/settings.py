"""YAML and Python mappings share the same parameter resolution."""
import importlib.resources
import copy
from pathlib import Path

import numpy as np
import yaml

from .config import Data, HOD, LCDM, Model, Population, Seeds, Stellar
from .pool import Library, Rebuild
from .photometry import Filter, sdss


def asset(name):
    """Return the package path of the requested data file or directory."""
    return Path(__file__).parent / "assets" / name


def supply_defaults(cfg):
    """Resolve omitted SSP and line paths in a flat configuration in place."""
    data = cfg["data"]
    if data["ssp"] is None:
        data["ssp"] = str(asset("ssp20.h5"))
    if data["lines"] is None:
        data["lines"] = str(asset("lines"))


def _deep_merge(base, override, prefix=""):
    """Apply overrides to a config tree, rejecting unknown options by dotted path."""
    out = copy.deepcopy(base)
    for k, v in override.items():
        path = f"{prefix}{k}"
        if k not in out:
            raise KeyError(f"unknown config key: {path}")
        if path in ("input.fields", "observation.ec", "observation.noise",
                    "observe.model.ec", "observe.model.noise"):
            out[k] = copy.deepcopy(v)
        elif isinstance(v, dict) and isinstance(out[k], dict):
            out[k] = _deep_merge(out[k], v, prefix=f"{path}.")
        else:
            out[k] = copy.deepcopy(v)
    return out


def _resolve_path(p, base):
    """Resolve path p against base dir; returns absolute Path."""
    path = Path(p)
    return path if path.is_absolute() else (base / path).resolve()


_PATH_KEYS = {
    ("input", "path"),
    ("output", "path"),
    ("data", "ssp"),
    ("data", "lines"),
    ("data", "pool"),
}


def _walk_resolve(cfg, base):
    """Resolve known path string entries in cfg against base; mutates dict in place."""
    for section, key in _PATH_KEYS:
        sec = cfg.get(section)
        if isinstance(sec, dict) and isinstance(sec.get(key), (str, Path)):
            sec[key] = str(_resolve_path(sec[key], base))
    cfg["workdir"] = str(_resolve_path(cfg["workdir"], base))
    for f in list(cfg["filters"]) + list(cfg["rank_filters"] or []):
        if isinstance(f, dict):
            for k, v in f.items():
                if isinstance(v, (str, Path)):
                    f[k] = str(_resolve_path(v, base))
    return cfg


def init_config(path, full=False):
    """Create a new minimal or fully annotated YAML file at path."""
    if full:
        text = importlib.resources.read_text(__package__, 'default.yaml')
    else:
        text = (
            "workdir: run\n"
            "input:\n"
            "  path: halos.h5\n"
            "observer: [0, 0, 0]  # Mpc/h\n"
            "cosmology:\n"
            "  H0: 70\n"
            "  Om0: 0.30\n"
            "photometry:\n"
            "  settings:\n"
            "    filters: [g, r, i]\n"
        )
    with open(path, 'x', encoding="utf-8") as fh:
        fh.write(text)


def flatten(cfg):
    """Flatten nested cfg dict into flat dict of section dicts; input/output are plain dicts of config values."""
    flat = {}
    for key in ('workdir', 'observer', 'rsd', 'cosmology', 'seeds', 'input', 'output', 'random', 'diagnostics'):
        flat[key] = cfg[key]
    flat['selection'] = {
        'log_host_min': cfg['hod']['model']['log_host_min'],
        'log_sat_min': cfg['hod']['model']['log_sat_min'],
        'first_bin': cfg['sfh']['settings']['first_bin'],
        'n_bins': cfg['sfh']['settings']['n_bins'],
    }
    flat['stellar'] = dict(cfg['sfh']['model'], **cfg['sed']['model'])
    flat['hod'] = {
        k: v for k, v in cfg['hod']['model'].items()
        if k not in ('log_host_min', 'log_sat_min')
    }
    flat['runtime'] = {
        'batches': cfg['hod']['settings']['batches'],
        'chunk': cfg['photometry']['settings']['chunk'],
        'workers': cfg['photometry']['settings']['workers'],
    }
    flat['library'] = {
        'per_type': cfg['sfh']['settings']['per_type'],
        'seed': cfg['sfh']['settings']['seed'],
        'mode': cfg['assign']['settings']['mode'],
    }
    flat['data'] = {
        'ssp': cfg['sed']['settings']['ssp'],
        'lines': cfg['sed']['settings']['lines'],
        'version': cfg['sed']['settings']['version'],
        'pool': cfg['assign']['settings']['sed_library'],
    }
    flat['rank'] = cfg['assign']['model']['rank']
    flat['rank_filters'] = cfg['sed']['settings']['rank_filters']
    flat['filters'] = cfg['photometry']['settings']['filters']
    flat['calibration'] = cfg['photometry']['model']
    flat['observation'] = cfg['observe']['model']
    return flat


def grouped(flat):
    """Rebuild nested cfg from flat dict of section dicts; input/output are plain dicts of config values."""
    sed_keys = ('dust_index', 'line_scale', 'line_fwhm')
    cfg = {}
    for key in ('workdir', 'observer', 'rsd', 'cosmology', 'seeds', 'input', 'output', 'random', 'diagnostics'):
        cfg[key] = flat[key]
    cfg['hod'] = {
        'model': {
            **flat['hod'],
            'log_host_min': flat['selection']['log_host_min'],
            'log_sat_min': flat['selection']['log_sat_min'],
        },
        'settings': {'batches': flat['runtime']['batches']},
    }
    cfg['sfh'] = {
        'settings': {
            'first_bin': flat['selection']['first_bin'],
            'n_bins': flat['selection']['n_bins'],
            'per_type': flat['library']['per_type'],
            'seed': flat['library']['seed'],
        },
        'model': {k: v for k, v in flat['stellar'].items() if k not in sed_keys},
    }
    cfg['sed'] = {
        'model': {k: flat['stellar'][k] for k in sed_keys},
        'settings': {
            'ssp': flat['data']['ssp'],
            'lines': flat['data']['lines'],
            'version': flat['data']['version'],
            'rank_filters': flat['rank_filters'],
        },
    }
    cfg['assign'] = {
        'settings': {
            'mode': flat['library']['mode'],
            'sed_library': flat['data']['pool'],
        },
        'model': {'rank': flat['rank']},
    }
    cfg['photometry'] = {
        'settings': {
            'chunk': flat['runtime']['chunk'],
            'workers': flat['runtime']['workers'],
            'filters': flat['filters'],
        },
        'model': flat['calibration'],
    }
    cfg['observe'] = {'model': flat['observation']}
    return cfg


def load_config(config, *, base_config=None):
    """Merge YAML or a mapping over base_config or packaged defaults. Return resolved paths."""
    default_text = importlib.resources.read_text(__package__, "default.yaml")
    default = yaml.safe_load(default_text) or {}

    if isinstance(config, dict):
        override = config
        base = Path.cwd()
    else:
        cpath = Path(config).resolve()
        override = yaml.safe_load(cpath.read_text()) or {}
        base = cpath.parent

    flat_keys = {"runtime", "filters", "data", "stellar", "observation",
                 "selection", "calibration", "library", "rank", "rank_filters"}
    # Catalogues saved before the switch always used calibrated magnitudes.
    if base_config is not None and "calibration" not in base_config["calibration"]:
        base_config = dict(base_config, calibration=dict(base_config["calibration"], calibration=True))
    # Keep the original in-memory API for existing column dictionaries.
    if flat_keys.intersection(override) or ("hod" in override and
            not {"model", "settings"}.intersection(override["hod"])):
        merged = _deep_merge(base_config if base_config is not None else flatten(default), override)
    else:
        template = grouped(base_config) if base_config is not None else default
        merged = flatten(_deep_merge(template, override))
    supply_defaults(merged)
    return _walk_resolve(merged, base)


def make_filters(cfg):
    """Return tuple of photometry Filter objects from cfg['filters']."""
    out = []
    for f in cfg["filters"]:
        if isinstance(f, str):
            if f not in "ugriz" or len(f) != 1:
                raise ValueError(f"unknown builtin band: {f}")
            out.append(sdss(f)[0])
        elif isinstance(f, dict) and len(f) == 1:
            name, path = next(iter(f.items()))
            if not isinstance(name, str) or not name or "/" in name:
                raise ValueError("A filter needs a nonempty name without /")
            x, y = np.loadtxt(path, unpack=True)
            out.append(Filter(name, x, y))
        else:
            raise ValueError(f"bad filter entry: {f!r}")
    return tuple(out)


def _tuplify(v):
    """Recursively convert lists to tuples for hashability; returns converted value."""
    if isinstance(v, list):
        return tuple(_tuplify(x) for x in v)
    if isinstance(v, dict):
        return {k: _tuplify(x) for k, x in v.items()}
    return v


def make_model(cfg, *, require_geometry=True):
    """Build a Model. Only stages using the sky require observer coordinates and cosmology."""
    stellar_cfg = _tuplify(dict(cfg["stellar"]))
    red = Population(**stellar_cfg.pop("red"))
    blue = Population(**stellar_cfg.pop("blue"))
    stellar = Stellar(red=red, blue=blue, **stellar_cfg)

    seeds = Seeds(**_tuplify(dict(cfg["seeds"])))
    hod = HOD(**_tuplify(dict(cfg["hod"])))

    observer = tuple(cfg["observer"]) if cfg["observer"] is not None else None
    geometry = cfg["cosmology"]
    has_geometry = geometry["H0"] is not None and geometry["Om0"] is not None
    if require_geometry and (observer is None or len(observer) != 3):
        raise ValueError("Supply observer as [x, y, z] in comoving Mpc/h")
    if require_geometry and not has_geometry:
        raise ValueError("Specify simulation cosmology.H0 and cosmology.Om0")
    rank = cfg['rank']
    if len(rank) != 2 or any(not (-1 <= r <= 1) for r in rank):
        raise ValueError('rank must be exactly two Spearman correlations in [-1, 1]')

    sel = cfg['selection']
    if sel['first_bin'] < 0 or sel['n_bins'] <= 0:
        raise ValueError('first_bin must be >= 0 and n_bins > 0')

    if sel['first_bin'] + sel['n_bins'] > 48:
        raise ValueError("The template grid spans bins 0 through 47. Check sfh.settings.")
    if cfg['runtime']['batches'] <= 0:
        raise ValueError('runtime.batches must be > 0')
    model = Model(
        name="observer",
        box=0.,
        geometry=LCDM(**geometry) if has_geometry else None,
        hod=hod,
        stellar=stellar,
        seeds=seeds,
        rsd=cfg["rsd"],
        observer=observer,
        batches=cfg["runtime"]["batches"],
        rank=tuple(cfg["rank"]),
        **cfg["selection"],
        **_tuplify(cfg["calibration"]),
    )
    return model


def make_library(cfg):
    """Resolve library dependencies for the selected archive or rebuild mode."""
    data_cfg = cfg["data"]
    lib_cfg = cfg["library"]
    pool = Path(data_cfg["pool"]) if data_cfg.get("pool") else Path(cfg["workdir"]) / "sed-lib"
    version = data_cfg["version"]
    mode = lib_cfg["mode"]
    if mode == "archive":
        grid = pool / "grid.h5"
        if grid.is_file():
            data = Data(ssp=grid, lines=None, pool=pool, version=version)
            return Library(data, None)
        if not data_cfg.get("ssp"):
            raise ValueError("archive requires grid.h5 or sed.settings.ssp")
        ssp = Path(data_cfg["ssp"])
        data = Data(ssp=ssp, lines=None, pool=pool, version=version)
        return Library(data, None)
    if mode == "rebuild":
        if not data_cfg.get("ssp"):
            raise ValueError("sed.settings.ssp is required")
        ssp = Path(data_cfg["ssp"])
        lines = Path(data_cfg["lines"]) if data_cfg.get("lines") else None
        if lines is None and cfg["stellar"].get("line_scale", 1.) != 0.:
            raise ValueError("rebuild with nonzero line_scale requires sed.settings.lines")
        data = Data(ssp=ssp, lines=lines, pool=None, version=version)
        rebuild = Rebuild(lib_cfg["per_type"], lib_cfg["seed"])
        return Library(data, rebuild)
    raise ValueError(f"unknown library mode: {mode}")
