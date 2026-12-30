"""One observer, one galaxy realization and reusable photometry."""
import h5py
import yaml

from . import pipeline, photometry
from .settings import load_config, make_filters, make_model, make_library


class Catalog(dict):
    """Catalog of per-galaxy arrays with resolved config mapping."""
    def __init__(self, *args, config=None, **kwargs):
        """Attach resolved configuration to the supplied column mapping."""
        super().__init__(*args, **kwargs)
        self.config = config


def read_catalog(path):
    """Read Catalog from HDF5 path; returns Catalog with arrays and resolved YAML config."""
    with h5py.File(path, "r") as f:
        data = {k: f["galaxies"][k][()] for k in f["galaxies"].keys()}
        cfg = yaml.safe_load(f.attrs["config"])
    return Catalog(data, config=cfg)


def _write_catalog(path, cat):
    """Write Catalog arrays to new HDF5 path with resolved YAML config root attr; no return."""
    config = yaml.safe_dump(cat.config, default_flow_style=False)
    with h5py.File(path, "x") as f:
        g = f.create_group("galaxies")
        for k, v in cat.items():
            g.create_dataset(k, data=v)
        f.attrs["config"] = config


def _finish(out, bands, cfg):
    """Wrap out in photometry.observe and Catalog; optionally write; return Catalog."""
    observed = photometry.observe(out, bands, seed=cfg["seeds"]["noise"], **cfg["observation"])
    cat = Catalog(observed, config=cfg)
    if cfg["output"]["path"]:
        _write_catalog(cfg["output"]["path"], cat)
    return cat


def run(config, source=None, *, cache=None):
    """Run pipeline on config (path or dict) and optional source; return Catalog."""
    cfg = load_config(config)
    inp = cfg["input"]
    rt = cfg["runtime"]
    if source is not None:
        inp["path"] = None
    elif not inp["path"]:
        raise ValueError("Set input.path or pass source to run()")
    model = make_model(cfg)
    library = make_library(cfg)
    bands = make_filters(cfg)
    kwargs = dict(
        fields=inp["fields"],
        rs_unit=inp["rs_unit"],
        rows=slice(inp["start"], inp["stop"]),
        cache=cache,
        chunk=rt["chunk"],
        workers=rt["workers"],
    )
    if source is None:
        with h5py.File(inp["path"], "r") as f:
            out = pipeline.generate(f[inp["group"]], model, library, bands, **kwargs)
    else:
        out = pipeline.generate(source, model, library, bands, **kwargs)
    return _finish(out, bands, cfg)


_EXEMPT_SECTIONS = ("filters", "observation", "output", "calibration", "runtime", "seeds")


def reobserve(catalog, changes, *, cache=None):
    """Reobserve catalog (Catalog or path) with changes config; return new Catalog."""
    cat = catalog if isinstance(catalog, Catalog) else read_catalog(catalog)
    cfg = load_config(changes, base_config=dict(cat.config, output={"path": None}))
    for section in cat.config:
        if section not in _EXEMPT_SECTIONS:
            if cat.config[section] != cfg[section]:
                raise ValueError(f"config mismatch in section '{section}'")
    if cat.config["runtime"]["batches"] != cfg["runtime"]["batches"]:
        raise ValueError("config mismatch in runtime.batches")
    old_seeds = {k: v for k, v in cat.config["seeds"].items() if k != "noise"}
    new_seeds = {k: v for k, v in cfg["seeds"].items() if k != "noise"}
    if old_seeds != new_seeds:
        raise ValueError("config mismatch in seeds (non-noise)")
    out = {k: v for k, v in cat.items()
           if not k.startswith(("m_", "M_", "sigma_"))}
    bands = make_filters(cfg)
    model = make_model(cfg)
    library = make_library(cfg)
    out.update(pipeline.replay(
        cat, model, library, bands,
        cache=cache, chunk=cfg["runtime"]["chunk"], workers=cfg["runtime"]["workers"],
    ))
    return _finish(out, bands, cfg)
