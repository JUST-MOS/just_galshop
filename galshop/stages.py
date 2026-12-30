from pathlib import Path
import yaml
import h5py

from .settings import load_config, make_model, make_filters, grouped
from .config import Data
from .pool import Library, Rebuild
from .pipeline import assignment, replay
from .photometry import observe
from .geometry import read_halos, random_catalog
from .hod import populate
from .products import write_table, read_table, align, available
from .construction import path_for, indices, ensure_library
from .construction import build_histories, build_spectra
from .log import timed, log_population


class Pipeline:
    """Lazy pipeline orchestrator for galaxy population, SFH and SED stages."""

    def __init__(self, config):
        """Load config path/dict and set workdir, library dirs and model."""
        self.cfg = load_config(config)
        self.workdir = Path(self.cfg['workdir'])
        self.sfh_dir = self.workdir / 'sfh-lib'
        self.sed_dir = (Path(self.cfg['data']['pool'])
                        if self.cfg['data'].get('pool')
                        else self.workdir / 'sed-lib')
        self.model = make_model(self.cfg, require_geometry=False)
        self._log = None

    @property
    def log(self):
        """Return logger, starting workdir log only when a stage runs."""
        if self._log is None:
            from .log import start_log
            self._log = start_log(self.workdir)
        return self._log

    def __enter__(self):
        """Enter context; return self without touching disk."""
        return self

    def __exit__(self, exc_type, exc, tb):
        """Exit context; close logger."""
        self.close()
        return False

    def close(self):
        """Close log handler if started."""
        if self._log is not None:
            for handler in self._log.handlers:
                handler.close()
            self._log = None

    def hod(self):
        """Populate halos from cfg['input']; write galaxies.h5 and return its columns."""
        inp = self.cfg['input']
        with timed(self.log, 'hod'):
            self.model = make_model(self.cfg)
            if not inp['path']:
                raise ValueError("Set input.path to a host HDF5 catalogue.")
            with h5py.File(inp['path'], 'r') as f:
                source = f[inp['group']]
                halos = read_halos(source, self.model,
                                   fields=inp['fields'],
                                   rs_unit=inp['rs_unit'],
                                   rows=slice(inp['start'], inp['stop']))
            gal = populate(halos, self.model)
            log_population(self.log, gal)
            return write_table(self.workdir / 'galaxies.h5', gal)

    def sfh(self):
        """Build SFHs into sfh_dir; return sfh_dir."""
        lib = self.cfg['library']
        if not self.cfg['data']['ssp']:
            raise ValueError("Supply sed.settings.ssp to build a library, or set assign.settings.sed_library.")
        data = Data(ssp=Path(self.cfg['data']['ssp']))
        rebuild = Rebuild(lib['per_type'], lib['seed'])
        with timed(self.log, 'sfh'):
            return build_histories(self.sfh_dir, self.model, data,
                                   rebuild, self.log)

    def sed(self):
        """Build SEDs into sed_dir; return sed_dir."""
        cfg = self.cfg
        if cfg['data'].get('pool'):
            raise RuntimeError('sed stage refuses external sed_dir')
        if not cfg['data']['ssp']:
            raise ValueError("Set sed.settings.ssp to build the library.")
        data_kw = {'ssp': Path(cfg['data']['ssp'])}
        lines = cfg['data'].get('lines')
        if lines:
            data_kw['lines'] = Path(lines)
        data = Data(**data_kw)
        if self.model.stellar.line_scale and not lines:
            raise RuntimeError('lines required with nonzero line_scale')
        rank = cfg.get('rank_filters')
        if rank is None:
            bands = None
        else:
            filters = make_filters({'filters': rank})
            names = [f.name for f in filters]
            if names != ['g', 'r']:
                raise ValueError('rank_filters requires SDSS g followed by r')
            bands = filters
        with timed(self.log, 'sed'):
            return build_spectra(self.sed_dir, self.sfh_dir, self.model,
                                 data, bands, self.log)

    def _library(self):
        """Open a complete template library with its wavelength and age grid."""
        ensure_library(self.sed_dir, self.model)
        grid = self.sed_dir / 'grid.h5'
        if not grid.is_file():
            if not self.cfg['data']['ssp']:
                raise ValueError("Missing grid.h5. Provide sed.settings.ssp for a physical-mass library without a grid.")
            grid = Path(self.cfg['data']['ssp'])
        return Library(Data(ssp=grid, pool=self.sed_dir))

    def assign(self):
        """Link galaxy IDs to mass bins and template rows. Return assignment columns."""
        with timed(self.log, 'assign'):
            library = self._library()
            gal = read_table(self.workdir / 'galaxies.h5',
                             ('gala_id', 'Ms', 'isin', 'isred', 'name', 'Mh_200m'))
            cols = assignment(gal, self.model, library)
            self.log.info("Assigned %d galaxies to %s", len(cols["gala_id"]), self.sed_dir)
            return write_table(self.workdir / 'assignment.h5', cols)

    def photometry(self):
        """Inputs: assignment.h5, galaxies.h5, cfg; output: photometry.h5 columns; units: AB mags."""
        with timed(self.log, 'photometry'):
            a = read_table(self.workdir / 'assignment.h5', ('gala_id', 'bin_index', 'pool_index'))
            gal = read_table(self.workdir / 'galaxies.h5', ('gala_id', 'z_obs'))
            g = align(gal, a['gala_id'])
            mock = dict(a, z=g['z_obs'])
            out = replay(mock, self.model, self._library(), make_filters(self.cfg),
                         chunk=self.cfg['runtime']['chunk'],
                         workers=self.cfg['runtime']['workers'], log=self.log)
            # Keep only identifiers and AB magnitude columns.
            cols = {'gala_id': a['gala_id'], **{
                k: v for k, v in out.items() if k.startswith(('m_', 'M_'))
            }}
            return write_table(self.workdir / 'photometry.h5', cols)

    def observe(self):
        """Inputs: photometry.h5, assignment.h5, galaxies.h5, cfg; output: mock.h5 extra columns; units: AB mags."""
        with timed(self.log, 'observe'):
            p = read_table(self.workdir / 'photometry.h5')
            a = read_table(self.workdir / 'assignment.h5', ('gala_id', 'gt'))
            gal = read_table(self.workdir / 'galaxies.h5', ('gala_id', 'z_obs'))
            aa = align(a, p['gala_id'])
            gg = align(gal, p['gala_id'])
            cat = dict(p, gt=aa['gt'], z=gg['z_obs'])
            out = observe(cat, make_filters(self.cfg), seed=self.model.seeds.noise,
                          **self.cfg['observation'])
            extra = {k: v for k, v in out.items() if k not in cat}
            if not extra:
                self.log.info('observe: no effects; skipping mock.h5')
                return
            cols = {'gala_id': p['gala_id'], **extra}
            return write_table(self.workdir / 'mock.h5', cols)

    def random(self):
        """Generate a random catalog and write it to random.h5, logging the row count."""
        with timed(self.log, 'random'):
            cols = random_catalog(read_table(self.workdir / 'galaxies.h5', ('z_obs',)), self.cfg['random'])
            result = write_table(self.workdir / 'random.h5', cols)
            self.log.info('random: %d rows', len(cols['z_obs']))
            return result

    def catalog(self):
        """Build and return an in-memory Catalog from workdir tables; no args, uses workdir/cfg/sed_dir paths, units unchanged."""
        import copy
        from .workflow import Catalog

        result = read_table(self.workdir / 'photometry.h5')
        ids = result['gala_id']
        for name in ('galaxies.h5', 'assignment.h5'):
            path = self.workdir / name
            result.update(align(read_table(path), ids))
        mock_path = self.workdir / 'mock.h5'
        if mock_path.exists():
            result.update(align(read_table(mock_path), ids))
        result['z'] = result['z_obs']

        config = copy.deepcopy(self.cfg)
        config['data']['pool'] = str(self.sed_dir)
        grid_path = self.sed_dir / 'grid.h5'
        if grid_path.exists():
            config['data']['ssp'] = str(grid_path)
        config['library']['mode'] = 'archive'
        config['output']['path'] = None
        return Catalog(result, config=config)

    def plan(self):
        """Yield stage names and actions based on available products."""
        items = []
        workdir = Path(self.workdir)
        hod_path = workdir / "galaxies.h5"
        items.append(("hod", "reuse" if available(hod_path) else "run"))

        if self.cfg["random"]["enabled"]:
            random_path = workdir / "random.h5"
            items.append(("random", "reuse" if available(random_path) else "run"))

        assignment_path = workdir / "assignment.h5"
        photometry_path = workdir / "photometry.h5"
        need_assignment = not available(assignment_path)
        need_photometry = not available(photometry_path)
        need_library = need_assignment or need_photometry

        if need_library:
            pool = self.cfg["data"].get("pool")
            if pool:
                items.append(("library", "external"))
            else:
                sed_dir = Path(self.sed_dir)
                sfh_dir = Path(self.sfh_dir)
                grid_path = sed_dir / "grid.h5"
                sed_missing = any(not available(path_for(sed_dir, i), bin_index=i) for i in indices(self.model))
                sed_missing = sed_missing or not available(grid_path)
                if sed_missing:
                    sfh_missing = any(not available(path_for(sfh_dir, i), bin_index=i) for i in indices(self.model))
                    items.append(("sfh", "run" if sfh_missing else "reuse"))
                    items.append(("sed", "run"))
                else:
                    items.append(("sed", "reuse"))

        items.append(("assign", "run" if need_assignment else "reuse"))
        items.append(("photometry", "run" if need_photometry else "reuse"))

        obs = self.cfg["observation"]
        if obs.get("ec") or obs.get("noise"):
            mock_path = workdir / "mock.h5"
            items.append(("observe", "reuse" if available(mock_path) else "run"))

        return iter(items)

    def status(self):
        """Return multiline pipeline status string; outputs text, no units."""
        lines = [f"{stage}: {action}" for stage, action in self.plan()]
        pool = self.cfg["data"].get("pool")
        if pool:
            try:
                ensure_library(self.sed_dir, self.model)
            except ValueError as exc:
                lines.append(f"library: missing ({exc})")
        return "\n".join(lines)

    def auto(self):
        """Save the initial full configuration and run missing stages in dependency order."""
        log = self.log
        config_path = Path(self.workdir) / "config.full.yaml"
        if not config_path.exists():
            with open(config_path, "x") as fh:
                yaml.safe_dump(grouped(self.cfg), fh, sort_keys=False)
        for stage, action in self.plan():
            if stage == "library" and action == "external":
                ensure_library(self.sed_dir, self.model)
                log.info("Using external SED library %s", self.sed_dir)
                continue
            if action == "reuse":
                log.info("Reusing %s.", stage)
                continue
            if stage == "sfh" and action == "run":
                log.warning("Building the local SFH and SED libraries. This can take time and disk space. Completed bins are reusable.")
            log.info("Running %s.", stage)
            getattr(self, stage)()
        return None
