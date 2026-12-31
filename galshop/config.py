"""Immutable Paper I parameters. Change individual entries with dataclasses.replace."""
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Optional

from colossus.cosmology.cosmology import Cosmology


@dataclass(frozen=True)
class Data:
    """Paths to SSP spectra, empirical line tables and the SED library."""
    ssp: Path
    lines: Optional[Path] = None
    pool: Optional[Path] = None
    version: Optional[str] = None


@dataclass(frozen=True)
class LCDM:
    """Flat cosmology. H0 in km/s/Mpc. No global Colossus state or disk cache."""
    H0: float = 70.
    Om0: float = .30
    Ob0: float = .045
    sigma8: float = .80
    ns: float = .96

    @lru_cache(None)
    def model(self):
        """Return a local Colossus cosmology for these parameters."""
        return Cosmology(name="galshop", flat=True, persistence="", **vars(self))


@dataclass(frozen=True)
class HOD:
    """iHOD pivots in log10 physical Msun, converted once from the h=0.72 fits."""
    mh1: float = 12.24266750356873
    ms0: float = 10.595335007137464
    satellite_pivot: float = 12.285335007137464
    beta: float = .33
    delta: float = .42
    gamma: float = 1.21
    sigma: float = .50
    eta: float = -.04
    B_sat: float = 8.98
    beta_sat: float = .90
    B_cut: float = .86
    beta_cut: float = .41
    alpha_sat: float = 1.
    # (lgMh_q, mu), central then satellite
    q_c: tuple = (12.392667503568731, .42)
    q_s: tuple = (12.442667503568732, .16)
    fc: float = .86
    alpha_c: float = .27
    alpha_s: float = .81
    n_nfw: int = 100000


@dataclass(frozen=True)
class Population:
    """(Intercept, slope) at physical lgMs=10.4. Shape scatter is in dex."""
    s0: tuple
    kappa: tuple
    t0: tuple
    tau: tuple
    Av: tuple
    lgZ: tuple
    shape_scatter: tuple
    Av_scatter: tuple
    Z_scatter: tuple
    rho: float
    drw_scatter: tuple = (.14, 0.)
    drw_tau: float = 2.


# Fits to SDSS modelMag at z=0.03-0.05.
RED = Population((1.5046, .9869), (.9993, .0245), (10.8712, .0244),
                 (1.2473, -.0419), (.1097, -.0052), (-.0736, .1148),
                 (.03, 0.), (.1, 0.), (.08, -.03), .1)  # Quiescent median
BLUE = Population((1.2097, .9405), (1.5131, .0040), (9.5473, .0416),
                  (1.9164, -.0820), (.7211, .3588), (-.2831, .3434),
                  (.25, 0.), (.2, 0.), (.40, 0.), .4)  # Star-forming median


@dataclass(frozen=True)
class Stellar:
    """Parameters entering the SFH/SED pool, independent of observer geometry."""
    red: Population = RED
    blue: Population = BLUE
    pivot: float = 10.4
    returned: float = .42
    sfms: tuple = (-10.086, -.33)  # model.commons.SFMS, pivot 10
    dust_index: float = -.7
    line_fwhm: float = 10.
    line_scale: float = 1.


@dataclass(frozen=True)
class Seeds:
    """Independent streams for HOD batches, type/spatial table/velocity, blue, red and noise."""
    batches: int = 20261229
    galaxy: int = 20261228
    blue: int = 20261228
    rank: int = 20261230
    noise: int = 42


@dataclass(frozen=True)
class Model:
    """Observer geometry and calibration. Stellar floors apply to satellites only."""
    name: str
    geometry: Optional[LCDM]  # omitted for standalone SFH/SED construction
    log_host_min: float
    log_sat_min: float
    box: float
    batches: int
    first_bin: int
    n_bins: int
    absolute_delta: float
    hod: HOD = HOD()
    stellar: Stellar = Stellar()
    seeds: Seeds = Seeds()
    rank: tuple = (.5, .5)
    cal_red: tuple = (-.275, .085)
    cal_blue: tuple = (-.207, -.058)
    cal_pivot: float = 10.4
    apparent_delta: float = -.10348171289556268
    observer: tuple = (0., 0., 0.)  # comoving Mpc/h
    rsd: bool = True
    calibration: bool = True

    @property
    def h(self):
        """Return simulation H0 / (100 km/s/Mpc) for HOD and stellar mass conversion."""
        if self.geometry is None:
            raise ValueError("Specify simulation cosmology.H0 and cosmology.Om0")
        return self.geometry.H0 / 100.

    draw_random_positions = False  # historical RNG streams only
