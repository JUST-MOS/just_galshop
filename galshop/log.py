import logging
import time
from contextlib import contextmanager
from datetime import datetime
from pathlib import Path

import numpy as np


def start_log(workdir):
    """Create workdir/logs and an exclusive timestamped log; return a private INFO Logger."""
    logs = Path(workdir) / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S_%f")
    handler = logging.FileHandler(logs / f"{stamp}.log", mode="x")
    handler.setFormatter(logging.Formatter("%(asctime)s %(levelname)s %(message)s"))
    logger = logging.Logger(f"_{stamp}", level=logging.INFO)
    logger.addHandler(handler)
    return logger


@contextmanager
def timed(log, name):
    """Log stage name start/completion to log; yield None; elapsed monotonic seconds."""
    log.info("%s start", name)
    t0 = time.monotonic()
    try:
        yield
    except Exception:
        log.exception("%s failed after %.3f s", name, time.monotonic() - t0)
        raise
    else:
        log.info("%s complete in %.3f s", name, time.monotonic() - t0)


def log_population(log, gal):
    """Log population statistics from gal to log; no return; log10(Ms [Msun/h^2])."""
    n = len(gal["gala_id"])
    central = int(np.count_nonzero(gal["name"] == b"c"))
    satellite = int(np.count_nonzero(gal["name"] == b"s"))
    red = float(np.mean(gal["isred"]))
    log_ms = np.log10(gal["Ms"])
    log.info(
        "population n=%d central=%d (%.3f) satellite=%d (%.3f) red=%.3f "
        "log10(Ms [Msun/h^2])=[%.3f, %.3f] z_obs=[%.5f, %.5f]",
        n, central, central / n, satellite, satellite / n, red,
        float(np.min(log_ms)), float(np.max(log_ms)), gal["z_obs"].min(), gal["z_obs"].max(),
    )


def log_library(log, nbins, n_per_type, nwave):
    """Log raw float64 SED storage estimate for 2 types from inputs; no return; MiB."""
    mib = nbins * n_per_type * 2 * nwave * 8 / (1024.0 ** 2)
    log.info(
        "library nbins=%d n_per_type=%d nwave=%d: estimated raw float64 SED storage="
        "%.2f MiB for 2 types; per-bin synthesis is likely time-consuming and supports resumption",
        nbins, n_per_type, nwave, mib,
    )
