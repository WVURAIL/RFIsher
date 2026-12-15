"""Reproduce the CHIME Overview's clean one-year distance forecast.

Follow S. Foreman's RadioFisher forecast scripts: call RadioFisher's
fisher() without a residual in each bin. Let the BAO amplitude A,
b sigma_8, f sigma_8, and the two dilations vary separately by bin.
Share s_NL across bins and hold the remaining parameters at their
fiducial values. Then combine the dilation uncertainties into
sigma(D_V)/D_V.

This reproduction uses every baseline of the as-built array, as the
Overview forecast does. The tolerance table uses only the inter-cylinder
baselines. On the Overview's 15 redshift bins, this calculation reproduces
the published forecast with RFIsher's constants (reference_grid.published()
gives the published inputs). On 6 MHz channels, it gives
the clean forecast that the Overview figure draws beside it; the tolerance
table computes its own clean error from each channel's Fisher matrix.

Each bin is integrated with the segmented quadrature of the channel
forecast (forecast.integrate), at the same orders.
"""
import itertools
import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from . import inputs
from .bands import NU21_MHZ, channels
from .forecast import K_RANGE, STEP, integrate
from .radiofisher import baofisher
from .radiofisher.results import summarize_fisher
from .tolerance import DV_WEIGHTS

# The Overview's redshift bins (CHIME Collaboration 2022, Table 2)
OVERVIEW_Z_EDGES = (0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.04, 2.20, 2.355, 2.51)
OVERVIEW_COSMOLOGY = "planck2018"   # the Overview's fiducial, so the reproduction can be checked
PER_BIN = ("A", "bs8", "fs8", "aperp", "apar")
SHARED = ("s_NL",)


def overview_bins() -> list:
    return list(itertools.pairwise(OVERVIEW_Z_EDGES))


def channel_bins() -> list:
    return [(b.z_min, b.z_max) for b in channels()]


def prepared_bin(zmin: float, zmax: float, cosmology: str = OVERVIEW_COSMOLOGY) -> dict:
    """One Overview bin set up for the segmented quadrature: all baselines, the clean forecast."""
    cosmo = inputs.cosmology(cosmology)
    expt = inputs.experiment(baselines="all")
    c, e, vfac = baofisher.prepare_bin(zmin, zmax, cosmo, expt, inputs.background(cosmo), K_RANGE[1],
                                       bao_step=STEP)
    return {"cosmo": c, "expt": e, "Vfac": vfac, "knots": np.asarray(e["n(x)"].x)}


def bin_fisher(task):
    """RadioFisher's clean Fisher matrix for one bin ((z_min, z_max), cosmology), as the Overview computed it."""
    (zmin, zmax), name = task
    F, names = integrate(prepared_bin(zmin, zmax, name))
    return F, list(names)


def combine(matrices: list, names: list) -> dict:
    """Per-bin sigma(D_V)/D_V and sigma(f sigma_8) from the joint Fisher matrix of all bins."""
    n = len(matrices)
    if not n:
        raise ValueError("at least one redshift bin is required")
    names = list(names)
    if len(set(names)) != len(names):
        raise ValueError("the matrix names repeat")
    missing = [p for p in PER_BIN + SHARED if p not in names]
    if missing:
        raise ValueError(f"the matrix names lack {missing}")
    if any(np.shape(Fi) != (len(names), len(names)) for Fi in matrices):
        raise ValueError(f"every bin's matrix must be {len(names)} x {len(names)}, as its names")
    per = [names.index(p) for p in PER_BIN]
    shared = [names.index(p) for p in SHARED]
    size = n * len(PER_BIN) + len(SHARED)
    F = np.zeros((size, size))
    for i, Fi in enumerate(matrices):
        rows = list(range(i * len(PER_BIN), (i + 1) * len(PER_BIN))) + list(range(size - len(SHARED), size))
        F[np.ix_(rows, rows)] += Fi[np.ix_(per + shared, per + shared)]
    parameters = [f"{p}:{i}" for i in range(n) for p in PER_BIN] + list(SHARED)
    result = summarize_fisher(F, parameters, parameters)
    starts = np.arange(n) * len(PER_BIN)
    projection = np.zeros((n, size))
    projection[np.arange(n)[:, None], starts[:, None] + [PER_BIN.index("aperp"), PER_BIN.index("apar")]] = DV_WEIGHTS
    distances = result.project(projection, [f"ln_alpha_V:{i}" for i in range(n)])
    growth = starts + PER_BIN.index("fs8")
    return {"sigma_dv": distances.sigma.tolist(), "sigma_fs8": result.sigma[growth].tolist()}


def forecast(bins: list, workers: int | None = None, cosmology: str = OVERVIEW_COSMOLOGY) -> dict:
    """The Overview forecast over ``bins`` (a list of (z_min, z_max)) in the named cosmology."""
    bins = list(bins)
    if not bins:
        raise ValueError("at least one redshift bin is required")
    if workers is not None and workers < 1:
        raise ValueError("workers must be positive")
    workers = min(len(bins), workers or os.cpu_count() or 1)
    tasks = [(b, cosmology) for b in bins]
    if workers == 1:
        results = [bin_fisher(task) for task in tasks]
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            results = list(pool.map(bin_fisher, tasks))
    names = results[0][1]
    if any(other != names for _, other in results):
        raise ValueError("the bins' matrices name different parameters")
    out = combine([F for F, _ in results], names)
    out["cosmology"] = cosmology
    out["bins"] = [{"z_min": lo, "z_max": hi, "z_center": 0.5 * (lo + hi),
                    "nu_low_mhz": NU21_MHZ / (1 + hi), "nu_high_mhz": NU21_MHZ / (1 + lo)} for lo, hi in bins]
    return out


def reference(workers: int | None = None, cosmology: str = OVERVIEW_COSMOLOGY) -> dict:
    """Both binnings in one cosmology: the Overview's 15 bins and the 6 MHz channels."""
    bands = channels()
    dtv = forecast(channel_bins(), workers, cosmology)
    for row, b in zip(dtv["bins"], bands, strict=True):
        row["channel"] = b.channel
    return {"cosmology": cosmology, "overview_bins": forecast(overview_bins(), workers, cosmology),
            "channels": dtv, "method": __doc__.split("\n\n")[1].replace("\n", " ")}
