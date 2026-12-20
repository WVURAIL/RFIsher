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
the published forecast with RFIsher's constants (validation.published()
gives the published inputs). On 6 MHz channels, it gives
the clean forecast that the Overview figure draws beside it; the tolerance
table computes its own clean error from each channel's Fisher matrix.

Each bin is the forecast a user makes with three choices
(forecast.band_fisher): the telescope ("chime", all baselines), the
cosmology ("planck2018") and the interferer (none: the clean forecast). It
is set up and integrated as a channel of the table is, with the segmented
quadrature at the same orders. What is the Overview's own is here: its bins
(the telescope's survey bins, telescopes.survey_z_edges), which parameters
vary per bin and which are shared, and the combination into
sigma(D_V)/D_V. Another telescope with survey bins and an "all" baseline
selection, or another cosmology, is a different name or file.
"""

import itertools
import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from ... import cosmologies, telescopes
from ...bands import RedshiftBin, channels
from . import forecast as rfisher_forecast
from .results import summarize_fisher
from .tolerance import DV_WEIGHTS

OVERVIEW_COSMOLOGY = "planck2018"  # the Overview's fiducial, so the reproduction can be checked
OVERVIEW_TELESCOPE = "chime"
OVERVIEW_BASELINES = "all"  # every baseline of the as-built array, as the Overview's forecast uses
PER_BIN = ("A", "bs8", "fs8", "aperp", "apar")
SHARED = ("s_NL",)


def overview_bins(telescope: str = OVERVIEW_TELESCOPE) -> list:
    """The telescope's survey bins (telescopes.survey_z_edges) as (z_min, z_max); for CHIME the Overview's 15."""
    return list(itertools.pairwise(telescopes.survey_z_edges(telescope)))


def channel_bins() -> list:
    return [(b.z_min, b.z_max) for b in channels()]


def bin_fisher(task):
    """The clean Fisher matrix of one bin: task = ((z_min, z_max), cosmology, telescope)."""
    (zmin, zmax), cosmology, telescope = task
    F, names, _ = rfisher_forecast.band_fisher(
        RedshiftBin(zmin, zmax), telescope=telescope, cosmology=cosmology, baselines=OVERVIEW_BASELINES, template=None
    )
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


def forecast(
    bins: list, workers: int | None = None, cosmology: str = OVERVIEW_COSMOLOGY, telescope: str = OVERVIEW_TELESCOPE
) -> dict:
    """The Overview forecast over ``bins`` (a list of (z_min, z_max)) with the named cosmology and telescope."""
    bins = list(bins)
    if not bins:
        raise ValueError("at least one redshift bin is required")
    if workers is not None and workers < 1:
        raise ValueError("workers must be positive")
    workers = min(len(bins), workers or os.cpu_count() or 1)
    tasks = [(b, cosmology, telescope) for b in bins]
    if workers == 1:
        results = [bin_fisher(task) for task in tasks]
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            results = list(pool.map(bin_fisher, tasks))
    names = results[0][1]
    if any(other != names for _, other in results):
        raise ValueError("the bins' matrices name different parameters")
    out = combine([F for F, _ in results], names)
    out["cosmology"] = cosmologies.label(cosmology)
    out["bins"] = [
        {"z_min": b.z_min, "z_max": b.z_max, "z_center": b.z_center, "nu_low_mhz": b.low_mhz, "nu_high_mhz": b.high_mhz}
        for b in (RedshiftBin(lo, hi) for lo, hi in bins)
    ]
    return out


def reference(
    workers: int | None = None, cosmology: str = OVERVIEW_COSMOLOGY, telescope: str = OVERVIEW_TELESCOPE
) -> dict:
    """Both binnings with one cosmology and telescope: the survey bins (the Overview's 15) and the 6 MHz channels."""
    bands = channels()
    dtv = forecast(channel_bins(), workers, cosmology, telescope)
    for row, b in zip(dtv["bins"], bands, strict=True):
        row["channel"] = b.channel
    return {
        "cosmology": cosmologies.label(cosmology),
        "overview_bins": forecast(overview_bins(telescope), workers, cosmology, telescope),
        "channels": dtv,
        "method": __doc__.split("\n\n")[1].replace("\n", " "),
    }
