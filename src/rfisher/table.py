"""Build one forecast row per channel and write JSON and CSV tables.

Each row uses the channel's own redshift, and the JSON also records
provenance. By default each channel takes the rest of the survey's
information on the damping s_NL as a prior, as the CHIME Overview forecast
shares s_NL across its bins (damping.py); damping="local" fits s_NL on the
channel alone. A change to inputs.py, the residual model, or the quadrature
requires a new table. A change of the detector's threshold words changes the
kept strength compared with the table, so it does not require a new forecast.
"""
import copy
import csv
import importlib.metadata
import json
import os
import platform
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from importlib import resources
from pathlib import Path

import numpy as np
import scipy

from . import __version__, forecast, inputs, pk_cache, residual
from . import damping as _damping
from .bands import Band, channels
from .tolerance import FITTED, target_tolerance, tolerance

SCHEMA = "rfisher-channel-table-v3"
TABLE = "channel_table.json"
CSV_COLUMNS = ["channel", "role", "low_mhz", "high_mhz", "z_center", "sigma_dv", "response_dv", "a_tol",
               "damping_prior_information"]


def _survey(damping, telescope, backend):
    """The survey information a damping option names, or None for a channel fitted alone."""
    if isinstance(damping, dict):
        return damping
    if damping == "local":
        return None
    if damping != "survey":
        raise ValueError(f"unknown damping {damping!r}; choose one of {_damping.MODES} or give a survey")
    if backend == forecast.DEFAULT_BACKEND:
        return _damping.default_survey_information(telescope)
    return _damping.survey_information(telescope, backend)


def row(band: Band, template=residual.unit_power, target=None,
        telescope: str = inputs.DEFAULT_TELESCOPE, backend=forecast.DEFAULT_BACKEND,
        damping=_damping.DEFAULT_MODE) -> dict:
    """Forecast one channel and reduce it to its table row.

    backend is a name in forecast.BACKENDS or a function with the same
    signature. A target other than None adds its tolerance to the row.
    damping is "survey", "local" or a survey_information() result.
    """
    t0 = time.monotonic()
    survey = _survey(damping, telescope, backend)
    fisher = forecast.BACKENDS[backend] if isinstance(backend, str) else backend
    b = fisher(band, template, telescope)
    own = _damping.marginal_information(b["F"], b["names"])
    prior = dict(_damping.LOCAL, channel_information=own) if survey is None else _damping.channel_prior(own, survey)
    t = tolerance(b["F"], b["names"], prior["prior_information"])
    out = {"channel": band.channel, "role": band.role, "low_mhz": band.low_mhz, "high_mhz": band.high_mhz,
           "z_min": band.z_min, "z_max": band.z_max, "z_center": b["z_center"],
           "sigma_dv": t["sigma_dv"], "bias_dv_per_unit_a": t["bias_dv_per_unit_a"],
           "response_dv": t["response_dv"], "a_tol": t["a_tol"], "dilations": t["dilations"],
           "condition": t["condition"], "normalization": b["normalization"], "damping": prior,
           "damping_prior_information": prior["prior_information"],
           "residual": {"model": residual.template_name(template), "power_units": residual.UNITS}}
    if target is not None:
        out["target"] = target_tolerance(b["F"], b["names"], target, damping_information=prior["prior_information"])
    out["seconds"] = time.monotonic() - t0
    return out


def _git_commit(path) -> str | None:
    """HEAD of the checkout holding ``path``, marked '+dirty' if it has uncommitted changes."""
    try:
        def git(*a):
            return subprocess.run(["git", "-C", str(path), *a], capture_output=True, text=True,
                                  check=True).stdout.strip()
        head = git("rev-parse", "HEAD")
        return head + ("+dirty" if git("status", "--porcelain") else "")
    except (OSError, subprocess.CalledProcessError):
        return None


def _radiofisher_source() -> dict:
    import radiofisher
    out = {"version": radiofisher.__version__}
    try:
        direct = importlib.metadata.distribution("radiofisher").read_text("direct_url.json")
        if direct:
            info = json.loads(direct)
            out.update(url=info.get("url"), commit=info.get("vcs_info", {}).get("commit_id"))
    except importlib.metadata.PackageNotFoundError:
        pass
    out.setdefault("commit", None)
    out["commit"] = out["commit"] or _git_commit(Path(radiofisher.__file__).parent)
    return out


def provenance(telescope: str = inputs.DEFAULT_TELESCOPE) -> dict:
    density = Path(inputs.experiment(telescope=telescope)["n(x)"])   # the n(x) table the forecast reads
    return {"rfisher": {"version": __version__, "commit": _git_commit(Path(__file__).parent)},
                "radiofisher": _radiofisher_source(),
                "pk_table": {"name": inputs.PK_TABLES[inputs.DEFAULT_COSMOLOGY],
                             "sha256": pk_cache.file_sha256(inputs.pk_table_path())},
                "baseline_density": {"name": density.name, "sha256": pk_cache.file_sha256(density)},
                "python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__}


def build_table(bands=None, workers: int | None = None, *, template=residual.unit_power, target=None,
                telescope: str = inputs.DEFAULT_TELESCOPE, backend=forecast.DEFAULT_BACKEND,
                damping=_damping.DEFAULT_MODE) -> dict:
    """Forecast every channel (in parallel) and return the table.

    damping is "survey" (the default: s_NL shared with CHIME's Overview bins)
    or "local" (s_NL fitted on each channel alone).

    With more than one worker, the template must be a module-level function
    so that it can be sent to the worker processes.
    """
    bands = channels() if bands is None else list(bands)
    if not bands:
        raise ValueError("at least one channel is required")
    if workers is not None and workers < 1:
        raise ValueError("workers must be positive")
    workers = min(len(bands), workers or os.cpu_count() or 1)
    # refuse an unknown telescope or backend before the workers start
    experiment = inputs.describe(telescope)
    if isinstance(backend, str) and backend not in forecast.BACKENDS:
        raise ValueError(f"unknown backend {backend!r}; choose one of {sorted(forecast.BACKENDS)}")
    survey = _survey(damping, telescope, backend)
    one = partial(row, template=template, target=target, telescope=telescope, backend=backend,
                  damping="local" if survey is None else survey)
    if workers == 1:
        rows = [one(b) for b in bands]
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            rows = list(pool.map(one, bands))
    table = {"schema": SCHEMA,
                "inputs": {"cosmology": inputs.DEFAULT_COSMOLOGY,
                           "cosmology_description": inputs.COSMOLOGY_NAMES[inputs.DEFAULT_COSMOLOGY],
                           "experiment": experiment,
                           "baselines": inputs.baselines_used(telescope),
                            "retained_hours": inputs.RETAINED_HOURS,
                            "residual": residual.template_name(template),
                            "power_units": residual.UNITS,
                            "strength_normalization": (residual.NORMALIZATION
                                                       if template is residual.unit_power else None),
                            "fitted": list(FITTED),
                            "damping": ({"mode": "local"} if survey is None else
                                        {"mode": "survey", **copy.deepcopy(survey)}),
                            "tolerance_on": "D_V: ln alpha_V = 2/3 ln alpha_perp + 1/3 ln alpha_par",
                            "quadrature": {"radial_order": forecast.RADIAL_ORDER,
                                            "angular_order": forecast.ANGULAR_ORDER,
                                            "bao_derivative_step": forecast.STEP}},
                "provenance": provenance(telescope), "channels": rows}
    if target is not None:
        table["inputs"]["target"] = target
    if telescope != inputs.DEFAULT_TELESCOPE:
        table["inputs"]["telescope"] = telescope
    if backend != forecast.DEFAULT_BACKEND:
        table["inputs"]["backend"] = backend if isinstance(backend, str) else f"{backend.__module__}:{backend.__qualname__}"
    return table


def write_table(table: dict, out) -> list[Path]:
    """Write <out>/channel_table.json and <out>/channel_table.csv."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    js = out / TABLE
    js.write_text(json.dumps(table, indent=1) + "\n")
    cs = out / "channel_table.csv"
    with cs.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=CSV_COLUMNS, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in table["channels"]:
            w.writerow({k: (repr(v) if isinstance(v, float) else v) for k, v in r.items()})
    return [js, cs]


def read_table(path=None) -> dict:
    """A written table, or the one shipped with the package."""
    source = resources.files("rfisher.data").joinpath(TABLE) if path is None else Path(path)
    table = json.loads(source.read_text())
    if table.get("schema") != SCHEMA:
        raise ValueError(f"{path} is not a {SCHEMA} table")
    return table
