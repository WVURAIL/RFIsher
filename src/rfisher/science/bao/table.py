"""Build one forecast row per channel and write JSON and CSV tables.

Each row uses the channel's own redshift, and the JSON also records
provenance. A row gives the D_V tolerance at zeta errors (by default one),
each fitted parameter's clean error and first-order shift per unit power
("parameters"), and, where the template has the temperature normalization,
the shelf level of the tolerance at the table's coupling (residual.shelf_level).
By default each channel takes the rest of the survey's information on the
damping s_NL as a prior, as the CHIME Overview forecast shares s_NL across
its bins (damping.py); damping="local" fits s_NL on the channel alone. A
change to the cosmologies, the telescopes, the residual model, or the
quadrature requires a new table. A change of the detector's threshold words
changes the kept strength compared with the table, so it does not require a
new forecast.
"""

import copy
import csv
import json
import math
import os
import pickle
import platform
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from importlib import resources
from pathlib import Path

import numpy as np
import scipy

from ... import __version__, cosmologies, pk_cache, residual, telescopes
from ... import rfi as _rfi
from ...bands import Band
from . import damping as _damping
from . import forecast
from .results import DECLARED
from .tolerance import FITTED, check_zeta, target_tolerance, tolerance

SCHEMA = "rfisher-channel-table-v3"
TABLE = "channel_table.json"
CSV_COLUMNS = [
    "channel",
    "role",
    "low_mhz",
    "high_mhz",
    "z_center",
    "sigma_dv",
    "response_dv",
    "a_tol",
    "damping_prior_information",
]


def _survey(damping, telescope, backend, cosmology=cosmologies.DEFAULT_COSMOLOGY):
    """The survey information a damping option names, or None for a channel fitted alone."""
    if isinstance(damping, dict):
        return damping
    if damping == "local":
        return None
    if damping != "survey":
        raise ValueError(f"unknown damping {damping!r}; choose one of {_damping.MODES} or give a survey")
    given = {} if forecast.is_default_cosmology(cosmology) else {"cosmology": cosmology}  # the default goes unnamed
    if backend == forecast.DEFAULT_BACKEND:
        return _damping.default_survey_information(telescope, **given)
    return _damping.survey_information(telescope, backend, **given)


def _declaration(result: dict) -> dict:
    """The backend's declaration of what its rows are (results.DECLARED lists the keys)."""
    declared = result.get("declaration")
    missing = [k for k in DECLARED if not isinstance(declared, dict) or k not in declared]
    if missing:
        raise ValueError(
            f"the backend does not declare {missing}: a backend returns a 'declaration' with "
            f"{list(DECLARED)} (see rfisher.science.bao.results)"
        )
    if not isinstance(declared["power_units"], str) or not declared["power_units"]:
        raise ValueError("the backend must declare the units of the template amplitude (power_units)")
    return declared


def _bounded(result: dict, key: str = "a_tol") -> dict:
    """A zero response has no first-order tolerance: JSON gets a null and an explicit flag, not Infinity."""
    if result[key] == float("inf"):
        return dict(result, **{key: None})
    return result


def row(
    band: Band,
    template=residual.unit_power,
    target=None,
    telescope: str | telescopes.Telescope = telescopes.DEFAULT_TELESCOPE,
    backend=forecast.DEFAULT_BACKEND,
    damping=_damping.DEFAULT_MODE,
    cosmology: str | cosmologies.Cosmology = cosmologies.DEFAULT_COSMOLOGY,
    zeta: float = 1.0,
    coupling: float = 1.0,
) -> dict:
    """Forecast one channel and reduce it to its table row.

    backend is a name in forecast.BACKENDS or a function with the same
    signature (results.py describes it). A target other than None
    adds its tolerance to the row. damping is "survey", "local" or a
    survey_information() result. telescope and cosmology are names, files or
    objects, as build_table takes them. The tolerances are those of zeta
    errors; shelf_tolerance is the shelf level of a_tol at the coupling f_c
    (residual.shelf_level), where the row has the temperature normalization.
    """
    t0 = time.monotonic()
    survey = _survey(damping, telescope, backend, cosmology)
    if survey is not None:
        _damping.check_contains(survey, band)
    b = forecast.call(backend, band, template, telescope, cosmology)
    declared = _declaration(b)
    own = _damping.marginal_information(b["F"], b["names"])
    prior = dict(_damping.LOCAL, channel_information=own) if survey is None else _damping.channel_prior(own, survey)
    t = _bounded(tolerance(b["F"], b["names"], prior["prior_information"], zeta))
    out = {
        "channel": band.channel,
        "role": band.role,
        "low_mhz": band.low_mhz,
        "high_mhz": band.high_mhz,
        "z_min": band.z_min,
        "z_max": band.z_max,
        "z_center": b["z_center"],
        "sigma_dv": t["sigma_dv"],
        "bias_dv_per_unit_a": t["bias_dv_per_unit_a"],
        "response_dv": t["response_dv"],
        "a_tol": t["a_tol"],
        "dilations": t["dilations"],
        "parameters": t["parameters"],
        "condition": t["condition"],
        "normalization": b["normalization"],
        "damping": prior,
        "damping_prior_information": prior["prior_information"],
        "residual": {"model": residual.template_name(template), "power_units": declared["power_units"]},
        "declaration": declared,
    }
    if b["normalization"] is not None and out["a_tol"] is not None:
        x = residual.shelf_level(out["a_tol"], b["normalization"]["power_scale"], coupling)
        out.update(shelf_tolerance=x, shelf_tolerance_db=residual.decibels(x))
    if target is not None:
        out["target"] = _bounded(
            target_tolerance(b["F"], b["names"], target, damping_information=prior["prior_information"], zeta=zeta)
        )
    if out["a_tol"] is None or out.get("target", {}).get("a_tol", 0) is None:
        out["unbounded"] = True
    out["seconds"] = time.monotonic() - t0
    return out


def _git_commit(path) -> str | None:
    """HEAD of the checkout holding ``path``, marked '+dirty' if it has uncommitted changes.

    None unless that checkout tracks the package's own files: an installed package inside some other
    repository (a virtual environment in a project, say) is not that repository's HEAD.
    """
    try:

        def git(*a):
            return subprocess.run(
                ["git", "-C", str(path), *a], capture_output=True, text=True, check=True
            ).stdout.strip()

        git("ls-files", "--error-unmatch", "__init__.py")
        head = git("rev-parse", "HEAD")
        return head + ("+dirty" if git("status", "--porcelain") else "")
    except (OSError, subprocess.CalledProcessError):
        return None


def _radiofisher_source() -> dict:
    """The backend subpackage and the RadioFisher release it was taken from (its commit is RFIsher's)."""
    from .radiofisher import SOURCE

    return {"package": "rfisher.science.bao.radiofisher", "derived_from": dict(SOURCE)}


def _file_values(key: str, given) -> tuple:
    """What a telescope or cosmology takes from its file, apart from its description. A telescope's baseline tables
    are taken in order, since the first is its default selection (telescopes.baselines_used). Its retained hours are
    compared apart (_hours_recorded), since telescopes.observing may change them."""
    if key == "telescope":
        experiment = {k: v for k, v in given.experiment.items() if k != "retained_hours"}
        return experiment, tuple(given.baselines.items()), given.survey_z_edges
    return given.parameters, given.pk_table, given.fit_table


def _hours_recorded(given, read) -> bool:
    """True if a telescope's retained hours are its file's, or its description ends in them as telescopes.observing
    writes it. A table records the description under any backend, and the hours themselves only under RadioFisher."""
    hours = telescopes.retained_hours(given)
    return hours == telescopes.retained_hours(read) or given.description.endswith(telescopes.hours_note(hours))


def given_inputs(
    telescope=telescopes.DEFAULT_TELESCOPE, cosmology=cosmologies.DEFAULT_COSMOLOGY, rfi=_rfi.DEFAULT_RFI
) -> dict:
    """What a table records of a telescope, cosmology or interferer that is not one of the package's: its
    description and, when it was read from a file, the file's name and SHA-256.

    A telescope or cosmology that no longer holds the values of its file is refused (ValueError): the file changed
    after it was read, or the object did. The hash would name values the forecast did not use. A telescope's
    retained hours may differ from its file's only as telescopes.observing sets them, which records them in the
    description; nothing else of the description is compared. An interferer is not compared: its template is a
    function, and every row records its own band.
    """
    out = {}
    for key, chosen, registry, entry, load in (
        ("telescope", telescope, telescopes.TELESCOPES, telescopes.entry, telescopes.load),
        ("cosmology", cosmology, cosmologies.COSMOLOGIES, cosmologies.entry, cosmologies.load),
        ("rfi", rfi, _rfi.INTERFERERS, _rfi.entry, None),
    ):
        given = entry(chosen)
        if any(given is shipped for shipped in registry.values()):
            continue
        out[key] = {"description": given.description}
        if given.source is not None:
            file = Path(given.source)
            read = None if load is None else load(file)
            if read is not None and _file_values(key, given) != _file_values(key, read):
                raise ValueError(f"this {key} differs from {file.name}, the file it was read from: read the file again")
            if read is not None and key == "telescope" and not _hours_recorded(given, read):
                raise ValueError(
                    f"this telescope's retained hours are not those of {file.name}, the file it was read from, and "
                    "its description does not end in them: read the file again, or set other hours with "
                    "telescopes.observing"
                )
            out[key].update(file=file.name, sha256=pk_cache.file_sha256(file))
    return out


def forecast_files(telescope=telescopes.DEFAULT_TELESCOPE, cosmology=cosmologies.DEFAULT_COSMOLOGY) -> dict:
    """The two tables the forecast reads through its telescope and its cosmology, each by name and SHA-256: the
    P(k) table and the baseline density (None in single-dish mode, which reads none)."""
    density = telescopes.experiment(telescope=telescope).get("n(d)")
    return {
        "pk_table": {
            "name": Path(cosmologies.entry(cosmology).pk_table).name,
            "sha256": pk_cache.file_sha256(cosmologies.pk_table_path(cosmology)),
        },
        "baseline_density": None
        if density is None
        else {"name": Path(density).name, "sha256": pk_cache.file_sha256(density)},
    }


def provenance(
    telescope: str | telescopes.Telescope = telescopes.DEFAULT_TELESCOPE,
    radiofisher: bool = True,
    *,
    cosmology: str | cosmologies.Cosmology = cosmologies.DEFAULT_COSMOLOGY,
    rfi: str | _rfi.Interferer = _rfi.DEFAULT_RFI,
) -> dict:
    """The code and inputs of a table; the RadioFisher backend and inputs only when that backend made it.

    A telescope, cosmology or interferer given as a file or an object is recorded by given_inputs; the baseline
    table and the P(k) table the forecast read are recorded by name and SHA-256 (forecast_files).
    """
    out = {"rfisher": {"version": __version__, "commit": _git_commit(Path(__file__).parent)}}
    if radiofisher:
        out.update({"radiofisher": _radiofisher_source(), **forecast_files(telescope, cosmology)})
    out.update(given_inputs(telescope, cosmology, rfi))
    out.update(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)
    return out


def check_request(
    bands,
    telescope: str | os.PathLike | telescopes.Telescope = telescopes.DEFAULT_TELESCOPE,
    backend=forecast.DEFAULT_BACKEND,
    damping=_damping.DEFAULT_MODE,
    *,
    cosmology: str | os.PathLike | cosmologies.Cosmology = cosmologies.DEFAULT_COSMOLOGY,
):
    """Refuse an unknown telescope, cosmology or backend, a telescope or cosmology that differs from the file it
    was read from (given_inputs), or a band the forecast cannot take, before any forecast runs.

    Returns the survey information the damping option names (None for "local").
    """
    telescopes.describe(telescope)
    cosmologies.entry(cosmology)
    given_inputs(telescope, cosmology)
    if isinstance(backend, str) and backend not in forecast.BACKENDS:
        raise ValueError(f"unknown backend {backend!r}; choose one of {sorted(forecast.BACKENDS)}")
    forecast.check_backend_cosmology(backend, cosmology)
    if telescopes.entry(telescope).survey_z_edges is None and damping == "survey":
        raise ValueError(
            f"the survey damping uses a telescope's survey bins (CHIME's: the Overview bins), and "
            f"{telescopes.label(telescope)} has none; give damping='local'"
        )
    if backend == forecast.DEFAULT_BACKEND:
        expt = telescopes.experiment(telescope=telescope)
        for band in bands:
            forecast.check_band(band, expt)
    survey = _survey(damping, telescope, backend, cosmology)
    if survey is not None:
        for band in bands:
            _damping.check_contains(survey, band)
    return survey


def build_table(
    bands=None,
    workers: int | None = None,
    *,
    rfi: str | os.PathLike | _rfi.Interferer = _rfi.DEFAULT_RFI,
    template=residual.unit_power,
    target=None,
    telescope: str | os.PathLike | telescopes.Telescope = telescopes.DEFAULT_TELESCOPE,
    cosmology: str | os.PathLike | cosmologies.Cosmology = cosmologies.DEFAULT_COSMOLOGY,
    backend=forecast.DEFAULT_BACKEND,
    damping=_damping.DEFAULT_MODE,
    zeta: float = 1.0,
    coupling: float = 1.0,
) -> dict:
    """Forecast every channel (in parallel) and return the table.

    rfi is the interferer whose bands are forecast, unless ``bands`` gives them: a name in rfi.INTERFERERS, the path
    of an interferer file or an rfi.Interferer. telescope is a name in telescopes.TELESCOPES, the path of a telescope
    file or a telescopes.Telescope, and cosmology a name in cosmologies.COSMOLOGIES, the path of a cosmology file or a
    cosmologies.Cosmology. The table records each where it is not the default; one given as a file is recorded by
    the file's name and SHA-256 (given_inputs).

    damping is "survey" (the default: s_NL shared with the telescope's survey bins, CHIME's Overview bins)
    or "local" (s_NL fitted on each channel alone). zeta is the error budget of the tolerances (a_tol shifts
    the target by zeta clean errors) and coupling the fraction f_c of the interferer's power that reaches the
    map, for the shelf levels (row). The exposure is the telescope's retained hours (telescopes.observing sets
    them).

    With more than one worker, the template and the backend must be
    module-level functions, so that worker processes (whatever their start
    method: fork, spawn or forkserver) can import them by name. A backend
    name is resolved to its function here, so a backend added to
    forecast.BACKENDS at run time also reaches spawned workers. A telescope
    or cosmology file is read here, and the workers receive what it holds;
    a telescope made in Python must then be plain data, its T_sys a
    telescopes.SystemTemperature rather than a lambda.

    A table made by another backend records that backend's declaration (its
    model, units, support and quadrature) in place of RadioFisher's inputs.
    """
    rfi, telescope, cosmology = _rfi.resolve(rfi), telescopes.resolve(telescope), cosmologies.resolve(cosmology)
    interferer = _rfi.entry(rfi)
    bands = interferer.bands if bands is None else list(bands)
    if not bands:
        raise ValueError("at least one channel is required")
    if workers is not None and workers < 1:
        raise ValueError("workers must be positive")
    check_zeta(zeta)
    residual.check_coupling(coupling)
    workers = min(len(bands), workers or os.cpu_count() or 1)
    experiment = telescopes.describe(telescope)
    model = residual.template_name(template)  # before check_request, which forecasts the survey bins
    survey = check_request(bands, telescope, backend, damping, cosmology=cosmology)
    default = backend == forecast.DEFAULT_BACKEND
    fisher = forecast.BACKENDS[backend] if isinstance(backend, str) else backend
    if workers > 1:
        for what, function in (("backend", fisher), ("template", template)):
            try:
                pickle.dumps(function)
            except (pickle.PicklingError, AttributeError, TypeError) as error:
                raise ValueError(
                    f"with more than one worker the {what} must be a module-level function that "
                    f"worker processes can import ({error}); or give workers=1"
                ) from None
        try:
            pickle.dumps((telescope, cosmology))
        except (pickle.PicklingError, AttributeError, TypeError) as error:
            raise ValueError(
                "with more than one worker the telescope and the cosmology must be plain data that worker "
                f"processes can receive, T_sys a telescopes.SystemTemperature ({error}); or give workers=1"
            ) from None
    one = partial(
        row,
        template=template,
        target=target,
        telescope=telescope,
        backend=fisher,
        damping="local" if survey is None else survey,
        **({} if forecast.is_default_cosmology(cosmology) else {"cosmology": cosmology}),
        **({} if zeta == 1 else {"zeta": zeta}),
        **({} if coupling == 1 else {"coupling": coupling}),
    )
    if workers == 1:
        rows = [one(b) for b in bands]
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            rows = list(pool.map(one, bands))
    declared = rows[0].get("declaration")
    if any(r.get("declaration") != declared for r in rows):
        raise ValueError("the backend declared different models for different channels")
    given = {}
    if default:
        given.update(
            cosmology=cosmologies.label(cosmology),
            cosmology_description=cosmologies.entry(cosmology).description,
            experiment=experiment,
            baselines=telescopes.baselines_used(telescope),
            retained_hours=telescopes.retained_hours(telescope),
        )
    if rfi != _rfi.DEFAULT_RFI:
        given["rfi"] = {"name": _rfi.label(rfi), "label": interferer.label, "description": interferer.description}
    given.update(residual=model, power_units=residual.UNITS if declared is None else declared["power_units"])
    if default:
        given["strength_normalization"] = residual.NORMALIZATION if residual.unit_mean(template) else None
    given.update(
        fitted=list(FITTED),
        damping={"mode": "local"} if survey is None else {"mode": "survey", **copy.deepcopy(survey)},
        tolerance_on="D_V: ln alpha_V = 2/3 ln alpha_perp + 1/3 ln alpha_par",
        zeta=zeta,
        coupling=coupling,
    )
    if default:
        given["quadrature"] = {
            "radial_order": forecast.RADIAL_ORDER,
            "angular_order": forecast.ANGULAR_ORDER,
            "bao_derivative_step": forecast.STEP,
        }
    if declared is not None:
        given["declaration"] = declared
    table = {
        "schema": SCHEMA,
        "inputs": given,
        "provenance": provenance(telescope, radiofisher=default, cosmology=cosmology, rfi=rfi),
        "channels": rows,
    }
    if target is not None:
        table["inputs"]["target"] = target
    if telescope != telescopes.DEFAULT_TELESCOPE:
        table["inputs"]["telescope"] = telescopes.label(telescope)
    if backend != forecast.DEFAULT_BACKEND:
        name = backend if isinstance(backend, str) else f"{backend.__module__}:{backend.__qualname__}"
        table["inputs"]["backend"] = name
    return table


REQUIRED = ("channel", "low_mhz", "high_mhz", "z_center", "sigma_dv", "response_dv", "a_tol")
RECIPROCAL = 1e-12  # a_tol |R| = 1 to this relative accuracy (a_tol = 1/|R| rounds once)


def _check_tolerance(where: str, sigma, response, a_tol, zeta=1.0) -> None:
    if not (isinstance(sigma, (int, float)) and math.isfinite(sigma) and sigma > 0):
        raise ValueError(f"{where}: the clean error must be finite and positive")
    if not (isinstance(response, (int, float)) and math.isfinite(response)):
        raise ValueError(f"{where}: the response must be finite")
    if response == 0:
        if a_tol is not None:
            raise ValueError(f"{where}: a zero response has no tolerance (null)")
    elif not (
        isinstance(a_tol, (int, float))
        and math.isfinite(a_tol)
        and a_tol > 0
        and abs(a_tol * abs(response) / zeta - 1) <= RECIPROCAL
    ):
        raise ValueError(f"{where}: a_tol is not zeta/|response|")


def table_zeta(table: dict) -> float:
    """The error budget zeta of a table's tolerances (its inputs; 1 when it records none)."""
    return check_zeta((table.get("inputs") or {}).get("zeta", 1.0))


def validate_table(table: dict) -> dict:
    """Refuse a table that is not a schema-v3 table of distinct channels whose tolerances are zeta/|response|."""
    if not isinstance(table, dict) or table.get("schema") != SCHEMA:
        raise ValueError(f"not a {SCHEMA} table")
    rows = table.get("channels")
    if not isinstance(rows, list) or not rows:
        raise ValueError("the table holds no channels")
    zeta = table_zeta(table)
    seen = set()
    for r in rows:
        missing = [k for k in REQUIRED if k not in r]
        if missing:
            raise ValueError(f"a row lacks {missing}")
        where = f"channel {r['channel']}"
        if not isinstance(r["channel"], int) or r["channel"] in seen:
            raise ValueError(f"{where}: channel numbers must be distinct integers")
        seen.add(r["channel"])
        if not (math.isfinite(r["low_mhz"]) and 0 < r["low_mhz"] < r["high_mhz"] and math.isfinite(r["high_mhz"])):
            raise ValueError(f"{where}: needs finite 0 < low_mhz < high_mhz")
        _check_tolerance(where, r["sigma_dv"], r["response_dv"], r["a_tol"], zeta)
        if "target" in r:
            t = r["target"]
            _check_tolerance(f"{where} target", t["sigma"], t["response"], t["a_tol"], zeta)
    return table


def write_table(table: dict, out) -> list[Path]:
    """Write <out>/channel_table.json (strict JSON) and <out>/channel_table.csv.

    The CSV is a projection of the JSON onto CSV_COLUMNS, one line per channel: targets, the dilations, the
    damping details and the provenance are in the JSON only. A null tolerance is an empty CSV cell.
    """
    validate_table(table)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    js = out / TABLE
    js.write_text(json.dumps(table, indent=1, allow_nan=False) + "\n")
    cs = out / "channel_table.csv"
    with cs.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=CSV_COLUMNS, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in table["channels"]:
            w.writerow({k: (repr(v) if isinstance(v, float) else v) for k, v in r.items()})
    return [js, cs]


def read_table(path=None) -> dict:
    """A written table, or the one shipped with the package."""
    source = resources.files(__package__).joinpath(TABLE) if path is None else Path(path)
    table = json.loads(source.read_text(), parse_constant=_refuse_constant)
    try:
        return validate_table(table)
    except (ValueError, TypeError, KeyError) as error:
        raise ValueError(f"{source}: {error}") from None


def _refuse_constant(name):
    raise ValueError(f"the table holds {name}, which is not JSON")
