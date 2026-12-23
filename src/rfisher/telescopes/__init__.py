"""The telescopes a forecast can observe with, and the survey settings they share.

    chime  CHIME as in the CHIME Overview, on the inter-cylinder baselines CHIME's
           analyses use (the default) or on all baselines, as the Overview's
           forecast does (chime.py)
    chord  a nominal CHORD, a grid of 6 m dishes, on all baselines; no survey bins (chord.py)
    hirax  a nominal HIRAX, the planned 32 x 32 grid of 6 m dishes, on all baselines; no survey bins (hirax.py)

A telescope is a Telescope: its description, the keys the backend reads
(radiofisher.prepare_bin: the geometry, T_sys(z), the survey band, area and
channel width), its baseline-density tables by selection (the first is the
default) and, where it has them, its survey bins (the Overview reproduction
and the survey prior on the damping use them). SURVEY completes every
telescope, except where a telescope sets k_NL,0 or its retained hours for
itself (its experiment's k_nl0 and retained_hours). The shipped ones are the entries of TELESCOPES; any other is a
telescope file (load; write makes one from any telescope) or a Telescope
made in Python, its T_sys a SystemTemperature. Every function here takes a
name, the path of a telescope file or a Telescope.

A telescope file is JSON:

    description     as a table records it
    source          where the values come from (optional)
    experiment      the keys the backend reads, in its units:
                      mode            the observing mode (radiofisher.MODES): "icyl" (a cylinder
                                      interferometer), "idish" (a dish interferometer), "dish" (dishes
                                      in single-dish mode, each dish's autocorrelation) or "combined"
                                      (a dish array's cross- and autocorrelations together)
                      Ndish           receivers: the feeds of all cylinders, or the dishes
                      Nbeam           beams per receiver (the beams of a multi-beam feed on one dish)
                      Ddish           the dish diameter, or the cylinder width [m]
                      Ncyl, cyl_area  the cylinders and the illuminated area of one [m^2] (icyl only)
                      Tsys_K          the total system temperature [K]: a number, or a table
                                      {"frequency_mhz": [...], "kelvin": [...]} interpolated linearly
                                      (SystemTemperature), which must cover the band
                      survey_numax    the top of the telescope's band [MHz]
                      survey_dnutot   the width of the band [MHz]
                      dnu             the channel width [MHz]
                      Sarea           the survey area [rad^2], deg^2 times (pi / 180)^2
                    and optionally effic (aperture efficiency, 0.7 if not given), npol (polarizations,
                    2), kfg_fac (foreground-cut factor, 1), k_nl0 (the nonlinear scale at z = 0
                    [Mpc^-1], SURVEY's 0.14), retained_hours (the retained time [h], SURVEY's
                    Julian year, 8766 h) and epsilon_fg (the amplitude of the residual of foreground
                    subtraction, radiofisher.foreground_power; without it there is none)
    baselines       baseline selection -> its n(d) table in meters (baselines.py), a path relative to the
                    telescope file or absolute; the first selection is the default. Every mode but
                    "dish" needs it, and "dish" refuses it: dishes in single-dish mode have no baselines
    survey_z_edges  the survey's redshift bin edges (optional); without them a table needs damping "local"

The 21 cm line is SURVEY's for every telescope, and so are the retained
time and k_NL,0 unless the experiment gives them. observing(telescope,
hours) is the telescope with another retained time.
"""

import copy
import filecmp
import itertools
import json
import math
import os
import shutil
from pathlib import Path
from typing import NamedTuple

import numpy as np
from scipy.constants import Julian_year, hour, mega

from ..bands import NU21_MHZ
from ..science.bao import radiofisher as rf
from . import chime, chord, hirax
from .temperature import SystemTemperature

RETAINED_HOURS = Julian_year / hour  # one retained (Julian) year of kept data, 8766 h

# The survey settings every telescope shares, unless its experiment sets k_nl0 or retained_hours (OWN_SURVEY_KEYS)
SURVEY = {
    "ttot": Julian_year * mega,  # Total integration time, one Julian year [MHz^-1]
    "nu_line": NU21_MHZ,  # Rest-frame freq. of emission line [MHz]
    "k_nl0": 0.14,  # Non-linear scale at z=0 (sets kmax)
}


class Telescope(NamedTuple):
    """One telescope. The baseline tables are 'n(d)' files in meters (telescopes/baselines.py)."""

    description: str  # as a table records it
    experiment: dict  # the keys radiofisher.prepare_bin reads, without SURVEY (but k_nl0 and retained_hours if its own)
    baselines: dict  # baseline selection -> its n(d) table; the first is the default; empty in single-dish mode
    survey_z_edges: tuple | None = None  # the survey's redshift bin edges, where the telescope has them
    source: str | None = None  # the telescope file it was read from (load), if any


TELESCOPES = {
    "chime": Telescope(
        "CHIME (CHIME Overview)",
        chime.CHIME,
        {"inter-cylinder": str(chime.inter_file()), "all": chime.CHIME["n(d)"]},
        chime.SURVEY_Z_EDGES,
    ),
    "chord": Telescope("CHORD (nominal)", chord.CHORD, {"all": chord.CHORD["n(d)"]}),
    "hirax": Telescope("HIRAX (nominal, 1024 dishes)", hirax.HIRAX, {"all": hirax.HIRAX["n(d)"]}),
}
DEFAULT_TELESCOPE = "chime"

FILE_KEYS = {"description", "experiment", "baselines"}  # and, optionally, OPTIONAL_FILE_KEYS; "dish" has no baselines
OPTIONAL_FILE_KEYS = {"source", "survey_z_edges"}
EXPERIMENT_KEYS = {"mode", "Ndish", "Nbeam", "Ddish", "Tsys_K", "survey_numax", "survey_dnutot", "dnu", "Sarea"}
CYLINDER_KEYS = {"Ncyl", "cyl_area"}  # required for mode "icyl", refused for "idish"
OWN_SURVEY_KEYS = {"k_nl0", "retained_hours"}  # survey settings a telescope may set for itself
OPTIONAL_EXPERIMENT_KEYS = {"effic", "npol", "kfg_fac", "epsilon_fg"} | OWN_SURVEY_KEYS


def _number(value) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def _experiment(given) -> dict:
    """The backend's keys from a telescope file's experiment, T_sys as a SystemTemperature."""
    if not isinstance(given, dict):
        raise TypeError("experiment must be an object of the backend's keys")
    if given.get("mode") not in rf.MODES:
        raise ValueError(f"experiment mode must be one of {list(rf.MODES)}, not {given.get('mode')!r}")
    required = EXPERIMENT_KEYS | (CYLINDER_KEYS if given["mode"] == "icyl" else set())
    if missing := sorted(required - set(given)):
        raise ValueError(f"the experiment needs {missing}")
    if unknown := sorted(set(given) - required - OPTIONAL_EXPERIMENT_KEYS):
        extra = " (cylinders only)" if set(unknown) & CYLINDER_KEYS else ""
        raise ValueError(f"unknown experiment keys {unknown}{extra}")
    for key in sorted(set(given) - {"mode", "Tsys_K"}):
        if not _number(given[key]) or given[key] <= 0:
            raise ValueError(f"experiment {key} must be a finite, positive number")
    if given["survey_dnutot"] >= given["survey_numax"]:
        raise ValueError("the band, survey_numax - survey_dnutot to survey_numax, must start above 0 MHz")
    if given["dnu"] > given["survey_dnutot"]:
        raise ValueError("the channel width dnu is wider than the band survey_dnutot")
    low, high = given["survey_numax"] - given["survey_dnutot"], given["survey_numax"]
    tsys = given["Tsys_K"]
    try:
        if isinstance(tsys, dict):
            if sorted(tsys) != ["frequency_mhz", "kelvin"]:
                raise ValueError('a T_sys table is {"frequency_mhz": [...], "kelvin": [...]}')
            temperature = SystemTemperature(tuple(tsys["kelvin"]), tuple(tsys["frequency_mhz"]))
            first, last = temperature.range_mhz
            if first > low or last < high:
                raise ValueError(f"the T_sys table covers {first:g} to {last:g} MHz, not the band {low:g} to {high:g}")
        else:
            temperature = SystemTemperature(tsys)
    except (TypeError, ValueError) as error:
        raise ValueError(f"Tsys_K: {error}") from None
    out = {k: v for k, v in given.items() if k != "Tsys_K"}
    out["Tsys_tot(z)"] = temperature
    return out


def _tables(given, folder: Path) -> dict:
    """The baseline tables of a telescope file by selection, as absolute paths, each checked."""
    if not isinstance(given, dict) or not given:
        raise ValueError("baselines must name at least one table, as selection: file")
    tables = {}
    for selection, file in given.items():
        if not isinstance(file, str) or not file:
            raise ValueError(f"the baseline table of {selection!r} must be a file name")
        table = Path(file) if Path(file).is_absolute() else folder / file
        if not table.is_file():
            raise ValueError(f"the baseline table of {selection!r}, {table}, is not a file")
        try:
            rf.load_baseline_density(table)
        except ValueError as error:
            raise ValueError(f"the baseline table of {selection!r}: {error}") from None
        tables[selection] = str(table)
    return tables


def _edges(given, low: float, high: float) -> tuple:
    """The survey's redshift edges of a telescope file, inside the telescope's band."""
    if (
        not isinstance(given, list)
        or len(given) < 2
        or not all(_number(z) for z in given)
        or given[0] < 0
        or any(b <= a for a, b in itertools.pairwise(given))
    ):
        raise ValueError("survey_z_edges must be a list of at least two increasing redshifts from 0")
    top, bottom = NU21_MHZ / (1 + given[0]), NU21_MHZ / (1 + given[-1])
    slack = 1e-9 * high
    if bottom < low - slack or top > high + slack:
        raise ValueError(f"the survey bins, {bottom:.6g} to {top:.6g} MHz, leave the band, {low:g} to {high:g} MHz")
    return tuple(given)


def _telescope(given, folder: Path) -> tuple:
    """The fields of a Telescope from a telescope file's contents, its tables relative to ``folder``."""
    if not isinstance(given, dict):
        raise TypeError("a telescope file is a JSON object")
    single_dish = isinstance(given.get("experiment"), dict) and given["experiment"].get("mode") == "dish"
    if missing := sorted(FILE_KEYS - set(given) - ({"baselines"} if single_dish else set())):
        raise ValueError(f"a telescope needs {missing}")
    if unknown := sorted(set(given) - FILE_KEYS - OPTIONAL_FILE_KEYS):
        raise ValueError(f"unknown keys {unknown}")
    if single_dish and "baselines" in given:
        raise ValueError('dishes in single-dish mode ("dish") have no baselines; remove "baselines"')
    if not isinstance(given["description"], str) or not given["description"]:
        raise ValueError("description must be a nonempty string")
    experiment = _experiment(given["experiment"])
    tables = {} if experiment["mode"] == "dish" else _tables(given["baselines"], folder)
    if tables:
        experiment["n(d)"] = next(iter(tables.values()))
    high = experiment["survey_numax"]
    edges = given.get("survey_z_edges")
    edges = None if edges is None else _edges(edges, high - experiment["survey_dnutot"], high)
    return given["description"], experiment, tables, edges


def load(path: str | os.PathLike) -> Telescope:
    """The telescope of a telescope file (the module text gives the format), its baseline tables checked.

    A file that does not hold a telescope is refused with a ValueError that names it.
    """
    path = Path(path).resolve()
    try:
        given = json.loads(path.read_text())
        return Telescope(*_telescope(given, path.parent), source=str(path))
    except OSError as error:
        raise ValueError(f"{path.name}: cannot read the telescope file ({error})") from None
    except (TypeError, ValueError) as error:  # json.JSONDecodeError is a ValueError
        raise ValueError(f"{path.name}: {error}") from None


def entry(telescope: str | os.PathLike | Telescope = DEFAULT_TELESCOPE) -> Telescope:
    """The telescope: a name in TELESCOPES, else the path of a telescope file (load); a Telescope is returned as
    given. An unknown name is refused."""
    if isinstance(telescope, Telescope):
        return telescope
    if isinstance(telescope, str) and telescope in TELESCOPES:
        return TELESCOPES[telescope]
    if isinstance(telescope, (str, os.PathLike)) and Path(telescope).is_file():
        return load(telescope)
    if isinstance(telescope, os.PathLike) or (isinstance(telescope, str) and telescope.endswith(".json")):
        raise ValueError(f"no telescope file {str(telescope)!r}")
    raise ValueError(f"unknown telescope {telescope!r}; choose one of {sorted(TELESCOPES)} or give a telescope file")


def resolve(telescope: str | os.PathLike | Telescope = DEFAULT_TELESCOPE) -> str | Telescope:
    """The telescope as the forecast passes it on: a name in TELESCOPES stays a name, a Telescope stays itself
    and a telescope file is read once into its Telescope (which worker processes receive as data)."""
    if isinstance(telescope, str) and telescope in TELESCOPES:
        return telescope
    return entry(telescope)


def label(telescope: str | os.PathLike | Telescope = DEFAULT_TELESCOPE) -> str:
    """The telescope's name as a table records it: its name in TELESCOPES, its file's name, or its description."""
    if isinstance(telescope, str) and telescope in TELESCOPES:
        return telescope
    given = entry(telescope)
    shipped = [name for name, t in TELESCOPES.items() if t is given]
    if shipped:
        return shipped[0]
    return given.description if given.source is None else Path(given.source).name


def baselines_used(
    telescope: str | os.PathLike | Telescope = DEFAULT_TELESCOPE, baselines: str | None = None
) -> str | None:
    """The baseline selection: ``baselines`` if the telescope has it, its default (first) one if None. A telescope
    without baselines (single-dish mode) has None, and refuses a selection."""
    options = entry(telescope).baselines
    if not options and baselines is not None:
        raise ValueError(f"{label(telescope)!r} has no baselines (mode {entry(telescope).experiment['mode']!r})")
    if baselines is None:
        return next(iter(options), None)
    if baselines not in options:
        raise ValueError(f"unknown baselines {baselines!r} for {label(telescope)!r}; choose one of {tuple(options)}")
    return baselines


def inputs(telescope: str | os.PathLike | Telescope = DEFAULT_TELESCOPE) -> dict:
    """A copy of the telescope's keys completed by SURVEY (one Julian year), its own k_nl0 in place of SURVEY's,
    before experiment() sets the hours and the baseline table."""
    given = entry(telescope).experiment
    expt = {**{k: v for k, v in given.items() if k != "retained_hours"}, **SURVEY}
    if "k_nl0" in given:
        expt["k_nl0"] = given["k_nl0"]
    return copy.deepcopy(expt)


def retained_hours(telescope: str | os.PathLike | Telescope = DEFAULT_TELESCOPE) -> float:
    """The telescope's retained time [h]: its experiment's retained_hours, else RETAINED_HOURS (a Julian year)."""
    return entry(telescope).experiment.get("retained_hours", RETAINED_HOURS)


def hours_note(hours: float) -> str:
    """How observing() ends a description: the hours in full, as the shortest text that reads back as the same
    number (a whole number in all its digits). A table records the description under any backend, so a telescope
    that ends in its hours has them on record (table.given_inputs)."""
    exact = hours if isinstance(hours, int) else float(hours)
    return f", {repr(exact).removesuffix('.0')} retained hours"


def observing(telescope: str | os.PathLike | Telescope, hours: float) -> Telescope:
    """The telescope with ``hours`` of retained data in place of its own: its experiment's retained_hours set and
    its description ending in the hours, so that a table records them."""
    if isinstance(hours, bool) or not _number(hours) or hours <= 0:
        raise ValueError(f"retained hours must be finite and positive, not {hours!r}")
    given = entry(telescope)
    experiment = dict(given.experiment, retained_hours=hours)
    return given._replace(description=given.description + hours_note(hours), experiment=experiment)


def experiment(
    hours: float | None = None,
    baselines: str | None = None,
    telescope: str | os.PathLike | Telescope = DEFAULT_TELESCOPE,
) -> dict:
    """The telescope, by default CHIME as in the CHIME Overview, observing for ``hours`` of retained data (None:
    the telescope's own, retained_hours).

    ``baselines`` names one of the telescope's baseline tables; None is its default. CHIME's are
    "inter-cylinder" (the default, since CHIME's analyses drop the intra-cylinder pairs) and "all" (every pair of
    the as-built array, as the Overview's forecast uses), both tables in meters (chime.py).
    """
    telescope = entry(telescope)
    selection = baselines_used(telescope, baselines)
    hours = retained_hours(telescope) if hours is None else hours
    if not math.isfinite(hours) or hours <= 0:
        raise ValueError("retained hours must be finite and positive")
    expt = inputs(telescope)
    expt["ttot"] = hours * hour * mega
    if selection is not None:
        expt["n(d)"] = telescope.baselines[selection]
    return expt


def survey_z_edges(telescope: str | os.PathLike | Telescope = DEFAULT_TELESCOPE) -> tuple:
    """The redshift edges of the telescope's survey bins; a telescope without them is refused."""
    edges = entry(telescope).survey_z_edges
    if edges is None:
        raise ValueError(f"telescope {label(telescope)!r} has no survey bins (Telescope.survey_z_edges); give the bins")
    return tuple(edges)


def describe(telescope: str | os.PathLike | Telescope = DEFAULT_TELESCOPE, baselines: str | None = None) -> str:
    """The experiment as a table records it."""
    telescope = entry(telescope)
    selection = baselines_used(telescope, baselines)
    if selection is None:
        return telescope.description
    if selection == "all":
        return telescope.description + ", all baselines"
    return telescope.description + f", {selection} baselines only"


def write(telescope: str | os.PathLike | Telescope, path: str | os.PathLike) -> Path:
    """Write a telescope to the telescope file ``path`` (its folder made if need be), with a copy of each baseline
    table beside it.

    load(path) reads it back. A shipped telescope written out this way is a start for one's own. T_sys must be a
    SystemTemperature; a different file in the way of a table's copy is refused.
    """
    given = entry(telescope)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    folder = path.resolve().parent
    temperature = given.experiment.get("Tsys_tot(z)")
    if not isinstance(temperature, SystemTemperature):
        raise TypeError("only a T_sys given as a telescopes.SystemTemperature can be written to a file")
    experiment = {
        k: (v.item() if isinstance(v, np.generic) else v)
        for k, v in given.experiment.items()
        if k not in ("Tsys_tot(z)", "n(d)")
    }
    if temperature.frequency_mhz is None:
        experiment["Tsys_K"] = temperature.kelvin
    else:
        experiment["Tsys_K"] = {"frequency_mhz": list(temperature.frequency_mhz), "kelvin": list(temperature.kelvin)}
    tables = {}
    for selection, file in given.baselines.items():
        file, copied = Path(file).resolve(), folder / Path(file).name
        if copied.exists() and not filecmp.cmp(file, copied, shallow=False):
            raise ValueError(f"{copied} is in the way of the copy of the baseline table {file}")
        if copied != file:
            shutil.copyfile(file, copied)
        tables[selection] = copied.name
    out = {"description": given.description, "experiment": experiment}
    if tables:
        out["baselines"] = tables
    if given.survey_z_edges is not None:
        out["survey_z_edges"] = list(given.survey_z_edges)
    path.write_text(json.dumps(out, indent=1) + "\n")
    return path
