"""The telescopes a forecast can observe with, and the survey settings they share.

    chime  CHIME as in the CHIME Overview, on the inter-cylinder baselines CHIME's
           analyses use (the default) or on all baselines, as the Overview's
           forecast does (chime.py)
    chord  a nominal CHORD, a grid of 6 m dishes, on all baselines; no survey bins (chord.py)
    hirax  a nominal HIRAX, the planned 32 x 32 grid of 6 m dishes, on all baselines; no survey bins (hirax.py)

A telescope is one entry in TELESCOPES: a Telescope with its description, the
keys the backend reads (radiofisher.prepare_bin: the geometry, T_sys(z), the
survey band, area and channel width), its baseline-density tables by selection
(the first is the default) and, where it has them, its survey bins (the
Overview reproduction and the survey prior on the damping use them). SURVEY
completes every telescope.
"""

import copy
import math
from typing import NamedTuple

from scipy.constants import Julian_year, hour, mega

from ..bands import NU21_MHZ
from . import chime, chord, hirax

RETAINED_HOURS = Julian_year / hour  # one retained (Julian) year of kept data, 8766 h

# The survey settings every telescope shares
SURVEY = {
    "ttot": Julian_year * mega,  # Total integration time, one Julian year [MHz^-1]
    "nu_line": NU21_MHZ,  # Rest-frame freq. of emission line [MHz]
    "k_nl0": 0.14,  # Non-linear scale at z=0 (sets kmax)
}


class Telescope(NamedTuple):
    """One telescope. The baseline tables are 'n(d)' files in meters (telescopes/baselines.py)."""

    description: str  # as a table records it
    experiment: dict  # the keys radiofisher.prepare_bin reads, without SURVEY
    baselines: dict  # baseline selection -> its n(d) table; the first is the default
    survey_z_edges: tuple | None = None  # the survey's redshift bin edges, where the telescope has them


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


def entry(telescope: str = DEFAULT_TELESCOPE) -> Telescope:
    """The named telescope's entry in TELESCOPES; an unknown name is refused."""
    if telescope not in TELESCOPES:
        raise ValueError(f"unknown telescope {telescope!r}; choose one of {sorted(TELESCOPES)}")
    return TELESCOPES[telescope]


def baselines_used(telescope: str = DEFAULT_TELESCOPE, baselines: str | None = None) -> str:
    """The baseline selection: ``baselines`` if the telescope has it, its default (first) one if None."""
    options = entry(telescope).baselines
    if baselines is None:
        return next(iter(options))
    if baselines not in options:
        raise ValueError(f"unknown baselines {baselines!r} for {telescope!r}; choose one of {tuple(options)}")
    return baselines


def inputs(telescope: str = DEFAULT_TELESCOPE) -> dict:
    """A copy of the telescope's keys completed by SURVEY (one Julian year), before experiment() sets the hours
    and the baseline table."""
    return copy.deepcopy({**entry(telescope).experiment, **SURVEY})


def experiment(hours: float = RETAINED_HOURS, baselines: str | None = None, telescope: str = DEFAULT_TELESCOPE) -> dict:
    """The telescope, by default CHIME as in the CHIME Overview, observing for ``hours`` of retained data.

    ``baselines`` names one of the telescope's baseline tables; None is its default. CHIME's are
    "inter-cylinder" (the default, since CHIME's analyses drop the intra-cylinder pairs) and "all" (every pair of
    the as-built array, as the Overview's forecast uses), both tables in meters (chime.py).
    """
    selection = baselines_used(telescope, baselines)
    if not math.isfinite(hours) or hours <= 0:
        raise ValueError("retained hours must be finite and positive")
    expt = inputs(telescope)
    expt["ttot"] = hours * hour * mega
    expt["n(d)"] = entry(telescope).baselines[selection]
    return expt


def survey_z_edges(telescope: str = DEFAULT_TELESCOPE) -> tuple:
    """The redshift edges of the telescope's survey bins; a telescope without them is refused."""
    edges = entry(telescope).survey_z_edges
    if edges is None:
        raise ValueError(f"telescope {telescope!r} has no survey bins (Telescope.survey_z_edges); give the bins")
    return tuple(edges)


def describe(telescope: str = DEFAULT_TELESCOPE, baselines: str | None = None) -> str:
    """The experiment as a table records it."""
    selection = baselines_used(telescope, baselines)
    if selection == "all":
        return entry(telescope).description + ", all baselines"
    return entry(telescope).description + f", {selection} baselines only"
