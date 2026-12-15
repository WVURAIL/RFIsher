"""The telescopes a forecast can observe with, and the survey settings they share.

    experiment  CHIME as in the CHIME Overview, for one retained year, on the
                inter-cylinder baselines CHIME's analyses use (the default) or on
                all baselines, as the Overview's forecast does (chime.py)

A telescope is plain data: a dict of the keys the backend reads
(radiofisher.prepare_bin: the geometry, T_sys(z), the survey band, area and
channel width, and the n(d) baseline-density file), completed by SURVEY.
TELESCOPES names each one and EXPERIMENTS holds it; another telescope is one
more module here and one more entry in both. A telescope with survey bins
lists them in SURVEY_Z_EDGES (the survey prior on the damping uses them).
"""
import copy
import math

from scipy.constants import Julian_year, hour, mega

from ..bands import NU21_MHZ
from . import chime

RETAINED_HOURS = Julian_year / hour  # one retained (Julian) year of kept data, 8766 h

# The survey settings every telescope shares
SURVEY = {
    "ttot": Julian_year * mega,  # Total integration time, one Julian year [MHz^-1]
    "nu_line": NU21_MHZ,  # Rest-frame freq. of emission line [MHz]
    "k_nl0": 0.14,  # Non-linear scale at z=0 (sets kmax)
}

BASELINES = ("inter-cylinder", "all")
DEFAULT_BASELINES = "inter-cylinder"
TELESCOPES = {"chime": "CHIME (CHIME Overview)"}
# fmt: off
EXPERIMENTS = {"chime": {**chime.CHIME, **SURVEY}}   # the telescope descriptions, before the retained hours are set
SURVEY_Z_EDGES = {"chime": chime.SURVEY_Z_EDGES}      # each telescope's survey bins, where it has them
# fmt: on
DEFAULT_TELESCOPE = "chime"


def experiment(hours: float = RETAINED_HOURS, baselines: str = DEFAULT_BASELINES,
               telescope: str = DEFAULT_TELESCOPE) -> dict:
    """The telescope, by default CHIME as in the CHIME Overview, observing for ``hours`` of retained data.

    ``baselines`` is "inter-cylinder" (the default, since CHIME's analyses drop the
    intra-cylinder pairs) or "all" (every pair of the as-built array, as the Overview's
    forecast uses). Both are tables in meters (chime.py).
    """
    if telescope not in TELESCOPES:
        raise ValueError(f"unknown telescope {telescope!r}; choose one of {sorted(TELESCOPES)}")
    if baselines not in BASELINES:
        raise ValueError(f"unknown baselines {baselines!r}; choose one of {BASELINES}")
    if not math.isfinite(hours) or hours <= 0:
        raise ValueError("retained hours must be finite and positive")
    expt = copy.deepcopy(EXPERIMENTS[telescope])
    expt["ttot"] = hours * hour * mega
    if telescope == "chime" and baselines == "inter-cylinder":
        expt["n(d)"] = str(chime.inter_file())
    return expt


def survey_z_edges(telescope: str = DEFAULT_TELESCOPE) -> tuple:
    """The redshift edges of the telescope's survey bins (SURVEY_Z_EDGES); a telescope without them is refused."""
    if telescope not in TELESCOPES:
        raise ValueError(f"unknown telescope {telescope!r}; choose one of {sorted(TELESCOPES)}")
    if telescope not in SURVEY_Z_EDGES:
        raise ValueError(f"telescope {telescope!r} has no survey bins (telescopes.SURVEY_Z_EDGES); give the bins")
    return tuple(SURVEY_Z_EDGES[telescope])


def baselines_used(telescope: str = DEFAULT_TELESCOPE, baselines: str = DEFAULT_BASELINES) -> str:
    """The baseline selection experiment() gives a telescope: only CHIME has an inter-cylinder one."""
    return baselines if telescope == "chime" else "all"


def describe(telescope: str = DEFAULT_TELESCOPE, baselines: str = DEFAULT_BASELINES) -> str:
    """The experiment as a table records it."""
    if telescope not in TELESCOPES:
        raise ValueError(f"unknown telescope {telescope!r}; choose one of {sorted(TELESCOPES)}")
    if baselines_used(telescope, baselines) == "all":
        return TELESCOPES[telescope] + ", all baselines"
    return TELESCOPES[telescope] + ", inter-cylinder baselines only"
