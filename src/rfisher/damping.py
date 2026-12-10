"""The survey's information on the damping, for a channel's forecast.

The CHIME Overview forecast fits one damping scale s_NL for the whole survey,
shared by its 15 redshift bins, while A, b sigma_8, f sigma_8 and the two
dilations are fitted per bin. A channel forecast on its own (a 6 MHz slice
as a standalone survey) instead fits its own s_NL. One slice barely
constrains s_NL, so the fit of a channel can move it far, even to zero
damping, to absorb a residual. The survey's fit cannot.

The bins of a Fisher forecast are independent volumes that share only s_NL.
The information the survey holds on s_NL, with every per-bin parameter
marginalized, is then the sum over bins of each bin's marginal information,

    I_b = F_ss - F_sp F_pp^-1 F_ps,

the Schur complement of the bin's fitted block (s = s_NL, p = the per-bin
parameters). A channel fitted together with the rest of the survey gives
exactly the same estimates and errors as the channel alone with a Gaussian
prior on s_NL of information I_rest, the survey's information without the
channel. The channel lies inside the survey band, so

    I_rest = I_survey - I_channel,

which counts the volume of the channel once. The subtraction is approximate:
fitted apart, the channel and the rest of its bin would each have their own
per-bin parameters. The difference is smaller than I_channel, which is a small
fraction of I_survey, and a table records both.

The survey is the Overview's 15 bins, in the cosmology and on the baselines of
the channel forecast, so the prior differs from the Overview's forecast only
in the departures the channel forecast makes.
"""
from __future__ import annotations

from functools import lru_cache
from itertools import pairwise

import numpy as np
from radiofisher.units import NU21_MHZ

from . import forecast, inputs, residual
from .bands import Band
from .overview import OVERVIEW_Z_EDGES
from .tolerance import FITTED, with_damping_prior

DAMPING = "s_NL"
with_prior = with_damping_prior  # for scripts that build their own Fisher matrices
MODES = ("survey", "local")
DEFAULT_MODE = "survey"
SURVEY = "CHIME Overview redshift bins (CHIME Collaboration 2022, Table 2)"


def survey_bands(edges=OVERVIEW_Z_EDGES) -> list[Band]:
    """The survey's bins as bands, lowest redshift first."""
    edges = list(edges)
    if len(edges) < 2 or any(hi <= lo for lo, hi in pairwise(edges)):
        raise ValueError("survey bin edges must increase")
    return [Band(i, NU21_MHZ / (1 + hi), NU21_MHZ / (1 + lo), "survey")
            for i, (lo, hi) in enumerate(pairwise(edges))]


def marginal_information(F: np.ndarray, names, fitted=FITTED, parameter: str = DAMPING) -> float:
    """Information on ``parameter`` in the fitted block of F, with the other fitted parameters marginalized."""
    fitted = list(fitted)
    if parameter not in fitted:
        raise ValueError(f"{parameter} is not fitted")
    names = list(names)
    index = [names.index(p) for p in fitted]
    block = np.asarray(F, dtype=float)[np.ix_(index, index)]
    s = fitted.index(parameter)
    others = [i for i in range(len(fitted)) if i != s]
    Fss = block[s, s]
    Fsp = block[s, others]
    Fpp = block[np.ix_(others, others)]
    information = float(Fss - Fsp @ np.linalg.solve(Fpp, Fsp))
    if not np.isfinite(information):
        raise ValueError(f"the information on {parameter} is not finite")
    return information


def survey_information(telescope: str = inputs.DEFAULT_TELESCOPE, backend=forecast.DEFAULT_BACKEND,
                       edges=OVERVIEW_Z_EDGES) -> dict:
    """The survey's information on s_NL, from each bin's marginal information."""
    if telescope != "chime":
        raise ValueError("the survey prior uses CHIME's Overview bins; give damping='local' "
                         "or a prior information for another telescope")
    fisher = forecast.BACKENDS[backend] if isinstance(backend, str) else backend
    bins = []
    for band in survey_bands(edges):
        b = fisher(band, residual.unit_power, telescope)
        information = marginal_information(b["F"], b["names"])
        if information <= 0:
            raise ValueError(f"the survey bin z = {band.z_min:.4g} to {band.z_max:.4g} holds no positive "
                             "information on s_NL")
        bins.append({"z_min": band.z_min, "z_max": band.z_max, "low_mhz": band.low_mhz,
                     "high_mhz": band.high_mhz, "information": information})
    total = float(sum(b["information"] for b in bins))
    if total <= 0:
        raise ValueError("the survey holds no information on s_NL")
    return {"survey": SURVEY, "z_edges": list(edges), "information": total,
            "sigma": float(1 / np.sqrt(total)), "bins": bins}


@lru_cache(maxsize=4)
def default_survey_information(telescope: str = inputs.DEFAULT_TELESCOPE) -> dict:
    """survey_information() for the default backend, computed once per process."""
    return survey_information(telescope)


ROUNDOFF = 1e-9   # a rest within this fraction of the survey's information is zero


def channel_prior(channel_information: float, survey: dict) -> dict:
    """The prior a channel takes from the rest of the survey.

    A survey that is the channel itself leaves no rest: the prior is zero and
    the channel is fitted alone.
    """
    if not np.isfinite(channel_information) or channel_information < 0:
        raise ValueError("a channel's information on s_NL must be finite and nonnegative")
    rest = survey["information"] - channel_information
    if abs(rest) <= ROUNDOFF * survey["information"]:
        rest = 0.0
    if rest < 0:
        raise ValueError("the channel holds more information on s_NL than the survey: "
                         "the survey bins must contain the channel")
    return {"mode": "survey", "prior_information": float(rest), "survey_information": survey["information"],
            "channel_information": float(channel_information),
            "prior_sigma": float(1 / np.sqrt(rest)) if rest > 0 else None}


LOCAL = {"mode": "local", "prior_information": 0.0}
