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
per-bin parameters. No general bound holds (docs/SHARED_DAMPING.md gives a
counterexample); for the adopted inputs I_rest is within 1.8e-4 of a direct
forecast of the rest of the survey and a_tol within 5.1e-6 (measured with
1.0.2), and a table records both informations.

The survey is the Overview's 15 bins, in the cosmology and on the baselines of
the channel forecast, so the prior differs from the Overview's forecast only
in the departures the channel forecast makes.
"""

from __future__ import annotations

import copy
from functools import lru_cache
from itertools import pairwise

import numpy as np

from ... import cosmologies, residual, telescopes
from ...bands import NU21_MHZ, Band
from ...telescopes import chime
from . import forecast
from .tolerance import FITTED, real_matrix

DAMPING = "s_NL"
MODES = ("survey", "local")
DEFAULT_MODE = "survey"
SURVEY = "CHIME Overview redshift bins (CHIME Collaboration 2022, Table 2)"


def survey_bands(edges=chime.SURVEY_Z_EDGES) -> list[Band]:
    """The survey's bins as bands, lowest redshift first."""
    edges = list(edges)
    if (
        len(edges) < 2
        or not np.isfinite(np.asarray(edges, dtype=float)).all()
        or edges[0] < 0
        or any(hi <= lo for lo, hi in pairwise(edges))
    ):
        raise ValueError("survey bin edges must be finite, nonnegative redshifts that increase")
    return [Band(i, NU21_MHZ / (1 + hi), NU21_MHZ / (1 + lo), "survey") for i, (lo, hi) in enumerate(pairwise(edges))]


def marginal_information(F: np.ndarray, names, fitted=FITTED, parameter: str = DAMPING) -> float:
    """Information on ``parameter`` in the fitted block of F, with the other fitted parameters marginalized."""
    fitted = list(fitted)
    if parameter not in fitted:
        raise ValueError(f"{parameter} is not fitted")
    if len(set(fitted)) != len(fitted):
        raise ValueError("the fitted parameters repeat")
    names = list(names)
    missing = [p for p in fitted if p not in names]
    if missing:
        raise ValueError(f"the fitted parameters {missing} are not among the matrix names")
    index = [names.index(p) for p in fitted]
    block = real_matrix(F, names)[np.ix_(index, index)]
    s = fitted.index(parameter)
    others = [i for i in range(len(fitted)) if i != s]
    Fss = block[s, s]
    Fsp = block[s, others]
    Fpp = block[np.ix_(others, others)]
    try:  # marginalizing an indefinite block would give a meaningless information
        np.linalg.cholesky(Fpp)
    except np.linalg.LinAlgError:
        raise ValueError(f"the block of the parameters marginalized for {parameter} is not positive definite") from None
    information = float(Fss - Fsp @ np.linalg.solve(Fpp, Fsp))
    if not np.isfinite(information):
        raise ValueError(f"the information on {parameter} is not finite")
    return information


def survey_information(
    telescope: str | telescopes.Telescope = telescopes.DEFAULT_TELESCOPE,
    backend=forecast.DEFAULT_BACKEND,
    edges=None,
    *,
    cosmology: str | cosmologies.Cosmology = cosmologies.DEFAULT_COSMOLOGY,
) -> dict:
    """The survey's information on s_NL, from each bin's marginal information.

    The bins are ``edges``, by default the telescope's survey bins (telescopes.survey_z_edges), forecast with the
    telescope and the cosmology of the channels (names, files or objects, as table.build_table takes them).
    """
    if telescopes.entry(telescope).survey_z_edges is None:
        raise ValueError(
            "the survey prior uses the telescope's survey bins (CHIME's: the Overview bins), and "
            f"{telescopes.label(telescope)} has none; give damping='local' or a prior information"
        )
    edges = telescopes.survey_z_edges(telescope) if edges is None else edges
    bins = []
    for band in survey_bands(edges):
        b = forecast.call(backend, band, residual.unit_power, telescope, cosmology)
        information = marginal_information(b["F"], b["names"])
        if information <= 0:
            raise ValueError(
                f"the survey bin z = {band.z_min:.4g} to {band.z_max:.4g} holds no positive information on s_NL"
            )
        bins.append(
            {
                "z_min": band.z_min,
                "z_max": band.z_max,
                "low_mhz": band.low_mhz,
                "high_mhz": band.high_mhz,
                "information": information,
            }
        )
    total = float(sum(b["information"] for b in bins))
    if not np.isfinite(total) or total <= 0:
        raise ValueError("the survey holds no finite, positive information on s_NL")
    return {
        "survey": SURVEY,
        "z_edges": list(edges),
        "information": total,
        "sigma": float(1 / np.sqrt(total)),
        "bins": bins,
    }


@lru_cache(maxsize=4)
def _default_survey_information(telescope: str, cosmology: str = cosmologies.DEFAULT_COSMOLOGY) -> dict:
    if forecast.is_default_cosmology(cosmology):
        return survey_information(telescope)
    return survey_information(telescope, cosmology=cosmology)


def default_survey_information(
    telescope: str | telescopes.Telescope = telescopes.DEFAULT_TELESCOPE,
    *,
    cosmology: str | cosmologies.Cosmology = cosmologies.DEFAULT_COSMOLOGY,
) -> dict:
    """survey_information() for the default backend, computed once per process for a named telescope and
    cosmology; each call gets its own copy. A telescope or cosmology given as an object is computed each time."""
    if isinstance(telescope, str) and isinstance(cosmology, str):
        return copy.deepcopy(_default_survey_information(telescope, cosmology))
    return survey_information(telescope, cosmology=cosmology)


def survey_range_mhz(survey: dict) -> tuple[float, float]:
    """The frequency range of a survey_information() result, from its redshift edges."""
    if "z_edges" not in survey:
        raise ValueError("a survey gives its redshift edges (z_edges), as survey_information() does")
    edges = survey["z_edges"]
    return NU21_MHZ / (1 + edges[-1]), NU21_MHZ / (1 + edges[0])


def check_contains(survey: dict, band: Band) -> None:
    """A channel takes the rest of the survey as its prior only if the survey's bins contain its band.

    A band outside the survey, or only partly inside, holds information the survey does not; subtracting it
    would be wrong. Such a band needs damping="local" or a survey that contains it.
    """
    low, high = survey_range_mhz(survey)
    slack = 1e-9 * high
    if band.low_mhz < low - slack or band.high_mhz > high + slack:
        raise ValueError(
            f"channel {band.channel} ({band.low_mhz:g} to {band.high_mhz:g} MHz) is not inside the "
            f"survey ({low:.6g} to {high:.6g} MHz); give damping='local' or a survey that contains it"
        )


ROUNDOFF = 1e-9  # a rest within this fraction of the survey's information is zero


def channel_prior(channel_information: float, survey: dict) -> dict:
    """The prior a channel takes from the rest of the survey.

    A survey that is the channel itself leaves no rest: the prior is zero and
    the channel is fitted alone.
    """
    if not np.isfinite(channel_information) or channel_information < 0:
        raise ValueError("a channel's information on s_NL must be finite and nonnegative")
    if not np.isfinite(survey["information"]) or survey["information"] <= 0:
        raise ValueError("the survey's information on s_NL must be finite and positive")
    rest = survey["information"] - channel_information
    if abs(rest) <= ROUNDOFF * survey["information"]:
        rest = 0.0
    if rest < 0:
        raise ValueError(
            "the channel holds more information on s_NL than the survey: the survey bins must contain the channel"
        )
    return {
        "mode": "survey",
        "prior_information": float(rest),
        "survey_information": survey["information"],
        "channel_information": float(channel_information),
        "prior_sigma": float(1 / np.sqrt(rest)) if rest > 0 else None,
    }


LOCAL = {"mode": "local", "prior_information": 0.0}
