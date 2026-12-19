"""Adapting the tolerance to other science: closed forms for pulsar timing and FRB counts.

These are starting points, not forecasts. They carry the allowance of the BAO case to two measurements that a
noise-like residual degrades only through the system temperature, and they need no Fisher code.

The allowance. The square of the root-mean-square error is the variance plus the squared bias (Amara & Refregier
2008, Eq. 10). A bias of zeta errors raises the root-mean-square error by the fraction

    allowance(zeta) = sqrt(1 + zeta^2) - 1        (0.414 at the criterion zeta = 1)

and a zero-mean residual alone may make the error grow by the same fraction g.

The residual. A residual that is noise-like across frequency and time adds its temperature T_sys * x to the system
temperature, T_eff = T_sys (1 + x), with x the level of the BAO case (README, "Schema v3"). Both measurements below
see the residual only through T_eff: x is the rise of the effective system temperature of the measurement. For a
residual that covers only part of the band, band_rise gives that rise from the level in the affected channels.

Pulsar timing. A radiometer-limited arrival time has an uncertainty of about the pulse width divided by the S/N,
and its fractional error grows in proportion to T_rec + T_sky (Lorimer 2008, Sec. 4.1, Eq. 8). Every arrival time
scales by 1 + x, so every timing-model error does too:

    timing_growth(x) = x,    timing_tolerance(zeta) = allowance(zeta)

Assumed: the arrival times are radiometer-limited (no pulse jitter, scintillation or red noise, which do not scale
with T_sys) and the timing model is fitted by weighted least squares.

FRB counts. The detection threshold in flux density, and with it in fluence, scales with T_rec + T_sky at a fixed
S/N threshold (Lorimer 2008, Sec. 3.1.1, Eq. 3). With cumulative counts N(>F) proportional to F^alpha (alpha < 0;
alpha = -1.40 +/- 0.11 (stat.) +0.06/-0.09 (sys.) for CHIME/FRB, CHIME/FRB Collaboration 2021, abstract; -3/2 for a
non-evolving population in Euclidean space), the count falls as (1 + x)^alpha. An error that scales as N^(-1/2)
grows by

    count_growth(x, alpha) = (1 + x)^(-alpha/2) - 1,    count_tolerance(alpha, zeta) = (1 + zeta^2)^(-1/alpha) - 1

At alpha = -2 the two cases coincide. Assumed: the errors are count-limited (Poisson), each detected burst carries
the same information, the residual is noise-like and it raises no false triggers. A real-time search also sees a
residual through its false-trigger rate, which these forms leave out.

Another measurement. fisher_growth compares a measurement's own Fisher matrices without and with the residual's
noise and returns g, to be held to allowance(zeta). For a residual that biases a fit rather than adding noise,
rfisher.science.bao.tolerance.target_tolerance takes any Fisher matrix and the projection B of the residual.
"""

import math

from .bao.results import summarize_fisher
from .bao.tolerance import real_array

CHIMEFRB_CATALOG1_ALPHA = -1.40  # CHIME/FRB Collaboration (2021), abstract: cumulative fluence index of Catalog 1
EUCLIDEAN_ALPHA = -1.5  # a non-evolving population in Euclidean space
WEIGHTINGS = ("inverse_variance", "uniform")


def _level(x, label="x") -> float:
    x = float(x)
    if not math.isfinite(x) or x < 0:
        raise ValueError(f"{label} must be finite and nonnegative")
    return x


def _criterion(zeta) -> float:
    zeta = float(zeta)
    if not math.isfinite(zeta) or zeta < 0:
        raise ValueError("zeta must be finite and nonnegative")
    return zeta


def _index(alpha) -> float:
    alpha = float(alpha)
    if not math.isfinite(alpha) or alpha >= 0:
        raise ValueError("alpha is the index of N(>F) proportional to F^alpha and must be negative")
    return alpha


def _fraction(fraction) -> float:
    fraction = float(fraction)
    if not 0 < fraction <= 1:
        raise ValueError("fraction must be in (0, 1]")
    return fraction


def allowance(zeta: float = 1.0) -> float:
    """sqrt(1 + zeta^2) - 1: the growth of the root-mean-square error that a bias of zeta errors gives."""
    return math.hypot(1.0, _criterion(zeta)) - 1.0


def band_rise(x: float, fraction: float = 1.0, weighting: str = "inverse_variance") -> float:
    """The rise of the effective system temperature of a wideband measurement, from a residual in part of its band.

    x is the residual's level, T_sys * x, in the affected channels, which make up the fraction of the band. The
    source and T_sys are taken as flat across the band. The S/N of a weighted sum of channels gives

        inverse_variance  (1 + rise)^-2 = (1 - fraction) + fraction / (1 + x)^2
        uniform           (1 + rise)^2  = (1 - fraction) + fraction (1 + x)^2

    With inverse-variance weights an infinitely strong residual counts as removing its channels, and the rise never
    exceeds (1 - fraction)^(-1/2) - 1. With uniform weights it has no bound. fraction = 1 returns x for both.
    """
    x, fraction = _level(x), _fraction(fraction)
    if weighting == "inverse_variance":
        return float(((1 - fraction) + fraction / (1 + x) ** 2) ** -0.5 - 1)
    if weighting == "uniform":
        return float(math.sqrt((1 - fraction) + fraction * (1 + x) ** 2) - 1)
    raise ValueError(f"weighting must be one of {WEIGHTINGS}")


def band_tolerance(rise: float, fraction: float = 1.0, weighting: str = "inverse_variance") -> float:
    """The level x in the affected channels at which band_rise reaches rise; inf when it never does."""
    rise, fraction = _level(rise, "rise"), _fraction(fraction)
    if weighting == "inverse_variance":
        room = (1 + rise) ** -2 - (1 - fraction)
        return float(math.sqrt(fraction / room) - 1) if room > 0 else math.inf
    if weighting == "uniform":
        return float(math.sqrt(((1 + rise) ** 2 - (1 - fraction)) / fraction) - 1)
    raise ValueError(f"weighting must be one of {WEIGHTINGS}")


def timing_growth(x: float) -> float:
    """Growth of every timing-model error from a noise-like residual of level x, for radiometer-limited TOAs: x."""
    return _level(x)


def timing_tolerance(zeta: float = 1.0) -> float:
    """The level x at which timing_growth reaches allowance(zeta)."""
    return allowance(zeta)


def count_growth(x: float, alpha: float = CHIMEFRB_CATALOG1_ALPHA) -> float:
    """Growth (1 + x)^(-alpha/2) - 1 of a count-limited error, with N(>F) proportional to F^alpha."""
    return float((1 + _level(x)) ** (-_index(alpha) / 2) - 1)


def count_tolerance(alpha: float = CHIMEFRB_CATALOG1_ALPHA, zeta: float = 1.0) -> float:
    """The level x at which count_growth reaches allowance(zeta): (1 + zeta^2)^(-1/alpha) - 1."""
    return float((1 + _criterion(zeta) ** 2) ** (-1 / _index(alpha)) - 1)


def fisher_growth(F_clean, F_residual, names, weights, fitted=None) -> float:
    """Growth of the error on sum(weights[p] * p) from the residual's noise: sigma_residual / sigma_clean - 1.

    F_clean and F_residual are the measurement's Fisher matrices, in the order of names, without and with the
    residual in the noise. The parameters not in fitted (default: all) are held fixed; weights maps fitted names to
    coefficients. Hold the result to allowance(zeta).
    """
    names = list(names)
    fitted = tuple(names if fitted is None else fitted)
    unknown = set(weights) - set(fitted)
    if unknown:
        raise ValueError(f"weighted parameters {sorted(unknown)} are not fitted")
    vector = real_array([float(weights.get(p, 0.0)) for p in fitted], "weights")
    if not vector.any():
        raise ValueError("the target needs at least one nonzero weight")
    sigma = [
        float(summarize_fisher(F, names, fitted, residual=None).project(vector, ("target",)).sigma[0])
        for F in (F_clean, F_residual)
    ]
    return sigma[1] / sigma[0] - 1


__all__ = [
    "CHIMEFRB_CATALOG1_ALPHA",
    "EUCLIDEAN_ALPHA",
    "allowance",
    "band_rise",
    "band_tolerance",
    "count_growth",
    "count_tolerance",
    "fisher_growth",
    "timing_growth",
    "timing_tolerance",
]
