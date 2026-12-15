# Part of rfisher.radiofisher, derived from RadioFisher (P. Bull and P. G. Ferreira, 2013-2014) and modified
# (see NOTICE). Licensed under the Academic Free License version 3.0 (LICENSE in this directory).
"""Instrument geometry and mode cuts shared by noise and residual models."""

import numpy as np
import scipy.constants
from numpy.typing import ArrayLike

from .units import FORECAST_LIGHT_SPEED_KM_S


def wavelength_m(frequency_mhz: ArrayLike) -> np.ndarray:
    """Wavelength in meters, using the forecast's speed-of-light convention."""
    return FORECAST_LIGHT_SPEED_KM_S * scipy.constants.kilo / (frequency_mhz * scipy.constants.mega)


MODES = ("icyl",)   # the cylinder interferometer


def collecting_area_m2(expt: dict) -> float:
    """Effective collecting area per receiver, in square meters."""
    return expt.get("effic", 0.7) * expt["Ncyl"] * expt["cyl_area"] / expt["Ndish"]


def beam_width(wavelength: ArrayLike, expt: dict) -> np.ndarray:
    """Square root of the field of view in steradians.

    A cylinder sees about 90 deg x lambda/D (Bull et al. 2015).
    """
    return np.sqrt(0.5 * np.pi * wavelength / expt["Ddish"])


def mode_limits(cosmo: dict, expt: dict) -> tuple[float, float]:
    """Foreground k_parallel minimum and nonlinear |k| maximum, in Mpc^-1."""
    foreground = 2 * np.pi * expt["nu_line"] / (expt["survey_dnutot"] * cosmo["rnu"])
    foreground *= expt.get("kfg_fac", 1.0)
    # k_NL = k_NL,0 (1 + z)^(2 / (2 + n_s)), the prescription of Bull et al. (2015), Section 2.5
    nonlinear = expt["k_nl0"] * (1 + cosmo["z"]) ** (2 / (2 + cosmo["ns"]))
    return foreground, nonlinear
