# Part of rfisher.radiofisher, derived from RadioFisher (P. Bull and P. G. Ferreira, 2013-2014) and modified
# (see NOTICE). Licensed under the Academic Free License version 3.0 (LICENSE in this directory).
"""Instrument geometry and mode cuts shared by noise and residual models."""

import numpy as np
from numpy.typing import ArrayLike
from scipy.constants import c, kilo, mega

LIGHT_SPEED_KM_S = c / kilo   # speed of light [km/s], exact in the SI


def light_speed_km_s(cosmo: dict) -> float:
    """The speed of light of a forecast [km/s]: LIGHT_SPEED_KM_S unless ``cosmo['light_speed_km_s']`` sets
    another (the validation module sets the published code's)."""
    return cosmo.get("light_speed_km_s", LIGHT_SPEED_KM_S)


def wavelength_m(frequency_mhz: ArrayLike, light_speed: float = LIGHT_SPEED_KM_S) -> np.ndarray:
    """Wavelength in meters at the speed of light ``light_speed`` [km/s]."""
    return light_speed * kilo / (frequency_mhz * mega)


def meters_per_x(light_speed: float = LIGHT_SPEED_KM_S) -> float:
    """The baseline length [m] per unit of x = u / nu [MHz^-1], that is c / (1 MHz)."""
    return light_speed * kilo / mega


MODES = ("icyl",)   # the cylinder interferometer (the CHORD pull request adds the dish array)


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
