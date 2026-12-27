# SPDX-License-Identifier: AFL-3.0
"""The BAO Fisher forecast of RadioFisher, the backend of RFIsher's default forecast.

Derived from RadioFisher by Phil Bull and Pedro G. Ferreira (2013-2014; Bull,
Ferreira, Patel & Santos 2015, ApJ 803, 21), with S. Foreman's system
temperature, HI density and HI bias options for the CHIME Overview forecast
(CHIME Collaboration 2022, ApJS 261, 29, Appendix A) and the HI bias table
E. Castorina computed for the PUMANoise code. Licensed under the Academic Free
License version 3.0 (LICENSE-AFL-3.0); NOTICE lists the credits and the
modifications. This file is the only AFL-3.0 code in RFIsher.

One path of RadioFisher is kept: one redshift bin, the Kaiser redshift-space
signal, the noise of a cylinder or dish interferometer, of dishes in single-dish
(autocorrelation) mode or of both modes combined (MODES), the optional residual of foreground
subtraction (foreground_power, off unless ``expt['epsilon_fg']`` is set), and the BAO-shift dilations. One
hook, ``expt['P_res']``, adds a power that is not part of the model. The
module knows no telescope and imports nothing from RFIsher.

    prepare_bin                          bin center, distances, HI signal amplitude, direct BAO derivative
    rfisher.science.bao.forecast.integrate_segments  segmented Gauss-Legendre rule over (k, mu), the standard route
      fisher_integrands(k, mu)           one row per parameter: d ln C_S / d theta * C_S / C_tot
        signal_power                     HI signal power, C_S
        noise_power                      thermal noise power, C_N (system_temperature, interferometer_response,
                                         dish_response)
        foreground_power                 residual foreground power, C_F, in C_tot when expt['epsilon_fg'] is set
        expt['P_res']                    extra row '_Pres' = dP / C_tot (enters only here)
    rfisher.science.bao.results.summarize_fisher     clean covariance and first-order bias

The residual never enters C_tot = C_S + C_N (+ C_F), so the Fisher matrix and
its uncertainties are those of a clean survey. The '_Pres' row and column hold
the first-order bias caused by the residual, and they must be removed before F
is inverted.

The last section keeps the background and the Simpson integration grid of
the published code for validation only; no forecast calls them.

Units: k in Mpc^-1, distances in Mpc, frequencies in MHz, temperatures and
the square roots of the covariances in mK.
"""

import copy
import functools
import io
import itertools
import json
import os
from collections.abc import Callable
from dataclasses import dataclass
from importlib import resources
from typing import NamedTuple

import numpy as np
import scipy.integrate
import scipy.interpolate
from numpy.typing import ArrayLike
from scipy import constants

# The public names; the last section of the module (growth_index_rate, background_evolution_splines,
# NSAMP_K, NSAMP_U, fbao_derivative, simpson_fisher, simpson_grids, integrate_fisher_elements, integrate_grid)
# is for validation only.
__all__ = [
    "A10_PER_S",
    "AUTOCORRELATION_MODES",
    "BRIGHTNESS_PREFACTOR_MK",
    "EXP_OVERFLOW_VAL",
    "FIDUCIAL_MODEL",
    "FOREGROUNDS",
    "HI_BIAS_TABLE",
    "INF_NOISE",
    "LIGHT_SPEED_KM_S",
    "MODES",
    "NSAMP_K",
    "NSAMP_U",
    "NU21_MHZ",
    "POSITIVE_INPUTS",
    "SOURCE",
    "Background",
    "DirectBAODerivative",
    "PreparedBin",
    "background",
    "background_evolution_splines",
    "beam_width",
    "brightness_prefactor_mk",
    "brightness_temperature",
    "check_flat_lcdm",
    "collecting_area_m2",
    "dish_response",
    "fbao_derivative",
    "fisher_integrands",
    "foreground_power",
    "growth_factor",
    "growth_index_rate",
    "growth_rate",
    "hi_bias",
    "hi_density",
    "hubble_ratio",
    "integrate_fisher_elements",
    "integrate_grid",
    "interferometer_response",
    "light_speed_km_s",
    "load_baseline_density",
    "load_interferom_file",
    "load_power_spectrum",
    "meters_per_x",
    "mode_limits",
    "noise_power",
    "prepare_bin",
    "signal_power",
    "simpson_fisher",
    "simpson_grids",
    "spline_pk_nobao",
    "system_temperature",
    "total_power",
    "wavelength_m",
]


# 21 cm rest frequency: the hyperfine transition of atomic hydrogen, 1420405751.768(2) Hz, measured by Hellwig
# et al. (1970), IEEE Trans. Instrum. Meas. IM-19, 200. scipy.constants has no value for it.
NU21_MHZ = 1420.405751768
# Its spontaneous emission rate [s^-1]: Gould (1994), ApJ 423, 522 (accurate to 1 ppm), as tabulated by Wiese &
# Fuhr (2009), J. Phys. Chem. Ref. Data 38, 565, Table 11 (p. 593). It includes the first-order radiative
# correction to the electron's moment and the photon's coupling to the proton's moment, which the zeroth-order
# formula behind the often-quoted 2.869e-15 (2.85e-15 in older texts) leaves out; the difference is 0.5%.
A10_PER_S = 2.8843e-15


def brightness_prefactor_mk(nu21_mhz: float = NU21_MHZ, a10_per_s: float = A10_PER_S) -> float:
    """T0 [mK] in T_b = T0 h Omega_HI (1 + z)^2 / E(z) (brightness_temperature()).

    For optically thin HI with T_s >> T_CMB, T_b = 3 h_P c^3 A10 (1 + z)^2 rho_HI / (32 pi k_B m_H nu21^2 H(z))
    (Hall, Bonvin & Challinor 2013), with rho_HI = Omega_HI 3 H0^2 / (8 pi G) and H0 = 100 h km/s/Mpc, so
    T0 = 9 h_P c^3 A10 H100 / (256 pi^2 G k_B m_H nu21^2), m_H = m_p + m_e. It is 191.06 mK.
    """
    hubble_100 = 100 * constants.kilo / (constants.parsec * constants.mega)  # 100 km/s/Mpc [s^-1]
    hydrogen_mass = constants.m_p + constants.m_e
    nu21 = nu21_mhz * constants.mega
    t0 = (
        9
        * constants.h
        * constants.c**3
        * a10_per_s
        * hubble_100
        / (256 * np.pi**2 * constants.G * constants.k * hydrogen_mass * nu21**2)
    )
    return t0 / constants.milli


BRIGHTNESS_PREFACTOR_MK = brightness_prefactor_mk()
# The BAO model's fiducials, as in S. Foreman's CHIME configuration (chime2021/experiments_CHIME.py): the
# dilations, the BAO wiggle amplitude A and the nonlinear damping scale [Mpc]
FIDUCIAL_MODEL = {"aperp": 1.0, "apar": 1.0, "A": 1.0, "sigma_nl": 7.0}
LIGHT_SPEED_KM_S = constants.c / constants.kilo  # speed of light [km/s], exact in the SI
# The original code this module is derived from (tables record it in their provenance; NOTICE lists the changes).
SOURCE = {
    "url": "https://github.com/philbull/RadioFisher",
    "commit": "fe25f969de9a700c5697168ba9e0d2645c55ed81",
}
# fmt: off
INF_NOISE = 1e200        # finite stand-in for infinite noise (masks a mode) [mK^2]
EXP_OVERFLOW_VAL = 250   # cap on exponents before np.exp() overflows
# fmt: on


################################################################################
# Inputs: baseline density and power spectrum
################################################################################


def _density_interpolant(x: np.ndarray, nx: np.ndarray, fname) -> scipy.interpolate.interp1d:
    """n(x) linear between the knots x, 1 / INF_NOISE past the ends of the table."""
    if (
        x.size < 2
        or not np.isfinite(x).all()
        or not np.isfinite(nx).all()
        or x[0] < 0
        or np.any(np.diff(x) <= 0)
        or np.any(nx < 0)
    ):
        raise ValueError(
            f"{fname}: the baseline density needs at least two finite, nonnegative, strictly "
            "increasing knots and finite, nonnegative densities"
        )
    return scipy.interpolate.interp1d(x, nx, kind="linear", bounds_error=False, fill_value=1 / INF_NOISE)


def _cut_below(density: scipy.interpolate.interp1d, shortest: float) -> scipy.interpolate.interp1d:
    """The interpolant n(x) without its part below x = ``shortest``, the dish diameter in x.

    Two dishes cannot be closer than one diameter, so RadioFisher sets n(u) to zero below u = D / lambda for
    dishes. Interpolating a binned table would otherwise spread its first baselines below that. The cut is a
    knot, so the quadrature breaks there.
    """
    x, nx = density.x, density.y
    if shortest <= x[0]:
        return density
    if shortest >= x[-1]:
        raise ValueError("the baseline-density table has no baseline longer than the dish diameter")
    keep = x > shortest
    return _density_interpolant(np.r_[shortest, x[keep]], np.r_[density(shortest), nx[keep]], "the cut table")


def load_interferom_file(fname: str | os.PathLike) -> scipy.interpolate.interp1d:
    """Load a baseline-density table in x, RadioFisher's format, and return n(x)'s linear interpolant.

    The file has the columns x = u / nu [MHz^-1] (finite, nonnegative and
    strictly increasing knots) and n(x) = n(u) nu^2 (finite and nonnegative).
    The speed of light that converted its baselines to x is fixed in the file;
    the forecast must use the same one.
    """
    x, nx = np.genfromtxt(fname).T
    return _density_interpolant(x, nx, fname)


def load_baseline_density(
    fname: str | os.PathLike, light_speed: float = LIGHT_SPEED_KM_S
) -> scipy.interpolate.interp1d:
    """Load a baseline-density table in meters and return n(x)'s linear interpolant at ``light_speed`` [km/s].

    The file has the columns d, the baseline length [m] at the bin centers
    (finite, nonnegative and strictly increasing), and n(d), the unordered
    pairs per square meter of the baseline plane (finite and nonnegative).
    With L = c / (1 MHz), x = d / L and n(x) = n(d) L^2.
    """
    d, nd = np.genfromtxt(fname).T
    length = meters_per_x(light_speed)
    return _density_interpolant(d / length, nd * length**2, fname)


def load_power_spectrum(cosmo: dict, cachefile: str | os.PathLike) -> dict:
    """Attach the smooth power spectrum and the BAO wiggle template to ``cosmo``.

    ``cachefile`` is a table of the linear matter power spectrum at z = 0, with
    columns k [Mpc^-1] and P(k) [Mpc^3] and header lines that start with '#'.
    Its k range must extend past the largest k of the forecast (prepare_bin
    checks this) and past both ends of the fit interval (spline_pk_nobao).
    """
    k_in, pk_in = np.genfromtxt(cachefile).T
    cosmo["pk_nobao"], cosmo["fbao"] = spline_pk_nobao(k_in, pk_in)
    cosmo["k_in_max"] = np.max(k_in)
    cosmo["k_in_min"] = np.min(k_in)
    return cosmo


def spline_pk_nobao(
    k_in: ArrayLike, pk_in: ArrayLike, kref: tuple[float, float] = (2.4e-2, 4.5e-1)
) -> tuple[scipy.interpolate.interp1d, scipy.interpolate.interp1d]:
    """Split the linear power spectrum into a smooth part and a BAO template.

    The broadband shape is splined in log-log space through the points below
    kref[0] and above kref[1] [Mpc^-1]. In the wiggle region, the ratio of P(k)
    to this spline still has a smooth trend, and the smooth part P_nobao(k) is
    the spline times that trend. The BAO template is
    fbao(k) = (P(k) - P_nobao(k)) / P_nobao(k).

    Returns interpolators for P_nobao(k) [Mpc^3] and fbao(k), both zero for k
    past the ends of the input table. Their ``x`` and ``y`` attributes are the
    sampled k and the fitted arrays, which a study can save and hash.

    The input must be finite, positive and strictly increasing in k, with at
    least two samples at or below kref[0] and two at or above kref[1], and the
    fitted P_nobao must be positive at every sample. A table that stops inside
    the fit interval is refused: the broadband spline would extrapolate through
    the wiggle region.

    The trend step differentiates the ratio twice and fits a smoothing spline
    to the result, which amplifies roundoff. Fits of the same table on
    different numerical builds (NumPy version, CPU dispatch) can differ in
    fbao by about 1e-5, which moves a weak signed residual response at the
    fifth significant digit. A result quoted to that precision should be
    reproduced from saved arrays rather than refitted.
    """
    k_in, pk_in = np.asarray(k_in), np.asarray(pk_in)
    if (
        k_in.ndim != 1
        or pk_in.shape != k_in.shape
        or np.iscomplexobj(k_in)
        or np.iscomplexobj(pk_in)
        or not np.isfinite(k_in).all()
        or not np.isfinite(pk_in).all()
        or np.any(k_in <= 0)
        or np.any(pk_in <= 0)
        or np.any(np.diff(k_in) <= 0)
    ):
        raise ValueError("the power spectrum needs finite, positive P at finite, positive, strictly increasing k")
    if np.count_nonzero(k_in <= kref[0]) < 2 or np.count_nonzero(k_in >= kref[1]) < 2:
        raise ValueError(
            f"the power spectrum needs at least two samples at or below k = {kref[0]:g} and two at "
            f"or above k = {kref[1]:g} Mpc^-1 to fit the smooth spectrum"
        )
    # The broadband shape is splined in log-log space through the points off
    # the wiggle region.
    outside = (k_in <= kref[0]) | (k_in >= kref[1])
    log_broadband = scipy.interpolate.UnivariateSpline(np.log(k_in[outside]), np.log(pk_in[outside]), k=3, s=0)

    def broadband(x):
        return np.exp(log_broadband(np.log(x)))

    # Dividing P(k) by the broadband spline leaves the wiggles. This ratio is
    # splined, and its second derivative is splined again with smoothing
    # parameter s = 1.
    fwiggle = scipy.interpolate.UnivariateSpline(k_in, pk_in / broadband(k_in), k=3, s=0)
    second_derivative = fwiggle.derivative(2)(k_in)
    curvature = scipy.interpolate.UnivariateSpline(k_in, second_derivative, k=3, s=1.0)

    # The zeros of the second derivative locate the extrema of the gradient. A
    # spline through the ratio at these zeros and at kref[1] estimates the
    # smooth trend left in the wiggle region.
    wzeros = curvature.roots()
    wzeros = wzeros[(wzeros >= kref[0]) & (wzeros <= kref[1])]
    wzeros = np.concatenate((wzeros, [kref[1]]))
    wtrend = scipy.interpolate.UnivariateSpline(wzeros, fwiggle(wzeros), k=3, s=0)

    # In the wiggle region, the smooth "no-bao" spectrum is the broadband spline
    # multiplied by the trend. The template fbao is the fractional residual.
    inside = (k_in > kref[0]) & (k_in < kref[1])
    pk_nobao = broadband(k_in)
    pk_nobao[inside] *= wtrend(k_in[inside])
    if not np.isfinite(pk_nobao).all() or np.any(pk_nobao <= 0):
        raise ValueError("the fitted smooth power spectrum is not positive and finite over the table")
    fbao = (pk_in - pk_nobao) / pk_nobao

    # Construct interpolating functions
    pk_nobao_interp = scipy.interpolate.interp1d(k_in, pk_nobao, kind="linear", bounds_error=False, fill_value=0.0)
    fbao_interp = scipy.interpolate.interp1d(k_in, fbao, kind="linear", bounds_error=False, fill_value=0.0)
    return pk_nobao_interp, fbao_interp


################################################################################
# Background cosmology
################################################################################


def check_flat_lcdm(cosmo: dict) -> None:
    """Refuse a cosmology that is not flat LambdaCDM: the background and T_b have no curvature or w0-wa terms."""
    if float(cosmo.get("w0", -1.0)) != -1.0 or float(cosmo.get("wa", 0.0)) != 0.0:
        raise ValueError("the background is for a cosmological constant (w0 = -1, wa = 0)")
    if abs(1 - cosmo["omega_M_0"] - cosmo["omega_lambda_0"]) > 1e-12:
        raise ValueError("the background is for a flat universe (omega_M_0 + omega_lambda_0 = 1)")


def hubble_ratio(cosmo: dict, z: ArrayLike) -> np.ndarray:
    """Dimensionless Hubble rate E(z) = H(z) / H0 of flat LambdaCDM: matter and Lambda only.

    Radiation is left out, as in RadioFisher and the CHIME Overview forecast. With Omega_r h^2 = 4.18e-5
    (photons at T_CMB = 2.7255 K, Fixsen 2009, plus N_eff = 3.046 massless neutrinos, Omega_r = Omega_gamma
    (1 + 0.2271 N_eff), Komatsu et al. 2011, ApJS 192, 18), E(z) would be higher by about 1.9e-4 at 800 MHz and
    5.0e-4 at 400 MHz (tests/test_background.py).
    """
    a = 1 / (1 + z)
    return np.sqrt(cosmo["omega_M_0"] * a ** (-3) + cosmo["omega_lambda_0"])


class Background(NamedTuple):
    """The background as functions of redshift, as background() and background_evolution_splines return it.

    It unpacks as the tuple (H, r, D, f) that prepare_bin takes.
    """

    # fmt: off
    hubble: Callable[[ArrayLike], np.ndarray]          # H(z) [km/s/Mpc]
    distance: Callable[[ArrayLike], np.ndarray]        # comoving (transverse) distance r(z) [Mpc]
    growth_factor: Callable[[ArrayLike], np.ndarray]   # linear growth factor D(z), D(0) = 1
    growth_rate: Callable[[ArrayLike], np.ndarray]     # linear growth rate f(z)
    # fmt: on


def _hubble_rate(cosmo: dict, z: ArrayLike) -> np.ndarray:
    """H(z) = 100 h E(z) [km/s/Mpc]."""
    return 100 * cosmo["h"] * hubble_ratio(cosmo, z)


def _comoving_distance(cosmo: dict, z: ArrayLike) -> np.ndarray:
    """r(z) = (c / H0) times the integral of dz' / E(z') from 0 to z [Mpc], by adaptive Gauss-Kronrod quadrature
    (scipy.integrate.quad) to a relative error of 1e-13."""

    def integral(z_one: float) -> float:
        return scipy.integrate.quad(lambda x: 1 / hubble_ratio(cosmo, x), 0, z_one, epsabs=0, epsrel=1e-13)[0]

    hubble_distance = light_speed_km_s(cosmo) / (100 * cosmo["h"])
    return hubble_distance * np.vectorize(integral, otypes=[float])(z)


def _growth_integral(cosmo: dict, a: float) -> float:
    """I(a) = integral from 0 to a of da' / (a' E(a'))^3, by adaptive Gauss-Kronrod quadrature
    (scipy.integrate.quad) to a relative error of 1e-13."""
    om, ol = cosmo["omega_M_0"], cosmo["omega_lambda_0"]
    # 1 / (a E)^3 = (a / (om + ol a^3))^(3/2), finite at a = 0
    return scipy.integrate.quad(lambda x: (x / (om + ol * x**3)) ** 1.5, 0, a, epsabs=0, epsrel=1e-13)[0]


def _growing_mode(cosmo: dict, z: float) -> float:
    """D(a) = (5/2) Omega_m E(a) I(a), the growing mode normalized to D = a in matter domination."""
    a = 1 / (1 + z)
    return (
        2.5
        * cosmo["omega_M_0"]
        * np.sqrt(cosmo["omega_M_0"] * a**-3 + cosmo["omega_lambda_0"])
        * _growth_integral(cosmo, a)
    )


def growth_factor(cosmo: dict, z: ArrayLike) -> np.ndarray:
    """Linear growth factor D(z) of flat LambdaCDM, normalized to D(0) = 1.

    The growing mode of pressureless matter with a cosmological constant is exact in integral form (Heath 1977,
    MNRAS 179, 351; Hamilton 2001, MNRAS 322, 419):

        D(a) = (5/2) Omega_m E(a) integral from 0 to a of da' / (a' E(a'))^3,

    with E(a) = H / H0 = sqrt(Omega_m a^-3 + Omega_Lambda). The integral is evaluated by quadrature
    (_growth_integral).
    """
    present = _growing_mode(cosmo, 0.0)
    return np.vectorize(lambda z_one: _growing_mode(cosmo, z_one) / present, otypes=[float])(z)


def growth_rate(cosmo: dict, z: ArrayLike) -> np.ndarray:
    """Linear growth rate f(z) = d ln D / d ln a of flat LambdaCDM (dimensionless).

    The derivative of the integral form of growth_factor (Heath 1977; Hamilton 2001):

        f(a) = -(3/2) Omega_m / (Omega_m + Omega_Lambda a^3) + a^(5/2) / ((Omega_m + Omega_Lambda a^3)^(3/2) I(a)),

    where the first term is d ln E / d ln a and I(a) is the integral of growth_factor. It is 1 in matter
    domination.
    """
    om, ol = cosmo["omega_M_0"], cosmo["omega_lambda_0"]

    def rate(z_one: float) -> float:
        a = 1 / (1 + z_one)
        matter = om + ol * a**3
        return -1.5 * om / matter + a**2.5 / (matter**1.5 * _growth_integral(cosmo, a))

    return np.vectorize(rate, otypes=[float])(z)


def background(cosmo: dict) -> Background:
    """The forecast's background as functions of redshift: (H, r, D, f) as a Background.

    H(z) [km/s/Mpc] is the closed form 100 h E(z) (hubble_ratio), and the comoving distance r(z) [Mpc] is the
    integral of c / H by quadrature. The growth factor D(z), with D(0) = 1, and the growth rate f(z) are the
    exact linear growth of flat LambdaCDM (growth_factor, growth_rate). The speed of light is
    light_speed_km_s(cosmo). The cosmology must be flat LambdaCDM (check_flat_lcdm). The background holds matter
    and Lambda only: radiation is left out, as in RadioFisher and the CHIME Overview forecast, which leaves E(z)
    low by about 1.9e-4 at 800 MHz and 5.0e-4 at 400 MHz (hubble_ratio).
    """
    check_flat_lcdm(cosmo)
    return Background(
        functools.partial(_hubble_rate, cosmo),
        functools.partial(_comoving_distance, cosmo),
        functools.partial(growth_factor, cosmo),
        functools.partial(growth_rate, cosmo),
    )


################################################################################
# The HI signal: density, bias and brightness temperature
################################################################################


# The HI inputs: hydrogen.json names the sources and holds the density fit; the bias table is its own file
_DATA = resources.files(__package__)
HYDROGEN = json.loads(_DATA.joinpath("hydrogen.json").read_text())
HI_BIAS_TABLE = scipy.interpolate.interp1d(
    *np.loadtxt(
        io.StringIO(_DATA.joinpath(HYDROGEN["bias"]["table"]).read_text()), delimiter=",", skiprows=1, unpack=True
    )
)


def hi_density(z: ArrayLike) -> np.ndarray:
    """HI density parameter Omega_HI(z) = amplitude (1 + z)^exponent, the fit of Crighton et al. (2015)."""
    fit = HYDROGEN["density"]
    return fit["amplitude"] * (1 + z) ** fit["exponent"]


def hi_bias(z: ArrayLike) -> np.ndarray:
    """HI bias b_HI(z) of Castorina & Villaescusa-Navarro (2017), interpolated in the table of hi_bias.csv."""
    return HI_BIAS_TABLE(z)


def brightness_temperature(z: ArrayLike, cosmo: dict) -> np.ndarray:
    """Mean HI brightness temperature T_b(z) [mK] (Hall, Bonvin & Challinor 2013).

    The prefactor is BRIGHTNESS_PREFACTOR_MK unless ``cosmo['brightness_prefactor_mK']`` sets another (the
    validation module sets the published code's). The cosmology must be flat LambdaCDM (check_flat_lcdm).
    """
    check_flat_lcdm(cosmo)
    omega_hi = hi_density(z)
    # E(z) of hubble_ratio(), written in powers of (1 + z): it can differ from hubble_ratio() in the last bit
    e_z = np.sqrt(cosmo["omega_M_0"] * (1 + z) ** 3 + cosmo["omega_lambda_0"])
    prefactor = cosmo.get("brightness_prefactor_mK", BRIGHTNESS_PREFACTOR_MK)
    return prefactor * cosmo["h"] * omega_hi * (1 + z) ** 2 / e_z


################################################################################
# Instrument: geometry, mode cuts and system temperature
################################################################################


def light_speed_km_s(cosmo: dict) -> float:
    """The speed of light of a forecast [km/s]: LIGHT_SPEED_KM_S unless ``cosmo['light_speed_km_s']`` sets
    another (the validation module sets the published code's)."""
    return cosmo.get("light_speed_km_s", LIGHT_SPEED_KM_S)


def wavelength_m(frequency_mhz: ArrayLike, light_speed: float = LIGHT_SPEED_KM_S) -> np.ndarray:
    """Wavelength in meters at the speed of light ``light_speed`` [km/s]."""
    return light_speed * constants.kilo / (frequency_mhz * constants.mega)


def meters_per_x(light_speed: float = LIGHT_SPEED_KM_S) -> float:
    """The baseline length [m] per unit of x = u / nu [MHz^-1], that is c / (1 MHz)."""
    return light_speed * constants.kilo / constants.mega


# The observing modes of the backend (expt['mode']), under RadioFisher's names. RadioFisher itself leaves
# 'combined' unimplemented; the backend implements it:
#   icyl      cylinder interferometer: the cross-correlations of the feeds of all cylinders
#   idish     dish interferometer: the cross-correlations of the dishes
#   dish      single-dish mode: each dish's autocorrelation, Ndish dishes with Nbeam beams each
#   combined  a dish array's cross- and autocorrelations together, the inverse noise powers of idish and dish added
MODES = ("icyl", "idish", "dish", "combined")
AUTOCORRELATION_MODES = ("dish", "combined")  # the modes that keep each dish's own signal; "dish" has no baselines


def collecting_area_m2(expt: dict) -> float:
    """Effective collecting area per receiver, in square meters: a share of the cylinders, or one dish."""
    if expt["mode"] == "icyl":
        return expt.get("effic", 0.7) * expt["Ncyl"] * expt["cyl_area"] / expt["Ndish"]
    return expt.get("effic", 0.7) * 0.25 * np.pi * expt["Ddish"] ** 2


def beam_width(wavelength: ArrayLike, expt: dict) -> np.ndarray:
    """Square root of the field of view in steradians.

    A cylinder sees about 90 deg x lambda/D, and a dish about (lambda/D)^2 (Bull et al. 2015); a dish's
    lambda/D is also the FWHM of its beam (dish_response).
    """
    if expt["mode"] == "icyl":
        return np.sqrt(0.5 * np.pi * wavelength / expt["Ddish"])
    return wavelength / expt["Ddish"]


def mode_limits(cosmo: dict, expt: dict) -> tuple[float, float]:
    """Foreground k_parallel minimum and nonlinear |k| maximum, in Mpc^-1."""
    foreground = 2 * np.pi * expt["nu_line"] / (expt["survey_dnutot"] * cosmo["rnu"])
    foreground *= expt.get("kfg_fac", 1.0)
    # k_NL = k_NL,0 (1 + z)^(2 / (2 + n_s)), the prescription of Bull et al. (2015), Section 2.5
    nonlinear = expt["k_nl0"] * (1 + cosmo["z"]) ** (2 / (2 + cosmo["ns"]))
    return foreground, nonlinear


def system_temperature(z: ArrayLike, expt: dict) -> np.ndarray:
    """Total system temperature T_sys(z) [mK], from ``expt['Tsys_tot(z)']``."""
    return expt["Tsys_tot(z)"](z)


################################################################################
# Signal and noise covariances
################################################################################


def interferometer_response(q: ArrayLike, y: ArrayLike, cosmo: dict, expt: dict) -> np.ndarray:
    """Return the interferometer noise factor (1 / n(u)) * exp[(k_par / sigma_kpar)^2].

    q = r k_perp and y = r_nu k_par are the transverse and radial coordinates
    of the mode (dimensionless). n(u) is the baseline density, and the
    exponential is the inverse square of the Gaussian channel response along
    the line of sight.
    """
    q, y = np.broadcast_arrays(q, y)  # the masks below are elementwise on the common shape
    kperp = q / (cosmo["aperp"] * cosmo["r"])

    # Baseline density n(u) from n(x) = n(u) nu^2, with x = u / nu [MHz]
    u = kperp * cosmo["r"] / (2 * np.pi)  # UV plane: |u| = d / lambda
    nu = expt["nu_line"] / (1 + cosmo["z"])
    x = u / nu
    n_u = expt["n(x)"](x) / nu**2
    n_u = np.where(n_u == 0, 1 / INF_NOISE, n_u)

    # Gaussian channel response in the parallel direction
    sigma_kpar = np.sqrt(16 * np.log(2)) * expt["nu_line"] / (expt["dnu"] * cosmo["rnu"])
    exponent = (y / (cosmo["rnu"] * sigma_kpar)) ** 2
    exponent = np.where(exponent > EXP_OVERFLOW_VAL, EXP_OVERFLOW_VAL, exponent)
    inverse_beam_squared = np.exp(exponent)
    return inverse_beam_squared / n_u


def dish_response(q: ArrayLike, y: ArrayLike, cosmo: dict, expt: dict) -> np.ndarray:
    """Return the single-dish noise factor exp[(k_perp / sigma_kperp)^2 + (k_par / sigma_kpar)^2].

    q = r k_perp and y = r_nu k_par are the transverse and radial coordinates
    of the mode (dimensionless). A dish's Gaussian beam of FWHM
    theta_B = lambda / D (beam_width) smooths the map across the line of
    sight, sigma_kperp = sqrt(16 ln 2) / (r theta_B), and the channel response
    smooths it along the line of sight, as in interferometer_response. A dish
    samples every transverse mode, so there is no baseline density.

    The exponent is RadioFisher's, the inverse power transfer of a Gaussian
    response whose field (voltage) pattern has FWHM theta_B, and of a channel
    whose field response has FWHM dnu, the convention of interferometer_response.
    Bull et al. (2015), eq. 5, write B_perp^-2, the inverse power transfer for
    a power pattern of FWHM theta_B, which doubles the transverse exponent.
    """
    q, y = np.broadcast_arrays(q, y)
    nu = expt["nu_line"] / (1 + cosmo["z"])
    theta_fwhm = beam_width(wavelength_m(nu, light_speed_km_s(cosmo)), expt)
    sigma_kpar = np.sqrt(16 * np.log(2)) * expt["nu_line"] / (expt["dnu"] * cosmo["rnu"])
    sigma_kperp = np.sqrt(16 * np.log(2)) / (cosmo["r"] * theta_fwhm)
    exponent = (q / (cosmo["r"] * sigma_kperp)) ** 2 + (y / (cosmo["rnu"] * sigma_kpar)) ** 2
    exponent = np.where(exponent > EXP_OVERFLOW_VAL, EXP_OVERFLOW_VAL, exponent)
    return np.exp(exponent)


def noise_power(q: ArrayLike, y: ArrayLike, cosmo: dict, expt: dict) -> np.ndarray:
    """Thermal noise power C_N of the telescope's observing mode (MODES) [mK^2].

    Each mode has the radiometer noise N = T_sys^2 S_area / (n_pol t_tot nu_line)
    (Bull et al. 2015, eq. 5), times, for an interferometer ("icyl", "idish"),

        lambda^4 / (N_beam (A_e theta_b)^2) * interferometer_response,

    for dishes in single-dish mode ("dish"),

        lambda^4 / (A_e^2 theta_b^4) / (N_dish N_beam) * dish_response,

    with A_e the collecting area per receiver and theta_b the beam width. The
    combined mode adds the inverse noise powers of the dish interferometer and
    the single-dish mode, 1 / C_N = 1 / C_N(idish) + 1 / C_N(dish), as if both
    were recorded for the whole time.

    Modes with |k_par| below the foreground cut k_fg or |k| above the
    nonlinear scale k_NL are set to infinite noise (INF_NOISE).
    """
    if expt["mode"] not in MODES:
        raise ValueError(f"the mode must be one of {MODES}, not {expt['mode']!r}")
    q, y = np.broadcast_arrays(q, y)  # the masks below are elementwise on the common shape
    kperp = q / (cosmo["aperp"] * cosmo["r"])
    kpar = y / (cosmo["apar"] * cosmo["rnu"])

    nu = expt["nu_line"] / (1 + cosmo["z"])
    wavelength = wavelength_m(nu, light_speed_km_s(cosmo))

    # Number of receiver polarization channels (default is two)
    npol = expt.get("npol", 2.0)

    # Radiometer noise, T_sys^2 S_area / (n_pol t_tot nu_line)
    survey_volume = expt["Sarea"] * expt["dnutot"] / expt["nu_line"]
    t_sys = system_temperature(cosmo["z"], expt)
    noise = t_sys**2 * survey_volume / (npol * expt["ttot"] * expt["dnutot"])

    # Collecting area per receiver and the square root of the field of view
    effective_area = collecting_area_m2(expt)
    theta_b = beam_width(wavelength, expt)
    if expt["mode"] != "dish":
        interferometer = noise * interferometer_response(q, y, cosmo, expt)
        interferometer = interferometer * (wavelength**4 / (expt["Nbeam"] * (effective_area * theta_b) ** 2))
    if expt["mode"] in AUTOCORRELATION_MODES:
        single_dish = noise * (wavelength**4 / (effective_area**2 * theta_b**4))
        single_dish = single_dish * (1 / (expt["Ndish"] * expt["Nbeam"]))
        single_dish = single_dish * dish_response(q, y, cosmo, expt)
    if expt["mode"] == "dish":
        noise = single_dish
    elif expt["mode"] == "combined":
        noise = 1 / (1 / interferometer + 1 / single_dish)
    else:
        noise = interferometer

    # Cut-off in parallel direction due to (freq.-dep.) foreground subtraction
    kfg, kmax = mode_limits(cosmo, expt)
    noise = np.where(np.abs(kpar) < kfg, INF_NOISE, noise)

    # Cut off nonlinear scales, k_NL = k_NL,0 (1 + z)^(2 / (2 + n_s)) (Bull et al. 2015, Section 2.5)
    noise = np.where(np.sqrt(kpar**2 + kperp**2) > kmax, INF_NOISE, noise)

    return noise


# The foreground components of RadioFisher's residual foreground power (its cosmo['foregrounds']), the four of
# Bull et al. (2015), Table 1, from Santos, Cooray & Knox (2005), ApJ 625, 575: extragalactic point sources,
# extragalactic free-free, Galactic synchrotron and Galactic free-free. A is the amplitude [mK^2] at the angular
# scale l_p and the frequency nu_p [MHz], nx the angular index, and mx the frequency index of (nu / nu_p)^mx, the
# negative of the paper's m_X in (nu_p / nu)^m_X.
FOREGROUNDS = {
    "A": (57.0, 0.014, 700.0, 0.088),
    "nx": (1.1, 1.0, 2.4, 3.0),
    "mx": (-2.07, -2.10, -2.80, -2.15),
    "l_p": 1000.0,
    "nu_p": 130.0,
}


def foreground_power(q: ArrayLike, y: ArrayLike, cosmo: dict, expt: dict) -> np.ndarray:
    """Residual foreground power C_F [mK^2]: what foreground subtraction leaves, as a sum of smooth spectra.

        C_F(q) = epsilon_FG^2 sum_X A_X (l_p / (2 pi q))^nx_X (nu / nu_p)^mx_X

    (Bull et al. 2015, eq. 7), with epsilon_FG = ``expt['epsilon_fg']`` (1 is no subtraction) and the components
    ``cosmo['foregrounds']``, FOREGROUNDS if not given. nu is the bin center's frequency. It is smooth across
    frequency, so it does not depend on y, and it adds to the noise in C_tot (total_power); at q = 0 each
    component is INF_NOISE, as in RadioFisher. This models the sky foregrounds that subtraction leaves behind,
    not the interference residual of ``expt['P_res']``, which is separate.
    """
    foregrounds = cosmo.get("foregrounds", FOREGROUNDS)
    q, y = np.broadcast_arrays(q, y)
    nu = expt["nu_line"] / (1 + cosmo["z"])
    q_safe = np.where(q == 0, 1e-100, q)  # RadioFisher's stand-in, masked below
    power = 0
    for amplitude, nx, mx in zip(foregrounds["A"], foregrounds["nx"], foregrounds["mx"], strict=True):
        component = amplitude * (foregrounds["l_p"] / (2 * np.pi * q_safe)) ** nx * (nu / foregrounds["nu_p"]) ** mx
        power = power + np.where(q == 0, INF_NOISE, component)
    return expt["epsilon_fg"] ** 2 * power


def total_power(q: ArrayLike, y: ArrayLike, cs: np.ndarray, cn: np.ndarray, cosmo: dict, expt: dict) -> np.ndarray:
    """C_tot = C_S + C_N, plus the residual foreground power C_F (foreground_power) when ``expt['epsilon_fg']`` is
    set, from the signal and noise powers ``cs`` and ``cn`` at (q, y)."""
    ctot = cs + cn
    if "epsilon_fg" in expt:
        ctot = ctot + foreground_power(q, y, cosmo, expt)
    return ctot


def signal_power(q: ArrayLike, y: ArrayLike, cosmo: dict, expt: dict) -> np.ndarray:
    """HI signal power C_S in redshift space (Kaiser) [mK^2].

    The bias is cosmo['bHI'], as prepare_bin sets it.
    """
    # Wavenumber and mu = cos(theta)
    # The dilations are aperp = D_M(fid)/D_M and apar = H/H(fid). The volume
    # factor aperp^2 apar below and the derivatives in fisher_integrands use
    # the same convention.
    kperp = cosmo["aperp"] * q / cosmo["r"]
    kpar = cosmo["apar"] * y / cosmo["rnu"]
    k = np.sqrt(kpar**2 + kperp**2)
    u2 = (kpar / k) ** 2
    growth_rate, growth_factor = cosmo["f"], cosmo["D"]

    # Kaiser redshift-space distortion with Gaussian nonlinear damping
    kaiser_damping = (cosmo["bHI"] + growth_rate * u2) ** 2 * np.exp(-u2 * (k * cosmo["sigma_nl"]) ** 2)

    # Construct signal covariance and return
    cs = kaiser_damping * (1 + cosmo["A"] * cosmo["fbao"](k)) * growth_factor**2 * cosmo["pk_nobao"](k)
    cs *= cosmo["aperp"] ** 2 * cosmo["apar"]
    cs = cs * cosmo["Tb"] ** 2 / (cosmo["r"] ** 2 * cosmo["rnu"])

    return cs


################################################################################
# Fisher integrands
################################################################################


def fisher_integrands(
    kgrid: ArrayLike, ugrid: ArrayLike, cosmo: dict, expt: dict, *, paired: bool = False
) -> tuple[list[np.ndarray], list[str]]:
    """Return the Fisher integrands, one row per parameter, on the (k, mu) grid.

    Each row is d ln C_S / d theta * C_S / C_tot, with C_tot = C_S + C_N
    (+ C_F, total_power). The parameters are, in
    order, A, s_NL, aperp, apar, fs8, bs8 and, when expt['P_res'] is set,
    _Pres. A callable expt['P_res'](k, mu, cn, cs) receives |mu|, so only
    residuals even in mu are supported. Only the BAO-shift dilation terms are
    retained. s_NL is a damping variance [Mpc^2], with log-derivative
    -k**2 * mu**2.

    By default, the rows are evaluated on the Cartesian product of kgrid
    [Mpc^-1] and ugrid (mu). With paired=True, kgrid and ugrid are broadcast
    pointwise, so a segmented quadrature can evaluate batches of nodes without
    a full grid.

    Returns (deriv_list, paramnames).
    """
    r = cosmo["r"]
    rnu = cosmo["rnu"]
    aperp = cosmo["aperp"]
    apar = cosmo["apar"]

    # Convert (k, u) into (q, y)
    k_nodes, mu_nodes = (
        np.broadcast_arrays(np.atleast_1d(kgrid), np.atleast_1d(ugrid)) if paired else np.meshgrid(kgrid, ugrid)
    )
    y = rnu * k_nodes * mu_nodes
    q = r * k_nodes * np.sqrt(1 - mu_nodes**2)

    # Calculate k, mu
    k = np.sqrt((aperp * q / r) ** 2 + (apar * y / rnu) ** 2)
    u2 = y**2 / (y**2 + (q * rnu / r * aperp / apar) ** 2)

    growth_rate, growth_factor = cosmo["f"], cosmo["D"]
    bias = cosmo["bHI"]
    cs = signal_power(q, y, cosmo, expt)
    cn = noise_power(q, y, cosmo, expt)
    ctot = total_power(q, y, cs, cn, cosmo, expt)
    fraction = cs / ctot
    amplitude = cosmo["fbao"](k) / (1 + cosmo["A"] * cosmo["fbao"](k))
    bao = cosmo["A"] * cosmo["dfbao_dk"](k) / (1 + cosmo["A"] * cosmo["fbao"](k))
    daperp_k = (aperp * q / r) ** 2 / (k * aperp)
    dapar_k = (apar * y / rnu) ** 2 / (k * apar)
    # D(z) is an exponential (background_evolution_splines), so positive
    common = 2 * (1 / growth_factor) / (cosmo["sigma_8"] * (bias + growth_rate * u2))
    deriv_list = [
        amplitude * fraction,
        -(k**2) * u2 * fraction,
        bao * daperp_k * fraction,
        bao * dapar_k * fraction,
        common * u2 * fraction,
        common * fraction,
    ]
    paramnames = ["A", "s_NL", "aperp", "apar", "fs8", "bs8"]

    # Residual power dP that is not part of the model, such as RFI left after
    # a mask.
    #
    # An additive dP biases the fitted parameters at first order by
    #   dtheta_i = sum_j (F^-1)_ij B_j,
    #   B_j = Vfac * Int k^2 (dlnP/dtheta_j) (cs/ctot) (dP/ctot) dk du.
    # The factor (dlnP/dtheta_j) (cs/ctot) is deriv_list[j], so B_j has the
    # form of a Fisher element with dP/ctot in place of deriv_list[i]. When
    # dP/ctot is appended as one more row, the bias vector B is the last row
    # and column of F, and the integration is unchanged.
    #
    # expt['P_res'] is either a multiple of the noise power or a callable
    # f(k, mu, cn, cs) that returns dP [mK^2] on the (k, mu) grid. The callable
    # receives the absolute value |mu|, so only residuals even in mu are
    # represented; a signed template such as 1 + mu is evaluated as
    # 1 + |mu|. The caller must remove the '_Pres' row and column before F
    # is inverted. This entry is a bias term, and marginalizing over it would
    # absorb the contamination under test.
    if "P_res" in expt:
        pres = expt["P_res"]
        c_res = pres(k, u2**0.5, cn, cs) if callable(pres) else float(pres) * cn
        if np.iscomplexobj(c_res):
            raise ValueError("the residual power must be real")
        deriv_list.append(c_res / ctot)
        paramnames.append("_Pres")

    return deriv_list, paramnames


################################################################################
# Forecast for one redshift bin
################################################################################


@dataclass(frozen=True)
class DirectBAODerivative:
    """Central difference of the BAO template, dfbao/dk [Mpc], zero at k <= cutoff.

    ``fbao`` is the template interpolant, ``step`` the difference step and
    ``cutoff`` the low-k end of the template, both in Mpc^-1.
    """

    fbao: Callable[[np.ndarray], np.ndarray]
    step: float = 1e-7
    cutoff: float = 0.03

    def __post_init__(self):
        """Refuse a template that is not callable and a step or cutoff that is not usable."""
        if not callable(self.fbao):
            raise TypeError("fbao must be callable")
        if not np.isfinite(self.step) or self.step <= 0:
            raise ValueError("step must be finite and positive")
        if not np.isfinite(self.cutoff) or self.cutoff < 0:
            raise ValueError("cutoff must be finite and nonnegative")

    def __call__(self, k: ArrayLike) -> np.ndarray:
        """d f_bao / dk at ``k`` [Mpc], zero at and below the cutoff."""
        k = np.asarray(k, dtype=float)  # the step is below single precision at k ~ 0.1
        return np.where(
            k <= self.cutoff, 0.0, (self.fbao(k + self.step / 2) - self.fbao(k - self.step / 2)) / self.step
        )


# Telescope and survey inputs that must be finite and positive when they are given
POSITIVE_INPUTS = (
    "nu_line",
    "Sarea",
    "ttot",
    "dnu",
    "survey_dnutot",
    "Ndish",
    "Nbeam",
    "Ddish",
    "Ncyl",
    "cyl_area",
    "npol",
    "effic",
    "k_nl0",
    "epsilon_fg",
)


def _positive(value) -> bool:
    try:
        value = float(value)
    except (TypeError, ValueError):
        return False
    return np.isfinite(value) and value > 0


class PreparedBin(NamedTuple):
    """One redshift bin ready to integrate, as prepare_bin returns it; it unpacks as (cosmo, expt, Vfac)."""

    cosmo: dict
    expt: dict
    volume_factor: float  # Vfac [Mpc^3], multiplies the integrals


def prepare_bin(
    zmin: float, zmax: float, cosmo: dict, expt: dict, cosmo_fns: tuple, kmax: float = 1.0, *, bao_step: float = 1e-7
) -> PreparedBin:
    """Set up one redshift bin for the integration.

    ``cosmo`` holds the fiducial parameters, with ``pk_nobao`` and ``fbao``
    attached by load_power_spectrum. ``expt`` holds the telescope and survey
    parameters (see chime.py) and one baseline-density table, ``'n(d)'`` in
    meters (load_baseline_density) or ``'n(x)'`` in x (load_interferom_file),
    which becomes the interpolant n(x); the single-dish mode ("dish") reads
    none. ``cosmo_fns`` is (H, r, D, f) from
    background() (background_evolution_splines on the published path). ``cosmo`` and ``expt`` are copied and filled
    in at the bin center; the BAO derivative is the direct central difference
    of step ``bao_step`` [Mpc^-1] (DirectBAODerivative). ``kmax`` [Mpc^-1] is
    the largest wavenumber of the integration. Vfac [Mpc^3] is the volume
    factor that multiplies the integrals.

    Returns (cosmo, expt, Vfac) as a PreparedBin.

    The supported model has unit fiducial dilations, aperp = apar = 1. The
    telescope inputs in POSITIVE_INPUTS and T_sys at the bin center must be
    finite and positive, the background functions must cover the bin center,
    and the power spectrum table must cover the supported modes, from the
    foreground cut to the smaller of kmax and the nonlinear scale. In the
    single-dish and combined modes, the survey area must hold the Nbeam beams
    of one dish, Sarea >= Nbeam theta_B^2 / (16 ln 2), as RadioFisher requires.
    """
    if not np.isfinite([zmin, zmax]).all() or not 0 <= zmin < zmax:
        raise ValueError("redshift bounds must satisfy 0 <= zmin < zmax")
    if not np.isfinite(kmax) or not 0 < kmax:
        raise ValueError("the largest wavenumber kmax must be finite and positive")
    if not HI_BIAS_TABLE.x[0] <= 0.5 * (zmin + zmax) <= HI_BIAS_TABLE.x[-1]:
        raise ValueError(
            f"the bin center z = {0.5 * (zmin + zmax):.3f} is outside the HI bias table, "
            f"z = {HI_BIAS_TABLE.x[0]:g} to {HI_BIAS_TABLE.x[-1]:g}"
        )
    if cosmo["aperp"] != 1 or cosmo["apar"] != 1:
        raise ValueError("the supported model has unit fiducial dilations, aperp = apar = 1")
    for key in POSITIVE_INPUTS:
        if key in expt and not _positive(expt[key]):
            raise ValueError(f"expt['{key}'] must be finite and positive")
    # Work on copies so preparing this bin does not change the caller's inputs.
    cosmo = copy.deepcopy(cosmo)
    expt = copy.deepcopy(expt)
    hubble, distance, growth_factor, growth_rate = cosmo_fns

    # Survey redshift bounds, central redshift, and total bandwidth
    numin = expt["nu_line"] / (1 + zmax)
    numax = expt["nu_line"] / (1 + zmin)
    expt["dnutot"] = numax - numin
    z = 0.5 * (zmax + zmin)

    # Baseline density n(x): a table in meters ('n(d)') at this speed of light, or a table in x ('n(x)'); dishes
    # in single-dish mode have none
    if expt.get("mode") == "dish":
        if "n(d)" in expt or "n(x)" in expt:
            raise ValueError("the single-dish mode reads no baseline-density table; remove 'n(d)' or 'n(x)'")
    elif ("n(d)" in expt) == ("n(x)" in expt):
        raise ValueError("expt needs one baseline-density table: 'n(d)' in meters or 'n(x)' in x")
    elif "n(d)" in expt:
        expt["n(x)"] = load_baseline_density(expt["n(d)"], light_speed_km_s(cosmo))
    else:
        expt["n(x)"] = load_interferom_file(expt["n(x)"])
    if expt.get("mode") in ("idish", "combined"):
        expt["n(x)"] = _cut_below(expt["n(x)"], expt["Ddish"] / meters_per_x(light_speed_km_s(cosmo)))

    # Bin-center values
    cosmo["bHI"] = hi_bias(z)
    cosmo["Tb"] = brightness_temperature(z, cosmo)
    cosmo["z"] = z
    cosmo["D"] = growth_factor(z)
    cosmo["f"] = growth_rate(z)
    cosmo["r"] = distance(z)
    cosmo["rnu"] = light_speed_km_s(cosmo) * (1 + z) ** 2 / hubble(z)  # Perp/par. dist. scales
    if not np.isfinite([hubble(z), cosmo["r"], cosmo["D"], cosmo["f"]]).all():
        raise ValueError(f"the background functions do not cover the bin center z = {z:.4g}")
    if "Tsys_tot(z)" in expt and not _positive(system_temperature(z, expt)):
        raise ValueError(f"T_sys at z = {z:.4g} must be finite and positive")
    if expt.get("mode") in AUTOCORRELATION_MODES:
        theta_fwhm = beam_width(wavelength_m(expt["nu_line"] / (1 + z), light_speed_km_s(cosmo)), expt)
        if expt["Sarea"] < expt["Nbeam"] * theta_fwhm**2 / (16 * np.log(2)):
            raise ValueError(
                f"the survey area Sarea = {expt['Sarea']:.4g} rad^2 is smaller than the Nbeam beams of one dish at "
                f"z = {z:.4g}, Nbeam theta_B^2 / (16 ln 2)"
            )
    if {"k_nl0", "survey_dnutot"} <= expt.keys() and {"k_in_min", "k_in_max"} <= cosmo.keys():
        kfg, knl = mode_limits(cosmo, expt)
        if not cosmo["k_in_min"] <= kfg or not cosmo["k_in_max"] >= min(kmax, knl):
            raise ValueError(
                f"the power spectrum table, k = {cosmo['k_in_min']:.4g} to {cosmo['k_in_max']:.4g} "
                f"Mpc^-1, does not cover the supported modes, k = {kfg:.4g} to {min(kmax, knl):.4g}"
            )

    # Physical volume (in rad^2 Mpc^3) (note factor of nu_line in here)
    physical_volume = expt["Sarea"] * (expt["dnutot"] / expt["nu_line"]) * cosmo["r"] ** 2 * cosmo["rnu"]
    volume_factor = np.pi * physical_volume / (2 * np.pi) ** 3

    # fbao(k) derivative
    cosmo["dfbao_dk"] = DirectBAODerivative(cosmo["fbao"], bao_step)
    return PreparedBin(cosmo, expt, volume_factor)


################################################################################
# The published code's background and integration grid (validation only; no forecast calls them)
################################################################################

# The background of the published CHIME pipeline (99a80dd) and of our corrected copy of RadioFisher (commit ae723f7
# of that copy): H(z) and r(z) sampled at 500 redshifts from 0 to 10 and interpolated linearly, r(z) by the
# trapezoid rule on those samples, and the growth rate f = Omega_m(z)^gamma with the growth index cosmo['gamma']
# (0.55 in validation.published()), its growth factor integrated by the trapezoid rule on the same samples. The
# forecast's background is background(); this one reproduces numbers those codes produced, with the inputs of
# rfisher.science.bao.validation.published().


def growth_index_rate(cosmo: dict, z: ArrayLike) -> np.ndarray:
    """Linear growth rate f(z) = Omega_m(z)^gamma with the growth index cosmo['gamma'] (dimensionless)."""
    omega_m_z = cosmo["omega_M_0"] * (1 + z) ** 3 / hubble_ratio(cosmo, z) ** 2
    return omega_m_z ** cosmo["gamma"]


def background_evolution_splines(cosmo: dict, zmax: float = 10.0, nsamples: int = 500) -> Background:
    """Interpolators of the background as functions of redshift, from 0 to ``zmax``.

    Returns (H, r, D, f) as a Background: the Hubble rate H(z) [km/s/Mpc], the
    comoving (transverse) distance r(z) [Mpc], the linear growth factor D(z),
    normalized to D(0) = 1, and the linear growth rate f(z) = Omega_m(z)^gamma
    (growth_index_rate). Each is linear between ``nsamples`` equally spaced redshifts and NaN outside them. The
    speed of light is light_speed_km_s(cosmo). The cosmology must be flat
    LambdaCDM (check_flat_lcdm).
    """
    check_flat_lcdm(cosmo)
    light_speed = light_speed_km_s(cosmo)
    z = np.linspace(0, zmax, nsamples)
    hubble_0 = 100 * cosmo["h"]

    # Sample Hubble rate H(z) and comoving dist. r(z) at discrete points
    e_z = hubble_ratio(cosmo, z)
    hubble = hubble_0 * e_z

    r_c = np.concatenate(([0.0], scipy.integrate.cumulative_trapezoid(1 / e_z, x=z)))
    distance = (light_speed / hubble_0) * r_c

    # Integrate linear growth rate to find linear growth factor, D(z)
    # (ln D is integrated from z = 0, so D(z=0) = 1)
    a = 1 / (1 + z)
    rate = growth_index_rate(cosmo, z)
    ln_growth = np.concatenate(([0.0], scipy.integrate.cumulative_trapezoid(rate, x=np.log(a))))
    growth_factor = np.exp(ln_growth)

    # Construct interpolating functions and return
    distance_fn = scipy.interpolate.interp1d(z, distance, kind="linear", bounds_error=False)
    hubble_fn = scipy.interpolate.interp1d(z, hubble, kind="linear", bounds_error=False)
    growth_factor_fn = scipy.interpolate.interp1d(z, growth_factor, kind="linear", bounds_error=False)
    growth_rate_fn = scipy.interpolate.interp1d(z, rate, kind="linear", bounds_error=False)
    return Background(hubble_fn, distance_fn, growth_factor_fn, growth_rate_fn)


# The Simpson grid of the published CHIME pipeline (the chime-update branch at 99a80dd) and of our corrected copy of
# RadioFisher (commit ae723f7 of that copy): 500 log-spaced k by 1500 uniform mu samples, with the BAO derivative
# interpolated on the k grid. Every forecast in RFIsher, the CHIME Overview reproduction included, integrates with
# the segmented quadrature (forecast.py). This grid only compares like with like against numbers those codes
# produced: the fixture tests/data/reference_ae723f7.json, recorded from our copy on a 121 x 201 grid, and runs of
# the published pipeline, with the inputs of rfisher.science.bao.validation.published().

# Samples in k and mu for the Simpson integration in simpson_fisher(). Both counts are even, and scipy's
# rule for an even count changed in 1.11, so this grid gives one set of numbers only on scipy >= 1.11.
NSAMP_K = 500
NSAMP_U = 1500


def fbao_derivative(
    fbao: Callable[[np.ndarray], np.ndarray], kgrid: ArrayLike, kref: tuple[float, float] = (3e-2, 4.5e-1)
) -> scipy.interpolate.interp1d:
    """Return the derivative dfbao/dk [Mpc], interpolated linearly on the k grid.

    ``fbao`` is the template interpolant, ``kgrid`` the k values [Mpc^-1] of
    the integration and ``kref`` the k range [Mpc^-1] on which fbao(k) was
    defined. The derivative is zero past the ends of the grid.
    """
    # Calculate dfbao/dk using central difference technique
    # (Sets lowest-k values to zero since P(k) not defined there)
    # The step is far below single precision at k ~ 0.1, so the grid is promoted first.
    kgrid = np.asarray(kgrid, dtype=float)
    dk = 1e-7
    dfbao_dk = (fbao(kgrid + 0.5 * dk) - fbao(kgrid - 0.5 * dk)) / dk

    # The derivative is set to zero for k <= kref[0] and at the next grid
    # point, which removes the sharp edge at the low-k end of the template.
    low = kgrid <= kref[0]
    if low.any():
        dfbao_dk[low] = 0.0
        next_index = np.flatnonzero(low).max() + 1
        if next_index < kgrid.size:
            dfbao_dk[next_index] = 0.0

    # Interpolate
    idfbao_dk = scipy.interpolate.interp1d(kgrid, dfbao_dk, kind="linear", bounds_error=False, fill_value=0.0)
    return idfbao_dk


def simpson_grids(kmin: float = 1e-7, kmax: float = 1.0) -> tuple[np.ndarray, np.ndarray]:
    """The (k, mu) sample points: NSAMP_K logarithmic in k, NSAMP_U uniform in mu from -1 to 1."""
    if not np.isfinite([kmin, kmax]).all() or not 0 < kmin < kmax:
        raise ValueError("wavenumber bounds must satisfy 0 < kmin < kmax")
    ugrid = np.linspace(-1, 1, NSAMP_U)
    kgrid = np.logspace(np.log10(kmin), np.log10(kmax), NSAMP_K)
    return kgrid, ugrid


def integrate_grid(integrand: ArrayLike, kgrid: ArrayLike, ugrid: ArrayLike) -> np.ndarray:
    """Integrate samples on the (mu, k) grid with the Simpson rule, mu first."""
    over_mu = scipy.integrate.simpson(integrand, x=ugrid, axis=0)
    return scipy.integrate.simpson(over_mu, x=kgrid)


def integrate_fisher_elements(derivs: list[np.ndarray], kgrid: ArrayLike, ugrid: ArrayLike) -> np.ndarray:
    """Fisher matrix from the integrand rows, one Simpson integral per element."""
    size = len(derivs)
    k_row = np.asarray(kgrid)[None, :]

    # Loop through matrix elements, performing the appropriate integral for each
    F = np.zeros((size, size))
    for i, j in itertools.combinations_with_replacement(range(size), 2):
        F[i, j] = F[j, i] = integrate_grid(k_row**2 * derivs[i] * derivs[j], kgrid, ugrid)
    return F


def simpson_fisher(
    zmin: float, zmax: float, cosmo: dict, expt: dict, cosmo_fns: tuple, kmin: float = 1e-7, kmax: float = 1.0
) -> tuple[np.ndarray, list[str]]:
    """Fisher matrix for one redshift bin [zmin, zmax] on the Simpson grid.

    The arguments are those of prepare_bin, with the k range of the
    grid [Mpc^-1].

    Returns (F, paramnames).
    """
    kgrid, ugrid = simpson_grids(kmin, kmax)
    cosmo, expt, volume_factor = prepare_bin(zmin, zmax, cosmo, expt, cosmo_fns, kmax)
    cosmo["dfbao_dk"] = fbao_derivative(cosmo["fbao"], kgrid)
    derivs, paramnames = fisher_integrands(kgrid, ugrid, cosmo, expt)
    F = volume_factor * integrate_fisher_elements(derivs, kgrid, ugrid)
    if not np.isfinite(F).all():
        raise ValueError("the Fisher matrix is not finite")
    return F, paramnames
