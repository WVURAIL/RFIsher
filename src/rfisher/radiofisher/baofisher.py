# Part of rfisher.radiofisher, derived from RadioFisher (P. Bull and P. G. Ferreira, 2013-2014) and modified
# (see NOTICE). Licensed under the Academic Free License version 3.0 (LICENSE in this directory).
"""Fisher forecast for 21 cm intensity mapping with a cylinder interferometer.

This module is the part of RadioFisher (Bull et al. 2015, ApJ 803, 21) used
by the CHIME Overview forecast (CHIME Collaboration 2022, ApJS 261, 29,
Appendix A). Only one path is kept: one redshift bin, the Kaiser
redshift-space signal, the cylinder interferometer noise, and the BAO-shift
dilations. One hook, ``expt['P_res']``, adds a power that is not part of the
model.

    prepare_bin                    bin center, distances, HI signal amplitude, direct BAO derivative
    rfisher.forecast.integrate_segments  segmented Gauss-Legendre rule over (k, mu), the standard route
      fisher_integrands(k, mu)     one row per parameter: d ln C_S / d theta * C_S / C_tot
        Csignal                    HI signal power, C_S
        Cnoise                     thermal noise power, C_N (Tsys_tot, interferometer_response)
        expt['P_res']              extra row '_Pres' = dP / C_tot (enters only here)

The residual never enters C_tot = C_S + C_N, so the Fisher matrix and
its uncertainties are those of a clean survey. The '_Pres' row and column hold
the first-order bias caused by the residual, and they must be removed before F
is inverted.

Units: k in Mpc^-1, distances in Mpc, frequencies in MHz, temperatures and
the square roots of the covariances in mK.

(Phil Bull & Pedro G. Ferreira, 2013--2014; cut to the CHIME path in 2026)
"""
import copy
import os
from collections.abc import Callable
from dataclasses import dataclass
from typing import NamedTuple

import numpy as np
import scipy.integrate
import scipy.interpolate
from numpy.typing import ArrayLike
from scipy import constants

from .castorina import hi_bias
from .instrument import (
    LIGHT_SPEED_KM_S,
    MODES,
    beam_width,
    collecting_area_m2,
    light_speed_km_s,
    meters_per_x,
    mode_limits,
    wavelength_m,
)

# 21 cm rest frequency: the hyperfine transition of atomic hydrogen, 1420405751.768(2) Hz, measured by Hellwig
# et al. (1970), IEEE Trans. Instrum. Meas. IM-19, 200. scipy.constants has no value for it.
NU21_MHZ = 1420.405751768
# Its spontaneous emission rate [s^-1]: Gould (1994), ApJ 423, 522 (accurate to 1 ppm), as tabulated by Wiese &
# Fuhr (2009), J. Phys. Chem. Ref. Data 38, 565, Table 11 (p. 593). It includes the first-order radiative
# correction to the electron's moment and the photon's coupling to the proton's moment, which the zeroth-order
# formula behind the often-quoted 2.869e-15 (2.85e-15 in older texts) leaves out; the difference is 0.5%.
A10_PER_S = 2.8843e-15


def brightness_prefactor_mk(nu21_mhz: float = NU21_MHZ, a10_per_s: float = A10_PER_S) -> float:
    """T0 [mK] in T_b = T0 h Omega_HI (1 + z)^2 / E(z) (Tb()).

    For optically thin HI with T_s >> T_CMB, T_b = 3 h_P c^3 A10 (1 + z)^2 rho_HI / (32 pi k_B m_H nu21^2 H(z))
    (Hall, Bonvin & Challinor 2013), with rho_HI = Omega_HI 3 H0^2 / (8 pi G) and H0 = 100 h km/s/Mpc, so
    T0 = 9 h_P c^3 A10 H100 / (256 pi^2 G k_B m_H nu21^2), m_H = m_p + m_e. It is 191.06 mK.
    """
    hubble_100 = 100 * constants.kilo / (constants.parsec * constants.mega)   # 100 km/s/Mpc [s^-1]
    hydrogen_mass = constants.m_p + constants.m_e
    nu21 = nu21_mhz * constants.mega
    t0 = (9 * constants.h * constants.c**3 * a10_per_s * hubble_100
          / (256 * np.pi**2 * constants.G * constants.k * hydrogen_mass * nu21**2))
    return t0 / constants.milli


BRIGHTNESS_PREFACTOR_MK = brightness_prefactor_mk()
# The BAO model's fiducials, as in S. Foreman's CHIME configuration (chime2021/experiments_CHIME.py): the growth
# index (f = Omega_m(z)^gamma), the dilations, the BAO wiggle amplitude A and the nonlinear damping scale [Mpc]
FIDUCIAL_MODEL = {"gamma": 0.55, "aperp": 1.0, "apar": 1.0, "A": 1.0, "sigma_nl": 7.0}
INF_NOISE = 1e200        # finite stand-in for infinite noise (masks a mode) [mK^2]
EXP_OVERFLOW_VAL = 250   # cap on exponents before np.exp() overflows


def _density_interpolant(x: np.ndarray, nx: np.ndarray, fname) -> scipy.interpolate.interp1d:
    """n(x) linear between the knots x, 1 / INF_NOISE past the ends of the table."""
    if (x.size < 2 or not np.isfinite(x).all() or not np.isfinite(nx).all()
            or x[0] < 0 or np.any(np.diff(x) <= 0) or np.any(nx < 0)):
        raise ValueError(f"{fname}: the baseline density needs at least two finite, nonnegative, strictly "
                         "increasing knots and finite, nonnegative densities")
    return scipy.interpolate.interp1d(x, nx, kind="linear", bounds_error=False, fill_value=1 / INF_NOISE)


def load_interferom_file(fname: str | os.PathLike) -> scipy.interpolate.interp1d:
    """Load a baseline-density table in x, RadioFisher's format, and return n(x)'s linear interpolant.

    The file has the columns x = u / nu [MHz^-1] (finite, nonnegative and
    strictly increasing knots) and n(x) = n(u) nu^2 (finite and nonnegative).
    The speed of light that converted its baselines to x is fixed in the file;
    the forecast must use the same one.
    """
    x, nx = np.genfromtxt(fname).T
    return _density_interpolant(x, nx, fname)


def load_baseline_density(fname: str | os.PathLike, light_speed: float = LIGHT_SPEED_KM_S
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


def spline_pk_nobao(k_in: ArrayLike, pk_in: ArrayLike, kref: tuple[float, float] = (2.4e-2, 4.5e-1)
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
    if (k_in.ndim != 1 or pk_in.shape != k_in.shape or np.iscomplexobj(k_in) or np.iscomplexobj(pk_in)
            or not np.isfinite(k_in).all() or not np.isfinite(pk_in).all()
            or np.any(k_in <= 0) or np.any(pk_in <= 0) or np.any(np.diff(k_in) <= 0)):
        raise ValueError("the power spectrum needs finite, positive P at finite, positive, strictly increasing k")
    if np.count_nonzero(k_in <= kref[0]) < 2 or np.count_nonzero(k_in >= kref[1]) < 2:
        raise ValueError(f"the power spectrum needs at least two samples at or below k = {kref[0]:g} and two at "
                         f"or above k = {kref[1]:g} Mpc^-1 to fit the smooth spectrum")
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
# Background cosmology and the HI signal amplitude
################################################################################

def fgrowth(cosmo: dict, z: ArrayLike) -> np.ndarray:
    """Linear growth rate f(z) = Omega_m(z)^gamma (dimensionless)."""
    omega_m_z = cosmo["omega_M_0"] * (1+z)**3 / Ez(cosmo, z)**2
    return omega_m_z**cosmo["gamma"]


def Ez(cosmo: dict, z: ArrayLike) -> np.ndarray:
    """Dimensionless Hubble rate E(z) = H(z) / H0, with w0-wa dark energy."""
    a = 1 / (1 + z)
    w0 = cosmo["w0"]
    wa = cosmo["wa"]
    om = cosmo["omega_M_0"]
    ol = cosmo["omega_lambda_0"]
    ok = 1 - om - ol
    omega_de = ol * np.exp(3*wa*(a - 1)) / a**(3*(1 + w0 + wa))
    return np.sqrt(om * a**(-3) + ok * a**(-2) + omega_de)


class Background(NamedTuple):
    """Interpolators of the background in redshift, as background_evolution_splines returns them.

    It unpacks as the tuple (H, r, D, f) that prepare_bin takes.
    """

    hubble: scipy.interpolate.interp1d           # H(z) [km/s/Mpc]
    distance: scipy.interpolate.interp1d         # comoving (transverse) distance r(z) [Mpc]
    growth_factor: scipy.interpolate.interp1d    # linear growth factor D(z), D(0) = 1
    growth_rate: scipy.interpolate.interp1d      # linear growth rate f(z)


def background_evolution_splines(cosmo: dict, zmax: float = 10.0, nsamples: int = 500) -> Background:
    """Interpolators of the background as functions of redshift, from 0 to ``zmax``.

    Returns (H, r, D, f) as a Background: the Hubble rate H(z) [km/s/Mpc], the
    comoving (transverse) distance r(z) [Mpc], the linear growth factor D(z),
    normalized to D(0) = 1, and the linear growth rate f(z). Each is linear
    between ``nsamples`` equally spaced redshifts and NaN outside them. The
    speed of light is instrument.light_speed_km_s(cosmo).
    """
    light_speed = light_speed_km_s(cosmo)
    z = np.linspace(0, zmax, nsamples)
    hubble_0 = 100*cosmo["h"]
    ok = 1 - cosmo["omega_M_0"] - cosmo["omega_lambda_0"]

    # Sample Hubble rate H(z) and comoving dist. r(z) at discrete points
    e_z = Ez(cosmo, z)
    hubble = hubble_0 * e_z

    r_c = np.concatenate(([0.0], scipy.integrate.cumulative_trapezoid(1/e_z, x=z)))
    if ok > 0:
        distance = light_speed/(hubble_0*np.sqrt(ok)) * np.sinh(r_c * np.sqrt(ok))
    elif ok < 0:
        distance = light_speed/(hubble_0*np.sqrt(-ok)) * np.sin(r_c * np.sqrt(-ok))
    else:
        distance = (light_speed/hubble_0) * r_c

    # Integrate linear growth rate to find linear growth factor, D(z)
    # (ln D is integrated from z = 0, so D(z=0) = 1)
    a = 1 / (1 + z)
    growth_rate = fgrowth(cosmo, z)
    ln_growth = np.concatenate(([0.0], scipy.integrate.cumulative_trapezoid(growth_rate, x=np.log(a))))
    growth_factor = np.exp(ln_growth)

    # Construct interpolating functions and return
    distance_fn = scipy.interpolate.interp1d(z, distance, kind="linear", bounds_error=False)
    hubble_fn = scipy.interpolate.interp1d(z, hubble, kind="linear", bounds_error=False)
    growth_factor_fn = scipy.interpolate.interp1d(z, growth_factor, kind="linear", bounds_error=False)
    growth_rate_fn = scipy.interpolate.interp1d(z, growth_rate, kind="linear", bounds_error=False)
    return Background(hubble_fn, distance_fn, growth_factor_fn, growth_rate_fn)


def omega_HI(z: ArrayLike) -> np.ndarray:
    """HI density parameter Omega_HI(z), the fit of Crighton et al. (2015)."""
    return 4e-4 * (1 + z)**0.6


def bias_HI(z: ArrayLike) -> np.ndarray:
    """HI bias b_HI(z), the halo-model fit of Castorina & Villaescusa-Navarro (2017).

    The values are tabulated in castorina.py.
    """
    return hi_bias(z)


def Tb(z: ArrayLike, cosmo: dict) -> np.ndarray:
    """Mean HI brightness temperature T_b(z) [mK] (Hall, Bonvin & Challinor 2013).

    The prefactor is BRIGHTNESS_PREFACTOR_MK unless ``cosmo['brightness_prefactor_mK']`` sets another (the
    validation module sets the published code's).
    """
    omega_hi = omega_HI(z)
    om = cosmo["omega_M_0"]
    ol = cosmo["omega_lambda_0"]
    ok = 1 - om - ol
    # E(z) of Ez(), kept in powers of (1 + z) so that the LambdaCDM values do not change in the last bit
    a = 1 / (1 + z)
    omega_de = ol * np.exp(3*cosmo["wa"]*(a - 1)) / a**(3*(1 + cosmo["w0"] + cosmo["wa"]))
    e_z = np.sqrt(om*(1+z)**3 + ok*(1+z)**2 + omega_de)
    prefactor = cosmo.get("brightness_prefactor_mK", BRIGHTNESS_PREFACTOR_MK)
    return prefactor * cosmo["h"] * omega_hi * (1+z)**2 / e_z


################################################################################
# Numerical helpers
################################################################################

def inverse_interpfn(f: ArrayLike) -> np.ndarray:
    """Return 1 / f, with the zero entries of f kept at zero.

    This is used on arrays from an interpolator that returns zero past the
    ends of its input range, where 1 / 0 would give infinite values.
    """
    values = np.asarray(f, dtype=float)
    return np.divide(1.0, values, out=np.zeros_like(values), where=values != 0)


################################################################################
# Signal and noise covariances
################################################################################

def Tsys_tot(z: ArrayLike, expt: dict) -> np.ndarray:
    """Total system temperature T_sys(z) [mK], from ``expt['Tsys_tot(z)']``."""
    return expt["Tsys_tot(z)"](z)


def interferometer_response(q: ArrayLike, y: ArrayLike, cosmo: dict, expt: dict) -> np.ndarray:
    """Return the interferometer noise factor (1 / n(u)) * exp[(k_par / sigma_kpar)^2].

    q = r k_perp and y = r_nu k_par are the transverse and radial coordinates
    of the mode (dimensionless). n(u) is the baseline density, and the
    exponential is the inverse square of the Gaussian channel response along
    the line of sight.
    """
    q, y = np.broadcast_arrays(q, y)   # the masks below are elementwise on the common shape
    kperp = q / (cosmo["aperp"]*cosmo["r"])

    # Baseline density n(u) from n(x) = n(u) nu^2, with x = u / nu [MHz]
    u = kperp * cosmo["r"] / (2 * np.pi)  # UV plane: |u| = d / lambda
    nu = expt["nu_line"] / (1 + cosmo["z"])
    x = u / nu
    n_u = expt["n(x)"](x) / nu**2
    n_u = np.where(n_u == 0, 1 / INF_NOISE, n_u)

    # Gaussian channel response in the parallel direction
    sigma_kpar = np.sqrt(16*np.log(2)) * expt["nu_line"] / (expt["dnu"] * cosmo["rnu"])
    exponent = (y/(cosmo["rnu"]*sigma_kpar))**2
    exponent = np.where(exponent > EXP_OVERFLOW_VAL, EXP_OVERFLOW_VAL, exponent)
    inverse_beam_squared = np.exp(exponent)
    return inverse_beam_squared / n_u


def Cnoise(q: ArrayLike, y: ArrayLike, cosmo: dict, expt: dict) -> np.ndarray:
    """Thermal noise power C_N of a cylinder interferometer [mK^2].

    Modes with |k_par| below the foreground cut k_fg or |k| above the
    nonlinear scale k_NL are set to infinite noise (INF_NOISE).
    """
    if expt["mode"] not in MODES:
        raise ValueError(f"only the interferometer modes {MODES} are supported")
    q, y = np.broadcast_arrays(q, y)   # the masks below are elementwise on the common shape
    kperp = q / (cosmo["aperp"]*cosmo["r"])
    kpar = y / (cosmo["apar"]*cosmo["rnu"])

    nu = expt["nu_line"] / (1 + cosmo["z"])
    wavelength = wavelength_m(nu, light_speed_km_s(cosmo))

    # Number of receiver polarization channels (default is two)
    npol = expt.get("npol", 2.0)

    # Radiometer noise, T_sys^2 S_area / (n_pol t_tot nu_line)
    survey_volume = expt["Sarea"] * expt["dnutot"] / expt["nu_line"]
    t_sys = Tsys_tot(cosmo["z"], expt)
    noise = t_sys**2 * survey_volume / (npol * expt["ttot"] * expt["dnutot"])

    # Collecting area per receiver and the square root of the field of view
    effective_area = collecting_area_m2(expt)
    theta_b = beam_width(wavelength, expt)
    noise *= interferometer_response(q, y, cosmo, expt)
    noise *= wavelength**4 / (expt["Nbeam"] * (effective_area * theta_b)**2)

    # Cut-off in parallel direction due to (freq.-dep.) foreground subtraction
    kfg, kmax = mode_limits(cosmo, expt)
    noise = np.where(np.abs(kpar) < kfg, INF_NOISE, noise)

    # Cut off nonlinear scales, k_NL = k_NL,0 (1 + z)^(2 / (2 + n_s)) (Bull et al. 2015, Section 2.5)
    noise = np.where(np.sqrt(kpar**2 + kperp**2) > kmax, INF_NOISE, noise)

    return noise


def Csignal(q: ArrayLike, y: ArrayLike, cosmo: dict, expt: dict) -> np.ndarray:
    """HI signal power C_S in redshift space (Kaiser) [mK^2].

    The bias is cosmo['bHI'], as prepare_bin sets it.
    """
    if "btot" in cosmo and cosmo["btot"] != cosmo["bHI"]:
        raise ValueError("the signal uses the bias cosmo['bHI']; cosmo['btot'] differs from it")

    # Wavenumber and mu = cos(theta)
    # The dilations are aperp = D_M(fid)/D_M and apar = H/H(fid). The volume
    # factor aperp^2 apar below and the derivatives in fisher_integrands use
    # the same convention.
    kperp = cosmo["aperp"] * q / cosmo["r"]
    kpar = cosmo["apar"] * y / cosmo["rnu"]
    k = np.sqrt(kpar**2 + kperp**2)
    u2 = (kpar / k)**2
    growth_rate, growth_factor = cosmo["f"], cosmo["D"]

    # Kaiser redshift-space distortion with Gaussian nonlinear damping
    kaiser_damping = (cosmo["bHI"] + growth_rate*u2)**2 * np.exp(-u2*(k*cosmo["sigma_nl"])**2)

    # Construct signal covariance and return
    cs = kaiser_damping * (1 + cosmo["A"] * cosmo["fbao"](k)) * growth_factor**2 * cosmo["pk_nobao"](k)
    cs *= cosmo["aperp"]**2 * cosmo["apar"]
    cs = cs * cosmo["Tb"]**2 / (cosmo["r"]**2 * cosmo["rnu"])

    return cs


################################################################################
# Fisher integrands
################################################################################

def fisher_integrands(kgrid: ArrayLike, ugrid: ArrayLike, cosmo: dict, expt: dict, *,
                      paired: bool = False) -> tuple[list[np.ndarray], list[str]]:
    """Return the Fisher integrands, one row per parameter, on the (k, mu) grid.

    Each row is d ln C_S / d theta * C_S / C_tot. The parameters are, in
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
    k_nodes, mu_nodes = (np.broadcast_arrays(np.atleast_1d(kgrid), np.atleast_1d(ugrid))
            if paired else np.meshgrid(kgrid, ugrid))
    y = rnu * k_nodes * mu_nodes
    q = r * k_nodes * np.sqrt(1 - mu_nodes**2)

    # Calculate k, mu
    k = np.sqrt((aperp*q/r)**2 + (apar*y/rnu)**2)
    u2 = y**2 / (y**2 + (q * rnu/r * aperp/apar)**2)

    growth_rate, growth_factor = cosmo["f"], cosmo["D"]
    bias = cosmo["bHI"]
    cs = Csignal(q, y, cosmo, expt)
    cn = Cnoise(q, y, cosmo, expt)
    ctot = cs + cn
    fraction = cs / ctot
    amplitude = cosmo["fbao"](k) / (1 + cosmo["A"] * cosmo["fbao"](k))
    bao = cosmo["A"] * cosmo["dfbao_dk"](k) / (1 + cosmo["A"] * cosmo["fbao"](k))
    daperp_k = (aperp*q/r)**2 / (k*aperp)
    dapar_k = (apar*y/rnu)**2 / (k*apar)
    common = 2 * inverse_interpfn(growth_factor) / (cosmo["sigma_8"] * (bias + growth_rate*u2))
    deriv_list = [
        amplitude * fraction,
        -k**2 * u2 * fraction,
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
        k = np.asarray(k, dtype=float)   # the step is below single precision at k ~ 0.1
        return np.where(k <= self.cutoff, 0.0,
                        (self.fbao(k + self.step / 2) - self.fbao(k - self.step / 2)) / self.step)


# Telescope and survey inputs that must be finite and positive when they are given
POSITIVE_INPUTS = ("nu_line", "Sarea", "ttot", "dnu", "survey_dnutot", "Ndish", "Nbeam", "Ddish",
                   "Ncyl", "cyl_area", "npol", "effic", "k_nl0")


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
    volume_factor: float    # Vfac [Mpc^3], multiplies the integrals


def prepare_bin(zmin: float, zmax: float, cosmo: dict, expt: dict, cosmo_fns: tuple, kmax: float = 1.0, *,
                bao_step: float = 1e-7) -> PreparedBin:
    """Set up one redshift bin for the integration.

    ``cosmo`` holds the fiducial parameters, with ``pk_nobao`` and ``fbao``
    attached by load_power_spectrum. ``expt`` holds the telescope and survey
    parameters (see chime.py) and one baseline-density table, ``'n(d)'`` in
    meters (load_baseline_density) or ``'n(x)'`` in x (load_interferom_file),
    which becomes the interpolant n(x). ``cosmo_fns`` is (H, r, D, f) from
    background_evolution_splines. ``cosmo`` and ``expt`` are copied and filled
    in at the bin center; the BAO derivative is the direct central difference
    of step ``bao_step`` [Mpc^-1] (DirectBAODerivative). ``kmax`` [Mpc^-1] is
    the largest wavenumber of the integration. Vfac [Mpc^3] is the volume
    factor that multiplies the integrals.

    Returns (cosmo, expt, Vfac) as a PreparedBin.

    The supported model has unit fiducial dilations, aperp = apar = 1. The
    telescope inputs in POSITIVE_INPUTS and T_sys at the bin center must be
    finite and positive, the background functions must cover the bin center,
    and the power spectrum table must cover the supported modes, from the
    foreground cut to the smaller of kmax and the nonlinear scale.
    """
    if not np.isfinite([zmin, zmax]).all() or not 0 <= zmin < zmax:
        raise ValueError("redshift bounds must satisfy 0 <= zmin < zmax")
    if not np.isfinite(kmax) or not 0 < kmax:
        raise ValueError("the largest wavenumber kmax must be finite and positive")
    if not hi_bias.x[0] <= 0.5 * (zmin + zmax) <= hi_bias.x[-1]:
        raise ValueError(f"the bin center z = {0.5 * (zmin + zmax):.3f} is outside the HI bias table, "
                         f"z = {hi_bias.x[0]:g} to {hi_bias.x[-1]:g}")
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

    # Baseline density n(x): a table in meters ('n(d)') at this speed of light, or a table in x ('n(x)')
    if ("n(d)" in expt) == ("n(x)" in expt):
        raise ValueError("expt needs one baseline-density table: 'n(d)' in meters or 'n(x)' in x")
    if "n(d)" in expt:
        expt["n(x)"] = load_baseline_density(expt["n(d)"], light_speed_km_s(cosmo))
    else:
        expt["n(x)"] = load_interferom_file(expt["n(x)"])

    # Bin-center values
    cosmo["omega_HI"] = omega_HI(z)  # recorded in the full code's bin setup (tests/radiofisher)
    cosmo["bHI"] = bias_HI(z)
    cosmo["Tb"] = Tb(z, cosmo)
    cosmo["z"] = z
    cosmo["D"] = growth_factor(z)
    cosmo["f"] = growth_rate(z)
    cosmo["r"] = distance(z)
    cosmo["rnu"] = light_speed_km_s(cosmo)*(1+z)**2 / hubble(z)  # Perp/par. dist. scales
    if not np.isfinite([hubble(z), cosmo["r"], cosmo["D"], cosmo["f"]]).all():
        raise ValueError(f"the background functions do not cover the bin center z = {z:.4g}")
    if "Tsys_tot(z)" in expt and not _positive(Tsys_tot(z, expt)):
        raise ValueError(f"T_sys at z = {z:.4g} must be finite and positive")
    if {"k_nl0", "survey_dnutot"} <= expt.keys() and {"k_in_min", "k_in_max"} <= cosmo.keys():
        kfg, knl = mode_limits(cosmo, expt)
        if not cosmo["k_in_min"] <= kfg or not cosmo["k_in_max"] >= min(kmax, knl):
            raise ValueError(f"the power spectrum table, k = {cosmo['k_in_min']:.4g} to {cosmo['k_in_max']:.4g} "
                             f"Mpc^-1, does not cover the supported modes, k = {kfg:.4g} to {min(kmax, knl):.4g}")

    # Physical volume (in rad^2 Mpc^3) (note factor of nu_line in here)
    physical_volume = (expt["Sarea"] * (expt["dnutot"]/expt["nu_line"])
             * cosmo["r"]**2 * cosmo["rnu"])
    volume_factor = np.pi * physical_volume / (2 * np.pi)**3

    # fbao(k) derivative
    cosmo["dfbao_dk"] = DirectBAODerivative(cosmo["fbao"], bao_step)
    return PreparedBin(cosmo, expt, volume_factor)
