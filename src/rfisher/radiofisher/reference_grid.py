# Part of rfisher.radiofisher, derived from RadioFisher (P. Bull and P. G. Ferreira, 2013-2014) and modified
# (see NOTICE). Licensed under the Academic Free License version 3.0 (LICENSE in this directory).
"""Validation reference: the integration grid of the published RadioFisher code.

This is not a forecast route. Every forecast in RFIsher, the CHIME Overview
reproduction included, integrates with the segmented quadrature
(rfisher.forecast). This module keeps the Simpson grid of RadioFisher at commit
ae723f7 and of the published CHIME pipeline (the chime-update branch at
99a80dd): 500 log-spaced k by 1500 uniform mu samples, with the BAO
derivative interpolated on the k grid. Its only use is to compare like with
like against numbers those codes produced: the fixture
tests/radiofisher/data/reference_ae723f7.json (on a 121 x 201 grid) and runs of
the published pipeline. It is not exported from rfisher.radiofisher, and no
command reaches it.

Those codes also used other inputs than RFIsher: c = 300000 km/s, the 21 cm
frequency 1420.406 MHz, a brightness prefactor of 188 mK, a channel width of
0.390 MHz, a year of 365 days and RadioFisher's CHIME baseline table in x
(data/nx_CHIME_800.dat, made with that c). published() applies them to a
cosmology and an experiment; the fixture tests and published_overview() use
it, and these values appear nowhere else in RFIsher.

published_overview() repeats the CHIME Overview reproduction on this grid, the
like-for-like comparison with the published pipeline.

(Phil Bull & Pedro G. Ferreira, 2013--2014; cut to the CHIME path in 2026)
"""
import itertools
from collections.abc import Callable
from pathlib import Path

import numpy as np
import scipy.integrate
import scipy.interpolate
from numpy.typing import ArrayLike
from scipy.constants import hour, mega

from .baofisher import fisher_integrands, prepare_bin

# The published codes' speed of light [km/s], 21 cm rest frequency [MHz], brightness prefactor [mK], CHIME channel
# width [MHz], year [h] and CHIME baseline table (all pairs, in x).
PUBLISHED_LIGHT_SPEED_KM_S = 300000.0
PUBLISHED_NU21_MHZ = 1420.406
PUBLISHED_BRIGHTNESS_PREFACTOR_MK = 188
PUBLISHED_CHANNEL_WIDTH_MHZ = 0.390
PUBLISHED_YEAR_HOURS = 8760.0
PUBLISHED_DENSITY = Path(__file__).parents[1] / "data" / "nx_CHIME_800.dat"

# Samples in k and mu for the Simpson integration in fisher(). Both counts are even, and scipy's
# rule for an even count changed in 1.11, so this grid gives one set of numbers only on scipy >= 1.11.
NSAMP_K = 500
NSAMP_U = 1500


def fbao_derivative(fbao: Callable[[np.ndarray], np.ndarray], kgrid: ArrayLike,
                    kref: tuple[float, float] = (3e-2, 4.5e-1)) -> scipy.interpolate.interp1d:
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
    dfbao_dk = (fbao(kgrid + 0.5*dk) - fbao(kgrid - 0.5*dk)) / dk

    # The derivative is set to zero for k <= kref[0] and at the next grid
    # point, which removes the sharp edge at the low-k end of the template.
    low = kgrid <= kref[0]
    if low.any():
        dfbao_dk[low] = 0.0
        next_index = np.flatnonzero(low).max() + 1
        if next_index < kgrid.size:
            dfbao_dk[next_index] = 0.0

    # Interpolate
    idfbao_dk = scipy.interpolate.interp1d(kgrid, dfbao_dk, kind="linear",
                                           bounds_error=False, fill_value=0.0)
    return idfbao_dk


def grids(kmin: float = 1e-7, kmax: float = 1.0) -> tuple[np.ndarray, np.ndarray]:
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
        F[i, j] = F[j, i] = integrate_grid(k_row**2 * derivs[i]*derivs[j], kgrid, ugrid)
    return F


def fisher(zmin: float, zmax: float, cosmo: dict, expt: dict, cosmo_fns: tuple, kmin: float = 1e-7,
           kmax: float = 1.0) -> tuple[np.ndarray, list[str]]:
    """Fisher matrix for one redshift bin [zmin, zmax] on the Simpson grid.

    The arguments are those of baofisher.prepare_bin, with the k range of the
    grid [Mpc^-1].

    Returns (F, paramnames).
    """
    kgrid, ugrid = grids(kmin, kmax)
    cosmo, expt, volume_factor = prepare_bin(zmin, zmax, cosmo, expt, cosmo_fns, kmax)
    cosmo["dfbao_dk"] = fbao_derivative(cosmo["fbao"], kgrid)
    derivs, paramnames = fisher_integrands(kgrid, ugrid, cosmo, expt)
    F = volume_factor * integrate_fisher_elements(derivs, kgrid, ugrid)
    if not np.isfinite(F).all():
        raise ValueError("the Fisher matrix is not finite")
    return F, paramnames


def published(cosmo: dict, expt: dict) -> tuple[dict, dict]:
    """Copies of a cosmology and an experiment with the published codes' inputs (above): one year of 365 days.

    Build the background from the returned cosmology (background_evolution_splines reads its speed of light).
    """
    expt = {key: value for key, value in expt.items() if key not in ("n(d)", "n(x)")}
    expt.update({"nu_line": PUBLISHED_NU21_MHZ, "dnu": PUBLISHED_CHANNEL_WIDTH_MHZ, "n(x)": str(PUBLISHED_DENSITY),
                 "ttot": PUBLISHED_YEAR_HOURS * hour * mega})
    cosmo = dict(cosmo, light_speed_km_s=PUBLISHED_LIGHT_SPEED_KM_S,
                 brightness_prefactor_mK=PUBLISHED_BRIGHTNESS_PREFACTOR_MK)
    return cosmo, expt


def published_overview(bins=None, cosmology: str = "planck2018") -> dict:
    """The CHIME Overview reproduction on the published code's grid: per-bin sigma(D_V)/D_V and sigma(f sigma_8).

    Each bin is fisher() with the Overview's inputs (Planck 2018 by default) and the published constants and
    baseline table (published()), and the bins are combined jointly with s_NL shared, as rfisher.overview.forecast
    combines them. This is a validation helper for comparisons with the published pipeline, which integrates on
    this grid; RFIsher's own reproduction is rfisher.overview.forecast, on the segmented quadrature.
    """
    from rfisher import cosmologies, overview, telescopes  # the backend does not depend on the package at import

    bins = overview.overview_bins() if bins is None else list(bins)
    cosmo, expt = published(cosmologies.cosmology(cosmology), telescopes.experiment(baselines="all"))
    background = cosmologies.background(cosmo)
    results = [fisher(zmin, zmax, cosmo, expt, background) for zmin, zmax in bins]
    return overview.combine([F for F, _ in results], results[0][1])

