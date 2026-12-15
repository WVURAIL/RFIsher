# Part of rfisher.radiofisher, derived from RadioFisher (P. Bull and P. G. Ferreira, 2013-2014) and modified
# (see NOTICE). Licensed under the Academic Free License version 3.0 (LICENSE in this directory).
"""Validation reference: the integration grid of the published RadioFisher code.

This is not a forecast route. Every forecast in RFIsher, the CHIME Overview
reproduction included, integrates with the segmented quadrature
(quadrature.py). This module keeps the Simpson grid of RadioFisher at commit
ae723f7 and of the published CHIME pipeline (the chime-update branch at
99a80dd): 500 log-spaced k by 1500 uniform mu samples, with the BAO
derivative interpolated on the k grid. Its only use is to compare like with
like against numbers those codes produced: the fixture
tests/radiofisher/data/reference_ae723f7.json (on a 121 x 201 grid) and runs of
the published pipeline. It is not exported from rfisher.radiofisher, and no
command reaches it.

published_overview() repeats the CHIME Overview reproduction on this grid, the
like-for-like comparison with the published pipeline.

(Phil Bull & Pedro G. Ferreira, 2013--2014; cut to the CHIME path in 2026)
"""
import numpy as np
import scipy.integrate
import scipy.interpolate

from .baofisher import fisher_integrands, prepare_bin

# Samples in k and mu for the Simpson integration in fisher(). Both counts are even, and scipy's
# rule for an even count changed in 1.11, so this grid gives one set of numbers only on scipy >= 1.11.
NSAMP_K = 500
NSAMP_U = 1500


def fbao_derivative(fbao, kgrid, kref=(3e-2, 4.5e-1)):
    """
    Calculate the first derivative of the fbao(k) function.

    Parameters
    ----------

    fbao : function
        Callable function (usually an interpolation fn.) for fbao(k).

    kgrid : array_like
        Array of k values on which the integral will be computed.

    kref : array_like, size 2
        k range for which f_bao(k) was defined.
    """
    # Calculate dfbao/dk using central difference technique
    # (Sets lowest-k values to zero since P(k) not defined there)
    # The step is far below single precision at k ~ 0.1, so the grid is promoted first.
    kgrid = np.asarray(kgrid, dtype=float)
    dk = 1e-7
    dfbao_dk = (fbao(kgrid + 0.5*dk) - fbao(kgrid - 0.5*dk)) / dk

    # The derivative is set to zero for k <= kref[0] and at the next grid
    # point, which removes the sharp edge at the low-k end of the template.
    idxs = np.where(kgrid <= kref[0])
    if len(idxs[0]) > 0:
        dfbao_dk[idxs] = 0.
        next_index = np.max(idxs) + 1
        if next_index < kgrid.size:
            dfbao_dk[next_index] = 0.

    # Interpolate
    idfbao_dk = scipy.interpolate.interp1d( kgrid, dfbao_dk, kind='linear',
                                            bounds_error=False, fill_value=0. )
    return idfbao_dk


def grids(kmin=1e-7, kmax=1.0):
    """The (k, mu) sample points: NSAMP_K logarithmic in k, NSAMP_U uniform in mu from -1 to 1."""
    if not np.isfinite([kmin, kmax]).all() or not 0 < kmin < kmax:
        raise ValueError("wavenumber bounds must satisfy 0 < kmin < kmax")
    ugrid = np.linspace(-1., 1., NSAMP_U) # N.B. Order of integ. limits is correct
    kgrid = np.logspace(np.log10(kmin), np.log10(kmax), NSAMP_K)
    return kgrid, ugrid


def integrate_grid(integrand, kgrid, ugrid):
    """
    Integrate over a 2D grid of sample points using the Simpson rule.
    """
    Ik = scipy.integrate.simpson(integrand, x=ugrid, axis=0)
    return scipy.integrate.simpson(Ik, x=kgrid)


def integrate_fisher_elements(derivs, kgrid, ugrid):
    """
    Construct a Fisher matrix by performing the integrals for each element and
    populating a matrix with the results.
    """
    Nparams = len(derivs)
    K = np.asarray(kgrid)[None, :]

    # Loop through matrix elements, performing the appropriate integral for each
    F = np.zeros((Nparams, Nparams))
    for i in range(Nparams):
        for j in range(i, Nparams):
            F[i, j] = F[j, i] = integrate_grid(K**2. * derivs[i]*derivs[j], kgrid, ugrid)
    return F


def fisher(zmin, zmax, cosmo, expt, cosmo_fns, kmin=1e-7, kmax=1.0):
    """
    Fisher matrix for one redshift bin [zmin, zmax] on the Simpson grid.

    The arguments are those of baofisher.prepare_bin, with the k range of the grid.

    Returns (F, paramnames).
    """
    kgrid, ugrid = grids(kmin, kmax)
    cosmo, expt, Vfac = prepare_bin(zmin, zmax, cosmo, expt, cosmo_fns, kmax)
    cosmo['dfbao_dk'] = fbao_derivative(cosmo['fbao'], kgrid)
    derivs, paramnames = fisher_integrands(kgrid, ugrid, cosmo, expt)
    F = Vfac * integrate_fisher_elements(derivs, kgrid, ugrid)
    if not np.isfinite(F).all():
        raise ValueError("the Fisher matrix is not finite")
    return F, paramnames


def published_overview(bins=None, cosmology: str = "planck2018") -> dict:
    """The CHIME Overview reproduction on the published code's grid: per-bin sigma(D_V)/D_V and sigma(f sigma_8).

    Each bin is fisher() with the Overview's inputs (all baselines, Planck 2018 by default), and the bins are
    combined jointly with s_NL shared, as rfisher.overview.forecast combines them. This is a validation helper
    for comparisons with the published pipeline, which integrates on this grid; RFIsher's own reproduction is
    rfisher.overview.forecast, on the segmented quadrature.
    """
    from rfisher import inputs, overview  # the backend does not depend on the package at import

    bins = overview.overview_bins() if bins is None else list(bins)
    cosmo = inputs.cosmology(cosmology)
    expt = inputs.experiment(baselines="all")
    background = inputs.background(cosmo)
    results = [fisher(zmin, zmax, cosmo, expt, background) for zmin, zmax in bins]
    return overview.combine([F for F, _ in results], results[0][1])

