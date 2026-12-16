"""Quadrature convergence, the check docs/PAPER_CODE_MAP.md names for the integration step.

A reduced version of tools/check_convergence.py (record: tools/convergence_2026-12-14.json): the standard route at
its production orders (forecast.RADIAL_ORDER, forecast.ANGULAR_ORDER) against the same route at doubled orders,
and the published code's Simpson grid (the Simpson section of radiofisher.py, 500 log k by 1500 mu) against the same
refined value.
"""

import numpy as np
import pytest

from rfisher import bands, read_table
from rfisher.bands import RedshiftBin
from rfisher.science.bao import forecast, overview
from rfisher.science.bao import radiofisher as rf
from rfisher.science.bao.tolerance import tolerance

PRODUCTION = (forecast.RADIAL_ORDER, forecast.ANGULAR_ORDER)
REFINED = (2 * forecast.RADIAL_ORDER, 2 * forecast.ANGULAR_ORDER)


def _published_grid(p):
    """The Fisher matrix of a prepared bin on the published code's Simpson grid, with its grid BAO derivative."""
    kgrid, ugrid = rf.simpson_grids()
    cosmo = dict(p["cosmo"], dfbao_dk=rf.fbao_derivative(p["cosmo"]["fbao"], kgrid))
    derivs, names = rf.fisher_integrands(kgrid, ugrid, cosmo, p["expt"])
    return p["Vfac"] * rf.integrate_fisher_elements(derivs, kgrid, ugrid), names


@pytest.fixture(scope="module")
def channel_14():
    p = forecast.prepare(bands.channel(14))
    prior = {r["channel"]: r for r in read_table()["channels"]}[14]["damping_prior_information"]
    return {
        route: tolerance(*fisher, prior)
        for route, fisher in (
            ("production", forecast.integrate(p, *PRODUCTION)),
            ("refined", forecast.integrate(p, *REFINED)),
            ("published grid", _published_grid(p)),
        )
    }


def test_doubling_the_quadrature_orders_does_not_move_the_tolerance(channel_14):
    shipped = {r["channel"]: r for r in read_table()["channels"]}[14]
    a_tol = [channel_14[route]["a_tol"] for route in ("production", "refined")]
    # Same build: doubling the orders moves a_tol by 4.9e-9 (2026-12-13). The bound is 20 times that, with no
    # absolute term, which at 2.7e-10 mK^2 would admit a 0.4% change.
    assert a_tol[1] == pytest.approx(a_tol[0], rel=1e-7, abs=0)
    # Against the table built elsewhere: the fitted BAO template moves between numpy and scipy builds, by up to
    # 3.2e-5 of a tolerance (test_table.py). The bound is three times that.
    assert a_tol[0] == pytest.approx(shipped["a_tol"], rel=1e-4, abs=0)


def test_the_published_grid_is_farther_from_the_refined_tolerance(channel_14):
    refined = channel_14["refined"]
    for key in ("sigma_dv", "response_dv", "a_tol"):
        quadrature = abs(channel_14["production"][key] / refined[key] - 1)
        grid = abs(channel_14["published grid"][key] / refined[key] - 1)
        assert quadrature < 1e-7 < grid, key


def test_the_overview_bin_converges_in_quadrature_order():
    """First Overview bin. Measured 2026-12-14: production orders 1.9e-10 from doubled orders in sigma(D_V)/D_V,
    the published grid 1.2e-2 from them (tools/convergence_2026-12-14.json). The bounds are 1e-8 and 1e-3."""
    p = forecast.prepare_named(
        RedshiftBin(*overview.overview_bins()[0]),
        cosmology=overview.OVERVIEW_COSMOLOGY,
        baselines=overview.OVERVIEW_BASELINES,
        template=None,
    )
    sigma = {
        name: overview.combine([F], names)["sigma_dv"][0]
        for name, (F, names) in (
            ("production", forecast.integrate(p, *PRODUCTION)),
            ("refined", forecast.integrate(p, *REFINED)),
            ("published grid", _published_grid(p)),
        )
    }
    assert sigma["production"] == pytest.approx(sigma["refined"], rel=1e-8, abs=0)
    assert abs(sigma["published grid"] / sigma["refined"] - 1) > 1e-3


def test_the_quadrature_matches_an_adaptive_integral_on_a_band_of_k():
    """Channel 29 over k = 0.08 to 0.12 Mpc^-1 (around its signal peak; the record covers the full range on six
    cases, tools/independent_2026-12-14.json): the production orders against nested adaptive Gauss-Kronrod
    (validation.adaptive_fisher). Over the full range the production matrix is within 3.2e-9 of it, scaled to unit
    diagonal (2026-12-14); the bound is 1e-7."""
    from rfisher.science.bao import validation

    p = forecast.prepare(bands.channel(29))
    edges = forecast.radial_edges(p)
    edges = edges[(edges >= 0.08) & (edges <= 0.12)]
    F, names = forecast.integrate_segments(
        forecast.quadrature_segments(p, *PRODUCTION, edges=edges), p["cosmo"], p["expt"], p["Vfac"]
    )
    scale = np.sqrt(np.diag(F) / p["Vfac"])
    A, adaptive_names, _ = validation.adaptive_fisher(p, edges, lambda k: forecast.angular_edges(k, p), scale)
    assert adaptive_names == names
    np.testing.assert_allclose((F - A) / (p["Vfac"] * np.outer(scale, scale)), 0, rtol=0, atol=1e-7)
