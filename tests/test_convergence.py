"""Quadrature convergence, the check docs/PAPER_CODE_MAP.md names for the integration step.

A reduced version of tools/check_convergence.py (record: tools/convergence_2026-12-14.json): the standard route at
its production orders against the same route at doubled orders, and the published code's Simpson grid
(radiofisher/reference_grid.py, 500 log k by 1500 mu) against the same refined value.
"""
import numpy as np
import pytest

from rfisher import bands, forecast, inputs, overview, read_table
from rfisher.radiofisher import baofisher, reference_grid
from rfisher.tolerance import tolerance


def _published_grid(p):
    """The Fisher matrix of a prepared bin on the published code's Simpson grid, with its grid BAO derivative."""
    kgrid, ugrid = reference_grid.grids()
    cosmo = dict(p["cosmo"], dfbao_dk=reference_grid.fbao_derivative(p["cosmo"]["fbao"], kgrid))
    derivs, names = baofisher.fisher_integrands(kgrid, ugrid, cosmo, p["expt"])
    return p["Vfac"] * reference_grid.integrate_fisher_elements(derivs, kgrid, ugrid), names


@pytest.fixture(scope="module")
def channel_14():
    p = forecast.prepare(bands.channel(14))
    prior = {r["channel"]: r for r in read_table()["channels"]}[14]["damping_prior_information"]
    return {route: tolerance(*fisher, prior) for route, fisher in (
        ("production", forecast.integrate(p, 8, 16)), ("refined", forecast.integrate(p, 16, 32)),
        ("published grid", _published_grid(p)))}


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


def test_the_overview_bin_converges_and_the_published_grid_does_not():
    """First Overview bin. Measured 2026-12-14: production orders 1.9e-10 from doubled orders in sigma(D_V)/D_V,
    the published grid 1.2e-2 from them (tools/convergence_2026-12-14.json). The bounds are 1e-8 and 1e-3."""
    zmin, zmax = overview.overview_bins()[0]
    cosmo = inputs.cosmology(overview.OVERVIEW_COSMOLOGY)
    expt = inputs.experiment(baselines="all")
    c, e, vfac = baofisher.prepare_bin(zmin, zmax, cosmo, expt, inputs.background(cosmo), forecast.K_RANGE[1],
                                       bao_step=forecast.STEP)
    p = {"cosmo": c, "expt": e, "Vfac": vfac, "knots": np.genfromtxt(e["n(x)_file"])[:, 0]}
    sigma = {name: overview.combine([F], names)["sigma_dv"][0] for name, (F, names) in (
        ("production", forecast.integrate(p, 8, 16)), ("refined", forecast.integrate(p, 16, 32)),
        ("published grid", _published_grid(p)))}
    assert sigma["production"] == pytest.approx(sigma["refined"], rel=1e-8, abs=0)
    assert abs(sigma["published grid"] / sigma["refined"] - 1) > 1e-3
