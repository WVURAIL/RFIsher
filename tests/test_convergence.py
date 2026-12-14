"""Quadrature convergence of the tolerance, the check docs/PAPER_CODE_MAP.md names for the integration step."""
import pytest

from rfisher import bands, forecast, read_table
from rfisher.tolerance import tolerance


def test_doubling_the_quadrature_orders_does_not_move_the_tolerance():
    p = forecast.prepare(bands.channel(14))
    shipped = {r["channel"]: r for r in read_table()["channels"]}[14]
    a_tol = []
    for radial_order, angular_order in ((8, 16), (16, 32)):
        F, names = forecast.integrate(p, radial_order, angular_order)
        a_tol.append(tolerance(F, names, shipped["damping_prior_information"])["a_tol"])
    # Same build: doubling the orders moves a_tol by 4.9e-9 (2026-12-13). The bound is 20 times that, with no
    # absolute term, which at 2.7e-10 mK^2 would admit a 0.4% change.
    assert a_tol[1] == pytest.approx(a_tol[0], rel=1e-7, abs=0)
    # Against the table built elsewhere: the fitted BAO template moves between numpy and scipy builds, by up to
    # 3.2e-5 of a tolerance (test_table.py). The bound is three times that.
    assert a_tol[0] == pytest.approx(shipped["a_tol"], rel=1e-4, abs=0)
