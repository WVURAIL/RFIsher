"""The finite-amplitude search for the power limit (limits.py).

The rules of the search are checked on a model with a known shift; one fit of the channel-21 search, and with
RFISHER_SLOW=1 the whole search of channels 21 and 29 and the control 37, against the dissertation's record
(tests/data/power_limits_6358b525.json).

The record's fits searched for each minimum on a GPU and evaluated the objective, gradient, Hessian and Newton
step at it on the CPU; here the search runs on the CPU. The L-BFGS-B search stops within its tolerance of a minimum
of a piecewise-smooth objective, so the two end at slightly different points: the shifts at the limits agree to
3e-7 of an error (bound 1e-6), and inside the search, where two starts can end in nearby minima, to 7e-4 (the
starts are expected to agree within 0.01). The finite model itself (its modes, Fisher matrix, sigma_dv and a_tol)
is the same computation and agrees exactly on the machine of record (RFISHER_EXACT=1). The power limit is a
fraction times the table's a_tol, so it agrees exactly whenever every accept or reject decision does, as it does.
"""

import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pytest

from rfisher import cosmologies
from rfisher.bands import Band, channel
from rfisher.science.bao import limits

RECORD = json.loads((Path(__file__).parent / "data" / "power_limits_6358b525.json").read_text())
EXACT = bool(os.environ.get("RFISHER_EXACT"))
RTOL = 0 if EXACT else 1e-7  # the forecast between builds, as test_shared.py
# the first, well-conditioned fit of a search, in errors and in the clean errors of each parameter: L-BFGS-B stops
# at a scaled gradient of 1e-9, so on another build the ends move by a few 1e-9 (2.5e-15 on the machine of record)
FIT = 1e-7
LIMIT = 1e-6  # the fitted shift at a limit, in errors
SLOW = pytest.mark.skipif(not os.environ.get("RFISHER_SLOW"), reason="a full search takes 10 to 40 min; RFISHER_SLOW=1")


def options():
    """The saved P(k) split, so that other NumPy and SciPy builds give the forecast of record (test_cosmologies)."""
    return {} if EXACT else {"cosmo": cosmologies.cosmology(frozen=True)}


# --- the rules, on a model whose shift is known: Delta ln D_V / sigma = (a / a_c)^2, a_c set by the orders


class Known:
    """A stand-in for FiniteBAOModel: every fit is converged, interior and positive definite."""

    def __init__(self, crossing, sigma):
        self.crossing, self.sigma = crossing, sigma
        self.theta0, self.linear_shift, self.scale = np.ones(6), np.zeros(6), np.ones(6)

    def fit(self, power, start):
        return {
            "strength": power,
            "theta": self.theta0.tolist(),
            "objective": 0.0,
            "log_dv_shift": self.sigma * (power / self.crossing) ** 2,
            "active_bounds": [],
            "minimum_scaled_curvature_eigenvalue": 1.0,
            "newton_step": [0.0] * 6,
            "edm": 0.0,
        }


def patched(monkeypatch, crossings, sigma=0.01):
    """search_limit on Known models: crossings maps the orders to a_c (in units of the reference tolerance)."""
    built = []

    def model(band, orders, **_):
        built.append(tuple(orders))
        return Known(crossings[tuple(orders)], sigma)

    monkeypatch.setattr(limits, "finite_model", model)
    return built


def test_search_bisects_the_crossing_and_refits_the_limit(monkeypatch):
    built = patched(monkeypatch, {(2, 4): 0.3, (4, 8): 0.302, (8, 16): 0.3025})
    r = limits.search_limit(Band(0, 500.0, 506.0), 1.0, 0.01)
    lo, hi = r["bracket"]
    assert built == [(2, 4), (4, 8), (8, 16)]  # (4, 8) moves the shift by 0.013 errors, (8, 16) by 0.0033
    assert r["boundary_reason"] == "finite_bias_crossing" and lo < 0.3 <= hi and r["fraction"] == lo
    assert (hi - lo) / lo <= limits.BRACKET or r["bracket_end_shift_difference_over_sigma"] <= limits.END_SHIFTS
    assert [f["fraction_of_reference_tolerance"] for f in r["scan"][:6]] == list(limits.GRID[:6])
    assert r["power_limit_mK2"] == lo and r["orders"] == [8, 16] and r["order_change_over_sigma"] < 0.005
    assert r["orders_converged"] is True
    assert r["bias_over_sigma"] == pytest.approx((lo / 0.3025) ** 2, rel=1e-14)
    assert r["bias_at_limit_over_sigma"] == pytest.approx((lo / 0.3025) ** 2, rel=1e-14)
    assert r["refused_by_refits"] == []


def test_a_power_a_refit_rejects_gives_way_to_the_accepted_power_below(monkeypatch):
    patched(monkeypatch, {(2, 4): 0.3, (4, 8): 0.29, (8, 16): 0.29})
    r = limits.search_limit(Band(0, 500.0, 506.0), 1.0, 0.01)
    assert r["refused_by_refits"] and all(x["fraction"] > 0.29 for x in r["refused_by_refits"])
    assert r["fraction"] < 0.29 and limits.accepted(r["refits"][-1], 0.01)


def test_refits_that_end_at_the_last_orders_still_changing_say_so(monkeypatch):
    """The refits stop at (32, 16), the largest that fit in memory, and return the fit there whatever it changed by."""
    built = patched(monkeypatch, {(2, 4): 3.0, (4, 8): 2.5, (8, 16): 2.2, (16, 32): 2.0, (32, 16): 1.8})
    r = limits.search_limit(Band(0, 500.0, 506.0), 1.0, 0.01)
    assert built == [(2, 4), (4, 8), (8, 16), (16, 32), (32, 16)]
    assert r["boundary_reason"] == "reaches_a_tol" and r["orders"] == [32, 16]
    assert r["order_change_over_sigma"] == pytest.approx(1 / 1.8**2 - 1 / 2.0**2) and r["orders_converged"] is False
    ladder = limits.fit_ladder(Band(0, 500.0, 506.0), 1.0, 1.0, 0.01, np.ones(6))
    assert ladder["orders"] == [32, 16] and ladder["accepted"] and ladder["orders_converged"] is False


def test_a_limit_below_the_grid_is_an_error_that_says_so(monkeypatch):
    """The first fraction passes at the coarse orders and every refit rejects it: no sampled power is left."""
    patched(monkeypatch, {(2, 4): 0.012, (4, 8): 0.005})
    with pytest.raises(ValueError, match=r"refit at orders \(4, 8\) rejects 0.01 of zeta a_tol .* below the grid"):
        limits.search_limit(Band(0, 500.0, 506.0), 1.0, 0.01)


def test_zeta_scales_the_reference_and_the_criterion(monkeypatch):
    patched(monkeypatch, {(2, 4): 10.0, (4, 8): 10.0})
    r = limits.search_limit(Band(0, 500.0, 506.0), 2.0, 0.01, zeta=0.5)
    assert r["boundary_reason"] == "reaches_a_tol" and r["fraction"] == 1.0 and r["bracket"] == [1.0, None]
    assert r["reference_tolerance"] == 1.0 and r["power_limit_mK2"] == 1.0
    stop = {"selected": {"active_bounds": [], "log_dv_shift": 0.006}, "minimum_scaled_curvature_eigenvalue": 1.0}
    assert limits.stop_reason(dict(stop, convergence={"newton_step_dv_over_sigma": 0.0}), 0.01, 0.5) == (
        "finite_bias_crossing"
    )
    assert limits.stop_reason(dict(stop, convergence={"newton_step_dv_over_sigma": 0.0}), 0.01, 1.0) is None


# --- against the record


def test_one_fit_of_the_channel_21_search():
    """The first fraction of the channel-21 search at orders (2, 4), from its three starts."""
    point = RECORD["fit_point"]
    m = limits.finite_model(
        channel(21), tuple(point["orders"]), damping_information=point["damping_information"], **options()
    )
    model = point["model"]
    assert len(m.k) == model["retained_nodes"]
    np.testing.assert_allclose(m.theta0, model["theta0"], rtol=RTOL, atol=0)
    np.testing.assert_allclose(m.linear_shift, model["linear_shift_per_mK2"], rtol=RTOL * 10, atol=0)
    assert m.sigma_dv == pytest.approx(model["sigma_dv"], rel=RTOL, abs=0)
    assert m.a_tol == pytest.approx(model["a_tol"], rel=RTOL * 10, abs=0)
    sigma = point["reference_sigma"]
    r = limits.fit_power(m, point["fraction"], point["reference_tolerance"], sigma)
    for got, want in zip(r["starts"], point["starts"], strict=True):
        assert got["start"] == want["start"]
        assert got["log_dv_shift"] / sigma == pytest.approx(want["log_dv_shift"] / sigma, abs=FIT)
        # 1e-8: SciPy's CODATA edition moves the model, and with it the objective, by about 1e-9
        assert got["objective"] == pytest.approx(want["objective"], rel=1e-8)
        np.testing.assert_allclose((np.array(got["theta"]) - want["theta"]) / m.scale, 0, rtol=0, atol=FIT)
    # the three starts end at one minimum, so which is kept is a tie broken by roundoff: compare the kept fit
    assert r["selected"]["objective"] == min(f["objective"] for f in r["starts"])
    kept = next(f for f in point["starts"] if f["start"] == point["selected"])
    assert r["selected"]["log_dv_shift"] / sigma == pytest.approx(kept["log_dv_shift"] / sigma, abs=FIT)
    assert r["minimum_scaled_curvature_eigenvalue"] == pytest.approx(point["minimum_scaled_curvature_eigenvalue"], 1e-6)
    assert r["convergence"]["newton_step_dv_over_sigma"] < limits.STEP
    assert limits.accepted(r, sigma)


def search(c):
    return limits.channel_limit(c, **options())


@pytest.fixture(scope="module")
def searched():
    """The three searches, one process each."""
    with ProcessPoolExecutor(3) as pool:
        return dict(zip((21, 29, 37), pool.map(search, (21, 29, 37)), strict=True))


@SLOW
@pytest.mark.parametrize("c", [21, 29, 37])
def test_searched_limit_of_record(searched, c):
    """Channels 21 and 37 stop at a one-error crossing, and 37 after a refit at (4, 8) rejects its first limit."""
    r, want = searched[c], RECORD["searched"][str(c)]
    assert r["power_limit_mK2"] == want["power_limit_mK2"]
    assert r["fraction"] == want["fraction"] and r["bracket"] == want["bracket"]
    assert r["boundary_reason"] == want["boundary_reason"] and r["bisections"] == want["bisections"]
    assert r["orders"] == want["orders"]
    assert r["bias_over_sigma"] == pytest.approx(want["bias_over_sigma"], abs=LIMIT)
    assert bool(r["refused_by_refits"]) == (c == 37)


@SLOW
@pytest.mark.parametrize("c", [21, 37])
def test_power_limit_and_bias_at_limit_where_the_search_binds(searched, c):
    """b_c, the smallest magnitude over the refits (4, 8) and (8, 16), where the searched limit is the power limit."""
    want = RECORD["shared"]["channels"][str(c)]
    assert want["binds"] == "searched_limit"
    assert searched[c]["power_limit_mK2"] == RECORD["power_limits_mK2"][str(c)]
    assert [r["orders"] for r in searched[c]["refits"]] == [[4, 8], [8, 16]]
    assert searched[c]["bias_at_limit_over_sigma"] == pytest.approx(want["bias_at_limit"]["over_sigma"], abs=LIMIT)


@SLOW
def test_fit_at_the_shared_tolerance_of_channel_29(searched):
    """Channel 29's power limit is its shared tolerance; the fit there, refit through (8, 16), gives its bias."""
    want = RECORD["shared"]["channels"]["29"]
    power = RECORD["power_limits_mK2"]["29"]
    row = limits._row(29)
    accepted = [f for f in searched[29]["scan"] if limits.accepted(f, row["sigma_dv"])]
    seed = max((f for f in accepted if f["power_mK2"] <= power), key=lambda f: f["power_mK2"])
    assert seed["power_mK2"] == want["seed"]["strength"]
    r = limits.fit_ladder(
        channel(29),
        power,
        row["a_tol"],
        row["sigma_dv"],
        seed["selected"]["theta"],
        damping_information=row["damping_prior_information"],
        through=(8, 16),
        **options(),
    )
    assert r["accepted"] and [f["orders"] for f in r["refits"]] == [[4, 8], [8, 16]]
    for f in r["refits"]:
        expected = want["bias_at_limit"]["by_orders"][str(f["orders"])]
        assert f["finite_bias_over_sigma"] == pytest.approx(expected, abs=LIMIT)
    assert r["bias_over_sigma"] == pytest.approx(want["bias_over_sigma"], abs=LIMIT)
    assert r["bias_at_limit_over_sigma"] == pytest.approx(want["bias_at_limit"]["over_sigma"], abs=LIMIT)
