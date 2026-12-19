"""Check the finite covariance model against independent signal and score identities."""

import copy

import numpy as np
import pytest

from rfisher import bands
from rfisher.science.bao import forecast
from rfisher.science.bao import radiofisher as rf
from rfisher.science.bao.nonlinear import PARAMETERS, FiniteBAOModel, check_conventions


@pytest.fixture(scope="module")
def model():
    # Channel 29, the worked example. With RFIsher's constants, channel 14's distance response on this coarse grid is
    # small (near a sign change), so its a_tol is large: 1e-4 of it already moves s_NL by 0.8, and 1e-2 of it drives
    # s_NL to its bound, where the unconstrained Newton step of the last test does not apply.
    p = forecast.prepare(bands.channel(29))
    c, e = p["cosmo"], p["expt"]
    theta = check_conventions(p)
    kval = np.linspace(0.0351, 0.2493, 39)
    uval = np.linspace(0.053, 0.947, 23)
    k, mu = np.meshgrid(kval, uval)
    ds, names = rf.fisher_integrands(kval, uval, c, e)
    q, y = c["r"] * k * np.sqrt(1 - mu**2), c["rnu"] * k * mu
    cs, cn = rf.signal_power(q, y, c, e), rf.noise_power(q, y, c, e)
    sf = cs / (cs + cn)
    deriv = np.stack([ds[names.index(n)].ravel() for n in PARAMETERS], axis=1)
    m = FiniteBAOModel(
        k.ravel(),
        mu.ravel(),
        np.ones(k.size),
        sf.ravel(),
        np.asarray(ds[-1]).ravel(),
        deriv,
        theta,
        c["fbao"].x,
        c["fbao"].y,
    )
    return m, p


def test_finite_signal_matches_radiofisher_when_dilation_fixed(model):
    m, p = model
    changed = m.theta0.copy()
    changed[[0, 1, 4, 5]] *= [1.2, 1.3, 0.9, 1.1]
    c = copy.deepcopy(p["cosmo"])
    c.update(
        A=changed[0],
        sigma_nl=np.sqrt(changed[1]),
        f=changed[4] / (c["D"] * c["sigma_8"]),
        bHI=changed[5] / (c["D"] * c["sigma_8"]),
    )
    q = c["r"] * m.k * np.sqrt(1 - m.mu2)
    y = c["rnu"] * m.k * m.mu
    direct = rf.signal_power(q, y, c, p["expt"]) / rf.signal_power(q, y, p["cosmo"], p["expt"])
    np.testing.assert_allclose(m.signal_ratio(changed), direct, rtol=2e-14)
    np.testing.assert_allclose(m.signal_ratio(m.theta0), 1, rtol=2e-14)


def test_all_six_derivatives_match_declared_fisher(model):
    m, _ = model
    check = m.derivative_check()
    assert max(check["numeric_relative_l2"]) < 1e-3
    assert max(check["piecewise_gradient_relative_l2"]) < 1e-3


def test_expected_likelihood_score_and_clean_hessian(model):
    m, _ = model
    value, gradient = m.objective(m.theta0, 0)
    assert abs(value) < 1e-20
    np.testing.assert_allclose(gradient, 0, atol=1e-16)
    _, gradient = m.objective(m.theta0, 1e-10)
    np.testing.assert_allclose(gradient, -1e-10 * m.bias_row, rtol=1e-6, atol=1e-16)
    numeric = np.empty((6, 6))
    for i in range(6):
        step = 1e-7 * max(abs(m.theta0[i]), 0.1)
        hi, lo = m.theta0.copy(), m.theta0.copy()
        hi[i] += step
        lo[i] -= step
        numeric[:, i] = (m.objective(hi, 0)[1] - m.objective(lo, 0)[1]) / (2 * step)
    scale = np.sqrt(np.diag(m.fisher))
    assert np.max(np.abs((numeric - m.fisher) / np.outer(scale, scale))) < 1e-3


def test_finite_objective_gradient_and_nonlinearity(model):
    m, _ = model
    theta = m.theta0.copy()
    theta[[0, 1, 4, 5]] *= [1.1, 0.8, 1.02, 1.03]
    theta[2:4] = [1.0031, 0.9973]
    value, grad = m.objective(theta, 1e-10)
    for i in range(6):
        step = 1e-8 * max(abs(theta[i]), 0.1)
        hi, lo = theta.copy(), theta.copy()
        hi[i] += step
        lo[i] -= step
        numeric = (m.objective(hi, 1e-10)[0] - m.objective(lo, 1e-10)[0]) / (2 * step)
        assert numeric == pytest.approx(grad[i], rel=1e-4, abs=1e-8)
    linear = 1 + (m.derivatives @ (theta - m.theta0)) / np.maximum(m.signal_fraction, 1e-250)
    assert np.max(np.abs(m.signal_ratio(theta) - linear)) > 1e-3
    assert np.isfinite(value)


def test_nonphysical_signal_and_negative_strength_refused(model):
    m, _ = model
    theta = m.theta0.copy()
    theta[1] = -1
    with pytest.raises(ValueError):
        m.signal_ratio(theta)
    with pytest.raises(ValueError):
        m.objective(m.theta0, -1)


def test_zero_signal_corner_has_finite_covariance_gradient(model):
    m, _ = model
    theta = m.theta0.copy()
    theta[4:] = 0
    value, gradient = m.objective(theta, 1e-10)
    assert np.isfinite(value) and np.isfinite(gradient).all()


def test_local_exact_hessian_matches_gradient_difference(model):
    m, _ = model
    theta = m.theta0.copy()
    theta[[0, 1, 4, 5]] *= [1.1, 0.8, 1.02, 1.03]
    theta[2:4] = [1.0031, 0.9973]
    H = m.curvature(theta, 1e-10)
    numeric = np.empty((6, 6))
    for i in range(6):
        step = 1e-8 * max(abs(theta[i]), 0.1)
        hi, lo = theta.copy(), theta.copy()
        hi[i] += step
        lo[i] -= step
        numeric[:, i] = (m.objective(hi, 1e-10)[1] - m.objective(lo, 1e-10)[1]) / (2 * step)
    scale = np.sqrt(np.diag(m.fisher))
    assert np.max(np.abs((numeric - H) / np.outer(scale, scale))) < 1e-3


def test_the_fit_matches_first_order_at_a_small_strength(model):
    """The real optimizer, not a replaced one: at 1e-4 of the tolerance the fit is the linear shift."""
    m, _ = model
    strength = 1e-4 * m.a_tol
    first_order = -strength * (2 * m.linear_shift[2] + m.linear_shift[3]) / 3
    # a_tol is the strength that moves log D_V by one standard error in first order
    assert abs(first_order) == pytest.approx(1e-4 * m.sigma_dv, rel=1e-12)
    fit = m.fit(strength)
    assert fit["optimizer_success"] and fit["active_bounds"] == []
    assert fit["log_dv_shift"] == pytest.approx(first_order, rel=5e-3)


def test_scaled_boundary_roundoff_stays_in_physical_domain(model, monkeypatch):
    """The channel-30 damping bound reconstructed as -7e-15 before clipping."""
    from types import SimpleNamespace

    original, _ = model
    m = copy.copy(original)
    m.scale = original.scale.copy()
    m.scale[1] = 1.4991148605697757
    assert m.theta0[1] + m.scale[1] * (-m.theta0[1] / m.scale[1]) < 0

    def at_damping_bound(fun, start, **kwargs):
        point = start.copy()
        point[1] = kwargs["bounds"][1][0]
        value, gradient = fun(point)
        assert np.isfinite(value) and np.isfinite(gradient).all()
        return SimpleNamespace(x=point, success=True, message="test boundary", nit=1, nfev=1)

    monkeypatch.setattr("rfisher.science.bao.nonlinear.minimize", at_damping_bound)
    fitted = m.fit(1e-10)
    assert fitted["theta"][1] == 0
    assert PARAMETERS[1] in fitted["active_bounds"]


@pytest.fixture(scope="module")
def with_prior(model):
    import dataclasses

    m, _ = model
    information = 10 * m.fisher[1, 1]
    return m, dataclasses.replace(m, damping_information=information), information


def test_damping_prior_enters_the_fisher_matrix_and_linear_shift(with_prior):
    m, mp, information = with_prior
    added = mp.fisher - m.fisher
    expected = np.zeros((6, 6))
    expected[1, 1] = information
    np.testing.assert_allclose(added, expected, atol=1e-9 * information)
    np.testing.assert_allclose(mp.linear_shift, np.linalg.solve(mp.fisher, mp.bias_row), rtol=1e-8)
    assert abs(mp.linear_shift[1]) < abs(m.linear_shift[1])


def test_damping_prior_objective_gradient_and_hessian(with_prior):
    _, mp, _ = with_prior
    theta = mp.theta0.copy()
    theta[[0, 1, 4, 5]] *= [1.1, 0.8, 1.02, 1.03]
    theta[2:4] = [1.0031, 0.9973]
    _, grad = mp.objective(theta, 1e-10)
    H = mp.curvature(theta, 1e-10)
    numeric_hessian = np.empty((6, 6))
    for i in range(6):
        step = 1e-8 * max(abs(theta[i]), 0.1)
        hi, lo = theta.copy(), theta.copy()
        hi[i] += step
        lo[i] -= step
        numeric = (mp.objective(hi, 1e-10)[0] - mp.objective(lo, 1e-10)[0]) / (2 * step)
        assert numeric == pytest.approx(grad[i], rel=1e-4, abs=1e-8)
        numeric_hessian[:, i] = (mp.objective(hi, 1e-10)[1] - mp.objective(lo, 1e-10)[1]) / (2 * step)
    scale = np.sqrt(np.diag(mp.fisher))
    assert np.max(np.abs((numeric_hessian - H) / np.outer(scale, scale))) < 1e-3
    # at the fiducial the prior adds nothing
    assert mp.objective(mp.theta0, 0)[0] == pytest.approx(0, abs=1e-20)


@pytest.mark.parametrize("information", [-1.0, np.nan, np.inf])
def test_an_invalid_damping_prior_is_refused(model, information):
    import dataclasses

    m, _ = model
    with pytest.raises(ValueError, match="damping_information"):
        dataclasses.replace(m, damping_information=information)


def test_the_fit_records_its_shift_curvature_and_newton_step_at_full_precision(model):
    import dataclasses

    m, _ = model
    mo = dataclasses.replace(m, orders=(4, 8))
    strength = 1e-2 * m.a_tol
    fit = mo.fit(strength)
    assert fit["orders"] == [4, 8]
    assert fit["dv_shift_over_sigma"] == fit["log_dv_shift"] / mo.sigma_dv  # unrounded
    H = mo.curvature(np.array(fit["theta"]), strength)
    delta = -np.linalg.solve(H, np.array(fit["gradient"]))
    assert fit["newton_step"] == delta.tolist()
    assert fit["edm"] == pytest.approx(-np.array(fit["gradient"]) @ delta / 2, rel=1e-12)
    assert fit["minimum_scaled_curvature_eigenvalue"] > 0 and abs(fit["newton_step_dv_over_sigma"]) < 1e-3
    assert m.fit(strength)["orders"] is None


def test_the_model_owns_its_arrays(model):
    import dataclasses

    m, _ = model
    k = m.k.copy()
    copy_ = dataclasses.replace(m, k=k)
    k[:] = 0.5  # the caller's array changes; the model keeps its own
    assert np.array_equal(copy_.k, m.k)
    with pytest.raises(ValueError, match="read-only"):
        m.k[0] = 1.0
    with pytest.raises(ValueError, match="read-only"):
        m.derivatives[0, 0] = 1.0


@pytest.mark.parametrize(
    "field, value, message",
    [
        ("weight", np.ones(1), "one length"),
        ("derivatives", np.ones((3, 6)), "derivatives"),
        ("template_k", None, "strictly increasing"),
        ("mu", None, "real"),
    ],
)
def test_inconsistent_model_arrays_are_refused(model, field, value, message):
    import dataclasses

    m, _ = model
    if field == "template_k":
        value = m.template_k[::-1].copy()
    if field == "mu":
        value = m.mu + 1j
    with pytest.raises(ValueError, match=message):
        dataclasses.replace(m, **{field: value})


def test_every_method_refuses_a_negative_strength(model):
    m, _ = model
    for method in (m.objective, m.curvature):
        with pytest.raises(ValueError, match="strength"):
            method(m.theta0, -1.0)
    with pytest.raises(ValueError, match="strength"):
        m.fit(-1.0)
    with pytest.raises(ValueError, match="start"):
        m.fit(1e-12, start=m.theta0[:5])
