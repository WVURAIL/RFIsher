"""Quadrature measures, moving discontinuities, and direct BAO derivatives.

(Moved from RadioFisher's tests/test_quadrature.py, release 1.2.0; Academic Free License 3.0,
see src/rfisher/radiofisher/NOTICE.)
"""
import copy

import numpy as np
import pytest

from rfisher import cosmologies, telescopes
from rfisher import radiofisher as rf
from rfisher.cosmologies import pk_table_path
from rfisher.radiofisher import baofisher, quadrature, reference_grid
from rfisher.radiofisher.instrument import mode_limits
from rfisher.radiofisher.quadrature import integrate_segments, quadrature_segments
from rfisher.results import summarize_fisher

FITTED = ("A", "s_NL", "aperp", "apar", "fs8", "bs8")
DV = np.array([0, 0, 2 / 3, 1 / 3, 0, 0])   # ln alpha_V = 2/3 ln alpha_perp + 1/3 ln alpha_par


def unit_power(k, mu, cn, cs):
    return np.ones_like(k)


@pytest.fixture(scope="module")
def channel():
    """560-566 MHz, inter-cylinder baselines, one retained year and a flat additive unit residual, with the inputs
    of the review's independent values (2026-12-13): the published codes' constants and year (reference_grid)."""
    cosmo, expt = reference_grid.published(cosmologies.parameters("planck2018"), telescopes.EXPERIMENTS["chime"])
    del expt["n(x)"]
    cosmo = rf.load_power_spectrum(copy.deepcopy(cosmo), str(pk_table_path("planck2018")))
    expt = dict(expt, P_res=unit_power, **{"n(d)": str(telescopes.chime.inter_file())})
    c, e, vfac = rf.prepare_bin(expt["nu_line"] / 566 - 1, expt["nu_line"] / 560 - 1, cosmo, expt,
                                rf.background_evolution_splines(cosmo))
    return c, e, vfac, np.asarray(e["n(x)"].x)


def test_polynomial_moments_and_positive_mu_symmetry():
    segments = list(quadrature_segments([0.0, 0.2, 0.7, 1.0], lambda k: [0.0, 0.3, 1.0], 4, 3))
    k, mu, w = (np.concatenate([s[i] for s in segments]) for i in range(3))
    assert w.sum() == pytest.approx(2 / 3)
    assert (w * k**2).sum() == pytest.approx(2 / 5)
    assert (w * mu**2).sum() == pytest.approx(2 / 9)


def test_breakpoints_follow_each_radial_node():
    segments = list(quadrature_segments([0.0, 0.4, 1.0], lambda k: [0.0, k / 2, 1.0], 4, 2))
    k, mu, w = (np.concatenate([s[i] for s in segments]) for i in range(3))
    # Integrates 2*k^2*(3-k) after the angular step is integrated.
    assert (w * np.where(mu < k / 2, 1.0, 3.0)).sum() == pytest.approx(1.5)


def test_partial_positive_mu_interval():
    segments = quadrature_segments([0.0, 1.0], lambda k: [0.2, 0.8], 3, 2)
    assert sum(w.sum() for _, _, w in segments) == pytest.approx(0.4)


def test_segment_reduction_matches_independent_outer_products(monkeypatch):
    def integrands(k, mu, cosmo, expt, *, paired):
        assert paired
        return [np.ones_like(k), k, mu], ["constant", "k", "_Pres"]
    monkeypatch.setattr(baofisher, "fisher_integrands", integrands)
    segments = list(quadrature_segments([0.1, 0.3, 0.8], lambda k: [0.0, 0.4, 1.0], 3, 3))
    got, names = integrate_segments(iter(segments), {}, {}, 2.5)
    expected = np.zeros((3, 3))
    for k, mu, weight in segments:
        for kval, uval, wval in zip(k, mu, weight, strict=True):
            row = np.array([1.0, kval, uval])
            expected += wval * np.outer(row, row)
    np.testing.assert_allclose(got, 2.5 * expected, rtol=1e-14, atol=1e-14)
    assert names == ["constant", "k", "_Pres"]


def test_direct_derivative_cutoff_and_centered_rule():
    def fbao(k):
        return np.asarray(k) ** 3
    derivative = baofisher.DirectBAODerivative(fbao)
    k = np.array([0.01, 0.03, 0.031, 0.1])
    expected = np.where(k <= 0.03, 0.0, (fbao(k + 1e-7 / 2) - fbao(k - 1e-7 / 2)) / 1e-7)
    np.testing.assert_array_equal(derivative(k), expected)
    assert derivative.fbao is fbao and derivative.step == 1e-7 and derivative.cutoff == 0.03


@pytest.mark.parametrize("edges", [[0.0], [0.0, 0.0, 1.0], [1.0, 0.0], [0.0, np.nan]])
def test_invalid_radial_edges(edges):
    with pytest.raises(ValueError, match="radial_edges"):
        list(quadrature_segments(edges, lambda k: [0.0, 1.0]))


@pytest.mark.parametrize("edges", [[-0.1, 1.0], [0.0, 1.1], [0.5], [0.0, 0.0, 1.0]])
def test_invalid_angular_edges(edges):
    with pytest.raises(ValueError, match="angular_edges"):
        list(quadrature_segments([0.1, 1.0], lambda k: edges))


@pytest.mark.parametrize("order", [0, -1, 2.5, True])
def test_invalid_orders(order):
    with pytest.raises(ValueError):
        list(quadrature_segments([0.1, 1.0], lambda k: [0.0, 1.0], radial_order=order))


def test_empty_integration():
    with pytest.raises(ValueError, match="at least one"):
        integrate_segments([], {}, {}, 1.0)


@pytest.mark.parametrize("step", [0.0, -1.0, np.inf, np.nan])
def test_invalid_derivative_steps(step):
    with pytest.raises(ValueError):
        baofisher.DirectBAODerivative(lambda k: k, step)


def _segments(c, e, knots, orders, **kwargs):
    return quadrature_segments(quadrature.radial_edges(c, e, knots, **kwargs),
                               lambda k: quadrature.angular_edges(k, c, e, knots), *orders)


def test_radial_edges_hold_the_analytic_breaks(channel):
    c, e, _, knots = channel
    edges = quadrature.radial_edges(c, e, knots)
    kfg = 2 * np.pi * e["nu_line"] / (e["survey_dnutot"] * c["rnu"])
    knl = e["k_nl0"] * (1 + c["z"]) ** (2 / (2 + c["ns"]))
    assert np.isin([1e-7, 0.03, 1.0, kfg, knl], edges).all()
    template, h = np.asarray(c["fbao"].x), 1e-7 / 2
    active = template[(template + h >= 0.03) & (template - h <= 1.0)]
    assert np.isin(active - h, edges).all() and np.isin(active + h, edges).all()
    kb = 2 * np.pi * e["nu_line"] / (1 + c["z"]) * knots / c["r"]
    kb = kb[kb <= 1.0]
    assert np.isin(kb, edges).all() and np.isin(np.sqrt(kb**2 + kfg**2), edges).all()


def test_angular_edges_are_the_baseline_and_foreground_crossings(channel):
    c, e, _, knots = channel
    k = 0.1
    mu = quadrature.angular_edges(k, c, e, knots)
    kfg, _ = mode_limits(c, e)
    kb = 2 * np.pi * e["nu_line"] / (1 + c["z"]) * knots / c["r"]
    assert mu[0] == 0 and mu[-1] == 1 and kfg / k in mu
    crossings = mu[(mu > 0) & (mu < 1) & (mu != kfg / k)]
    assert crossings.size == np.count_nonzero(kb < k)
    kperp = k * np.sqrt(1 - crossings**2)
    np.testing.assert_allclose(np.sort(kperp), np.sort(kb[kb < k]), rtol=1e-12, atol=1e-15)


def test_supported_mode_volume_is_analytic(channel):
    """Weights summed over supported modes give Int 2 k^2 dk dmu = 2 Int k_perp (sqrt(k_NL^2 - k_perp^2) - k_fg)
    over the baseline support, exactly to roundoff once each break is in the quadrature.
    """
    c, e, _, knots = channel
    kfg, knl = mode_limits(c, e)
    nu = e["nu_line"] / (1 + c["z"])
    density = e["n(x)"]
    total = 0.0
    for k, mu, w in _segments(c, e, knots, (8, 1), kmax=knl):
        x = k * np.sqrt(1 - mu**2) * c["r"] / (2 * np.pi * nu)
        q, y = c["r"] * k * np.sqrt(1 - mu**2), c["rnu"] * k * mu
        supported = ((rf.Cnoise(q, y, c, e) < baofisher.INF_NOISE) & (density(x) > 0)
                     & (x >= knots[0]) & (x <= knots[-1]))
        total += w[supported].sum()
    values = density.y
    kperp = np.minimum(2 * np.pi * nu * knots / c["r"], np.sqrt(knl**2 - kfg**2))
    lo, hi = kperp[:-1], kperp[1:]
    keep = ((values[:-1] > 0) | (values[1:] > 0)) & (hi > lo)
    lo, hi = lo[keep], hi[keep]
    analytic = 2 * np.sum(((knl**2 - lo**2)**1.5 - (knl**2 - hi**2)**1.5) / 3 - kfg * (hi**2 - lo**2) / 2)
    assert total == pytest.approx(analytic, rel=1e-12)
    assert analytic == pytest.approx(0.0109471702287, rel=1e-11)   # independent value, review of 2026-12-13


def test_real_additive_run_converges_with_a_positive_response(channel):
    """The D_V response to flat additive power at two orders, against the independent angle-integral
    reference of the 2026-12-13 review (sigma 0.01543713, R 4.088815e9 per mK^2 at 16 x 32).
    """
    c, e, vfac, knots = channel
    out = []
    for orders in ((2, 4), (4, 8)):
        F, names = integrate_segments(_segments(c, e, knots, orders), c, e, vfac)
        assert names == list(FITTED) + ["_Pres"]
        d = summarize_fisher(F, names, FITTED).project(DV, ("ln_alpha_V",))
        out.append((d.sigma[0], d.bias[0] / d.sigma[0]))
    (_sigma1, r1), (sigma2, r2) = out
    assert r1 > 0 and r2 > 0
    assert abs(r2 / r1 - 1) < 1e-3
    assert r2 == pytest.approx(4.088815e9, rel=5e-5)
    assert sigma2 == pytest.approx(0.01543713, rel=2e-6)


def _mock(monkeypatch, rows):
    def integrands(k, mu, cosmo, expt, *, paired):
        return rows(k), ["x"]
    monkeypatch.setattr(baofisher, "fisher_integrands", integrands)


@pytest.mark.parametrize("k,mu,w", [([0.0, 0.1], [0.5, 0.5], [1.0, 1.0]),
                                    ([0.1 + 0j, 0.2], [0.5, 0.5], [1.0, 1.0]),
                                    ([0.1, 0.2], [0.5 + 0j, 0.5], [1.0, 1.0])])
def test_nodes_need_real_positive_k(monkeypatch, k, mu, w):
    _mock(monkeypatch, lambda k: [np.ones_like(k)])
    with pytest.raises(ValueError, match="k > 0"):
        integrate_segments([(np.array(k), np.array(mu), np.array(w))], {}, {}, 1.0)


def test_a_nonfinite_integrated_matrix_is_refused(monkeypatch):
    _mock(monkeypatch, lambda k: [np.full_like(k, np.inf)])
    with pytest.raises(ValueError, match="not finite"):
        integrate_segments([(np.array([0.1]), np.array([0.5]), np.array([1.0]))], {}, {}, 1.0)


def test_integrand_rows_must_match_the_nodes(monkeypatch):
    _mock(monkeypatch, lambda k: [np.ones(k.size + 1)])
    with pytest.raises(ValueError, match="match the quadrature nodes"):
        integrate_segments([(np.array([0.1]), np.array([0.5]), np.array([1.0]))], {}, {}, 1.0)
