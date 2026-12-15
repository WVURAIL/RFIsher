import numpy as np
import pytest

from rfisher import forecast, residual
from rfisher.bands import channel
from rfisher.radiofisher.quadrature import quadrature_segments


def test_unit_power_is_additive_and_noise_independent():
    k, mu = np.array([0.01, 0.1, 0.5]), np.array([0, 0.5, 1])
    np.testing.assert_array_equal(residual.unit_power(k, mu, [1, 10, 100], [2, 3, 4]), np.ones(3))

def test_unit_power_does_not_depend_on_grid_density():
    integrals = []
    for order in (2, 4, 8):
        total = sum(np.dot(w, residual.unit_power(k, mu, 0, 0))
                    for k, mu, w in quadrature_segments([0, 0.25, 1], lambda k: [0, 1], order, order))
        integrals.append(total)
    np.testing.assert_allclose(integrals, 2 / 3, rtol=1e-14)

def test_prepared_residual_uses_the_unit_power(shared):
    p = forecast.prepare(channel(19), *shared)
    assert p["expt"]["P_res"] is residual.unit_power
    assert p["expt"]["dnutot"] == pytest.approx(6)


def test_temperature_normalization_matches_independent_integration(monkeypatch):
    from scipy.integrate import quad
    from scipy.interpolate import interp1d

    from rfisher.radiofisher import baofisher as rf
    from rfisher.radiofisher import instrument

    monkeypatch.setattr(rf, "Tsys_tot", lambda z, e: 55000.0)
    monkeypatch.setattr(instrument, "mode_limits", lambda c, e: (0.2, 1.0))
    c = {"r": 2*np.pi, "rnu": 3.0, "z": 0.0}
    e = {"nu_line": 1.0, "n(x)": interp1d([0, 0.3, 0.5, 0.7, 1], [1, 0, 0, 1, 1],
                                         bounds_error=False, fill_value=1e-200)}
    # Separate numerical integrals over the two supported transverse intervals.
    integral = sum(quad(lambda q: q*(np.sqrt(1-q*q)-0.2), lo, hi)[0]
                   for lo, hi in [(0.0, 0.3), (0.5, np.sqrt(0.96))])
    expected = c["r"]**2*c["rnu"]*integral/(2*np.pi**2)
    result = residual.normalization(c, e)
    assert result["mode_volume"] == pytest.approx(expected, rel=1e-11)
    assert result["power_scale"]*expected == pytest.approx(55000.0**2)
    # Interpolating the same density more finely must not change its support.
    old=e["n(x)"]
    knots=np.sort(np.r_[old.x, 0.1, 0.4, 0.6, 0.8])
    e["n(x)"]=interp1d(knots,old(knots),bounds_error=False,fill_value=1e-200)
    assert residual.normalization(c,e)["mode_volume"] == pytest.approx(expected, rel=1e-11)


def test_temperature_normalization_excludes_missing_baselines(monkeypatch):
    from scipy.interpolate import interp1d

    from rfisher.radiofisher import baofisher as rf
    from rfisher.radiofisher import instrument

    monkeypatch.setattr(rf, "Tsys_tot", lambda z, e: 55000.0)
    monkeypatch.setattr(instrument, "mode_limits", lambda c, e: (0.0, 1.0))
    c = {"r": 2*np.pi, "rnu": 3.0, "z": 0.0}
    e = {"nu_line": 1.0, "n(x)": interp1d([0.2, 0.5], [0.0, 0.0],
                                         bounds_error=False, fill_value=1e-200)}
    with pytest.raises(ValueError, match="mode volume"):
        residual.normalization(c, e)


def fisher(shared, **options):
    """F and names of channel 19 from the shared inputs."""
    cosmo, expt, fns = shared
    return forecast.channel_fisher(channel(19), cosmo=cosmo, expt=expt, fns=fns, **options)[:2]


def doubled(k, mu, cn, cs):
    return 2 * residual.unit_power(k, mu, cn, cs)


def line_of_sight(k, mu, cn, cs):
    """Power only along the line of sight, a smooth stand-in for a spectral residual."""
    return np.broadcast_to(np.asarray(mu) ** 2, np.broadcast_shapes(np.shape(k), np.shape(mu))).copy()


def test_the_response_is_linear_in_the_template(shared):
    from rfisher.tolerance import tolerance
    unit = tolerance(*fisher(shared))
    twice = tolerance(*fisher(shared, template=doubled))
    assert twice["response_dv"] == pytest.approx(2 * unit["response_dv"], rel=1e-12)
    assert twice["sigma_dv"] == unit["sigma_dv"]


def test_a_template_changes_the_bias_and_not_the_clean_forecast(shared):
    from rfisher.tolerance import tolerance
    flat = tolerance(*fisher(shared))
    radial = tolerance(*fisher(shared, template=line_of_sight))
    assert radial["sigma_dv"] == flat["sigma_dv"]
    assert radial["dilations"]["covariance"] == flat["dilations"]["covariance"]
    assert radial["response_dv"] != pytest.approx(flat["response_dv"], rel=1e-3)


def test_a_template_must_be_callable(shared):
    with pytest.raises(TypeError, match="template"):
        forecast.prepare(channel(19), *shared, template=1.0)


def test_templates_load_by_name():
    assert residual.load_template("rfisher.residual:unit_power") is residual.unit_power
    assert residual.load_template("flat") is residual.unit_power
    assert residual.template_name(residual.unit_power) == residual.MODEL
    assert residual.template_name(doubled) == f"{__name__}:doubled"
    for spec in ("rfisher.residual", ":unit_power", "rfisher.residual:"):
        with pytest.raises(ValueError):
            residual.load_template(spec)
    with pytest.raises(TypeError):
        residual.load_template("rfisher.residual:MODEL")


def test_the_normalization_stops_at_the_end_of_the_integration_range(monkeypatch):
    from scipy.interpolate import interp1d

    from rfisher.radiofisher import baofisher as rf
    from rfisher.radiofisher import instrument

    monkeypatch.setattr(rf, "Tsys_tot", lambda z, e: 55000.0)
    monkeypatch.setattr(instrument, "mode_limits", lambda c, e: (0.2, 1.0))
    c = {"r": 2*np.pi, "rnu": 3.0, "z": 0.0}
    e = {"nu_line": 1.0, "n(x)": interp1d([0, 1], [1, 1], bounds_error=False, fill_value=1e-200)}
    capped = residual.normalization(c, e, k_range=(0.0, 0.5))["mode_volume"]
    # k_par > kfg = 0.2 and |k| < 0.5 (not knl = 1): int q (sqrt(0.5^2 - q^2) - 0.2) dq over 0 < q < sqrt(0.5^2 - 0.2^2)
    expected = c["r"]**2*c["rnu"]*((0.5**3 - 0.2**3)/3 - 0.2*(0.5**2 - 0.2**2)/2)/(2*np.pi**2)
    assert capped == pytest.approx(expected, rel=1e-12)
    assert residual.normalization(c, e, k_range=(0.0, 2.0)) == residual.normalization(c, e)
    with pytest.raises(ValueError, match="foreground cut"):
        residual.normalization(c, e, k_range=(0.3, 2.0))


def narrow_shell(k, mu, cn, cs):
    """Unit power only for 0.19917 < k < 0.19924 Mpc^-1, narrower than the radial node spacing."""
    return ((k > 0.19917) & (k < 0.19924)) * residual.unit_power(k, mu, cn, cs)


def declared_shell(k, mu, cn, cs):
    return narrow_shell(k, mu, cn, cs)


declared_shell.k_breaks = (0.19917, 0.19924)
declared_shell.model = "shell 0.19917 < k < 0.19924 Mpc^-1"


@pytest.mark.parametrize("orders", [(2, 4), (4, 8), (8, 16)])
def test_declared_breakpoints_put_a_narrow_shell_in_the_quadrature(orders):
    p_missed = forecast.prepare(channel(29), template=narrow_shell)
    p = forecast.prepare(channel(29), template=declared_shell)
    volume = {}
    for name, q in (("missed", p_missed), ("declared", p)):
        volume[name] = 0.0
        for k, mu, w in forecast.quadrature_segments(q, *orders):
            assert mu.min() >= 0 and mu.max() <= 1   # the template only ever sees |mu|
            volume[name] += np.dot(w, q["expt"]["P_res"](k, mu, 0, 0))
    # 2 int k^2 dk over the shell, the full mu range doubled: exact for a polynomial with the edges as breakpoints
    assert volume["declared"] == pytest.approx(2 * (0.19924**3 - 0.19917**3) / 3, rel=1e-12)
    assert volume["missed"] == 0.0


def test_a_narrow_shell_with_breakpoints_has_a_tolerance():
    # without them every node misses the shell (test above), the response is zero and the row unbounded
    from rfisher import table
    r = table.row(channel(29), template=declared_shell, damping="local")
    assert r["a_tol"] == pytest.approx(1.66386e-7, rel=1e-5)   # as the review found with both edges inserted
    assert r["residual"]["model"] == declared_shell.model
    assert r["declaration"]["support"]["k_breaks"] == [0.19917, 0.19924]


def test_a_template_that_cannot_be_named_is_refused():
    with pytest.raises(ValueError, match="cannot name"):
        residual.template_name(lambda k, mu, cn, cs: residual.unit_power(k, mu, cn, cs))
    with pytest.raises(ValueError, match="k_breaks"):
        def bad(k, mu, cn, cs):
            return residual.unit_power(k, mu, cn, cs)
        bad.k_breaks = (float("nan"),)
        forecast.prepare(channel(19), template=bad)
