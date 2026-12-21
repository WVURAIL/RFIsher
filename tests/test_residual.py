import numpy as np
import pytest

from rfisher import residual, rfi
from rfisher.bands import Band, channel
from rfisher.science.bao import forecast
from rfisher.science.bao.forecast import segments

DTV, DTV_MODEL = rfi.entry("dtv").template, "dtv-coherent-flat-channel-v1"


def test_unit_power_is_additive_and_noise_independent():
    k, mu = np.array([0.01, 0.1, 0.5]), np.array([0, 0.5, 1])
    np.testing.assert_array_equal(residual.unit_power(k, mu, [1, 10, 100], [2, 3, 4]), np.ones(3))


def test_unit_power_does_not_depend_on_grid_density():
    integrals = []
    for order in (2, 4, 8):
        total = sum(
            np.dot(w, residual.unit_power(k, mu, 0, 0))
            for k, mu, w in segments([0, 0.25, 1], lambda k: [0, 1], order, order)
        )
        integrals.append(total)
    np.testing.assert_allclose(integrals, 2 / 3, rtol=1e-14)


def test_prepared_residual_uses_the_unit_power(shared):
    p = forecast.prepare(channel(19), *shared)
    assert p["expt"]["P_res"] is residual.unit_power
    assert p["expt"]["dnutot"] == pytest.approx(6)


def test_temperature_normalization_matches_independent_integration(monkeypatch):
    from scipy.integrate import quad
    from scipy.interpolate import interp1d

    from rfisher.science.bao import radiofisher as rf

    monkeypatch.setattr(rf, "system_temperature", lambda z, e: 55000.0)
    monkeypatch.setattr(rf, "mode_limits", lambda c, e: (0.2, 1.0))
    c = {"r": 2 * np.pi, "rnu": 3.0, "z": 0.0}
    e = {
        "nu_line": 1.0,
        "n(x)": interp1d([0, 0.3, 0.5, 0.7, 1], [1, 0, 0, 1, 1], bounds_error=False, fill_value=1e-200),
    }
    # Separate numerical integrals over the two supported transverse intervals.
    integral = sum(
        quad(lambda q: q * (np.sqrt(1 - q * q) - 0.2), lo, hi)[0] for lo, hi in [(0.0, 0.3), (0.5, np.sqrt(0.96))]
    )
    expected = c["r"] ** 2 * c["rnu"] * integral / (2 * np.pi**2)
    result = residual.normalization(c, e)
    assert result["mode_volume"] == pytest.approx(expected, rel=1e-11)
    assert result["power_scale"] * expected == pytest.approx(55000.0**2)
    # Interpolating the same density more finely must not change its support.
    old = e["n(x)"]
    knots = np.sort(np.r_[old.x, 0.1, 0.4, 0.6, 0.8])
    e["n(x)"] = interp1d(knots, old(knots), bounds_error=False, fill_value=1e-200)
    assert residual.normalization(c, e)["mode_volume"] == pytest.approx(expected, rel=1e-11)


def test_temperature_normalization_excludes_missing_baselines(monkeypatch):
    from scipy.interpolate import interp1d

    from rfisher.science.bao import radiofisher as rf

    monkeypatch.setattr(rf, "system_temperature", lambda z, e: 55000.0)
    monkeypatch.setattr(rf, "mode_limits", lambda c, e: (0.0, 1.0))
    c = {"r": 2 * np.pi, "rnu": 3.0, "z": 0.0}
    e = {"nu_line": 1.0, "n(x)": interp1d([0.2, 0.5], [0.0, 0.0], bounds_error=False, fill_value=1e-200)}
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
    from rfisher.science.bao.tolerance import tolerance

    unit = tolerance(*fisher(shared))
    twice = tolerance(*fisher(shared, template=doubled))
    assert twice["response_dv"] == pytest.approx(2 * unit["response_dv"], rel=1e-12)
    assert twice["sigma_dv"] == unit["sigma_dv"]


def test_a_template_changes_the_bias_and_not_the_clean_forecast(shared):
    from rfisher.science.bao.tolerance import tolerance

    flat = tolerance(*fisher(shared))
    radial = tolerance(*fisher(shared, template=line_of_sight))
    assert radial["sigma_dv"] == flat["sigma_dv"]
    assert radial["dilations"]["covariance"] == flat["dilations"]["covariance"]
    assert radial["response_dv"] != pytest.approx(flat["response_dv"], rel=1e-3)


def test_a_template_must_be_callable(shared):
    with pytest.raises(TypeError, match="template"):
        forecast.prepare(channel(19), *shared, template=1.0)


def test_templates_are_recorded_by_name():
    assert residual.template_name(residual.unit_power) == residual.MODEL
    assert residual.template_name(doubled) == f"{__name__}:doubled"


def test_the_normalization_stops_at_the_end_of_the_integration_range(monkeypatch):
    from scipy.interpolate import interp1d

    from rfisher.science.bao import radiofisher as rf

    monkeypatch.setattr(rf, "system_temperature", lambda z, e: 55000.0)
    monkeypatch.setattr(rf, "mode_limits", lambda c, e: (0.2, 1.0))
    c = {"r": 2 * np.pi, "rnu": 3.0, "z": 0.0}
    e = {"nu_line": 1.0, "n(x)": interp1d([0, 1], [1, 1], bounds_error=False, fill_value=1e-200)}
    capped = residual.normalization(c, e, k_range=(0.0, 0.5))["mode_volume"]
    # k_par > kfg = 0.2 and |k| < 0.5 (not knl = 1): int q (sqrt(0.5^2 - q^2) - 0.2) dq over 0 < q < sqrt(0.5^2 - 0.2^2)
    expected = c["r"] ** 2 * c["rnu"] * ((0.5**3 - 0.2**3) / 3 - 0.2 * (0.5**2 - 0.2**2) / 2) / (2 * np.pi**2)
    assert capped == pytest.approx(expected, rel=1e-12)
    assert residual.normalization(c, e, k_range=(0.0, 2.0)) == residual.normalization(c, e)
    with pytest.raises(ValueError, match="foreground cut"):
        residual.normalization(c, e, k_range=(0.3, 2.0))


def narrow_shell(k, mu, cn, cs):
    """Unit power only for 0.19945 < k < 0.19952 Mpc^-1, narrower than the radial node spacing."""
    return ((k > 0.19945) & (k < 0.19952)) * residual.unit_power(k, mu, cn, cs)


def declared_shell(k, mu, cn, cs):
    return narrow_shell(k, mu, cn, cs)


declared_shell.k_breaks = (0.19945, 0.19952)
declared_shell.model = "shell 0.19945 < k < 0.19952 Mpc^-1"


@pytest.mark.parametrize("orders", [(2, 4), (4, 8), (8, 16)])
def test_declared_breakpoints_put_a_narrow_shell_in_the_quadrature(orders):
    p_missed = forecast.prepare(channel(29), template=narrow_shell)
    p = forecast.prepare(channel(29), template=declared_shell)
    volume = {}
    for name, q in (("missed", p_missed), ("declared", p)):
        volume[name] = 0.0
        for k, mu, w in forecast.quadrature_segments(q, *orders):
            assert mu.min() >= 0 and mu.max() <= 1  # the template only ever sees |mu|
            volume[name] += np.dot(w, q["expt"]["P_res"](k, mu, 0, 0))
    # 2 int k^2 dk over the shell, the full mu range doubled: exact for a polynomial with the edges as breakpoints
    assert volume["declared"] == pytest.approx(2 * (0.19952**3 - 0.19945**3) / 3, rel=1e-12)
    assert volume["missed"] == 0.0


def test_a_narrow_shell_with_breakpoints_has_a_tolerance():
    # without them every node misses the shell (test above), the response is zero and the row unbounded
    from rfisher.science.bao import table

    r = table.row(channel(29), template=declared_shell, damping="local")
    assert r["a_tol"] == pytest.approx(1.67607e-7, rel=1e-5)  # both edges inserted
    assert r["residual"]["model"] == declared_shell.model
    assert r["declaration"]["support"]["k_breaks"] == [0.19945, 0.19952]


def test_a_template_that_cannot_be_named_is_refused():
    with pytest.raises(ValueError, match="cannot name"):
        residual.template_name(lambda k, mu, cn, cs: residual.unit_power(k, mu, cn, cs))
    with pytest.raises(ValueError, match="k_breaks"):

        def bad(k, mu, cn, cs):
            return residual.unit_power(k, mu, cn, cs)

        bad.k_breaks = (float("nan"),)
        forecast.prepare(channel(19), template=bad)


def test_the_dtv_template_is_bound_to_its_channel(shared):
    p = forecast.prepare(channel(29), *shared, template=DTV)
    c, e, bound = p["cosmo"], p["expt"], p["expt"]["P_res"]
    assert bound.depth_mpc == pytest.approx(c["rnu"] * 6.0 / e["nu_line"], rel=1e-14)
    assert residual.template_name(DTV) == DTV_MODEL
    assert residual.unit_mean(DTV) and residual.unit_mean(residual.unit_power)
    with pytest.raises(TypeError, match="depends on the channel"):
        DTV(np.ones(2), np.ones(2), 0.0, 0.0)
    # a table with several workers pickles the template
    import pickle

    copy = pickle.loads(pickle.dumps(DTV))
    assert copy.model == DTV_MODEL and residual.unit_mean(copy)
    assert copy.bind(c, e, forecast.K_RANGE).amplitude == bound.amplitude


def test_a_constant_spectrum_transforms_to_the_analytic_sinc_squared(shared):
    """The coherent transform of a level spectrum across the channel against sinc^2(k_par * depth / 2), at k_par
    off the table and at the sinc's zeros."""
    p = forecast.prepare(channel(29), *shared)
    bound = DTV.bind(p["cosmo"], p["expt"], forecast.K_RANGE)
    k_par = np.r_[np.linspace(0, 1, 100003), 2 * np.pi * np.arange(1, 8) / bound.depth_mpc]
    analytic = bound.amplitude * np.sinc(k_par * bound.depth_mpc / (2 * np.pi)) ** 2
    # 6.9e-10 of the amplitude on channels 14 to 37, CHIME and CHORD (2026-12-15)
    np.testing.assert_allclose(bound(k_par, np.ones_like(k_par), 0, 0), analytic, rtol=0, atol=2e-9 * bound.amplitude)


def test_a_triangular_spectrum_transforms_to_sinc_to_the_fourth(shared):
    """A level falling linearly to zero at the band edges, given as a table: the transform of a triangle of half
    width depth/2 is a sinc^2, so its power is sinc^4(k_par * depth / 4)."""
    p = forecast.prepare(channel(29), *shared)
    nu = np.linspace(-3, 3, 241)
    template = residual.spectrum((nu, 1 - np.abs(nu) / 3), coherent=True)
    bound = template.bind(p["cosmo"], p["expt"], forecast.K_RANGE)
    k_par = np.linspace(0, 1, 20001)
    analytic = bound.amplitude * np.sinc(k_par * bound.depth_mpc / (4 * np.pi)) ** 4
    np.testing.assert_allclose(bound(k_par, np.ones_like(k_par), 0, 0), analytic, rtol=0, atol=2e-9 * bound.amplitude)


def test_a_spectrum_file_is_read_and_checked(shared, tmp_path):
    p = forecast.prepare(channel(29), *shared)
    c, e = p["cosmo"], p["expt"]
    nu = np.linspace(-3, 3, 61)
    path = tmp_path / "level.txt"
    np.savetxt(path, np.column_stack((nu, np.full_like(nu, 7.0))))
    from_file = residual.spectrum(path, coherent=True).bind(c, e, forecast.K_RANGE)
    k_par = np.linspace(0, 1, 1001)
    np.testing.assert_allclose(
        from_file(k_par, 1.0, 0, 0), DTV.bind(c, e, forecast.K_RANGE)(k_par, 1.0, 0, 0), rtol=1e-12, atol=1e-15
    )
    np.savetxt(path, np.column_stack((nu[5:], np.ones(56))))
    with pytest.raises(ValueError, match="not the band"):
        residual.spectrum(path, coherent=True).bind(c, e, forecast.K_RANGE)
    coarse = np.linspace(-3, 3, 7)
    with pytest.raises(ValueError, match="too coarse"):
        residual.spectrum((coarse, np.ones(7)), coherent=True).bind(c, e, forecast.K_RANGE)


def test_a_noise_like_spectrum_is_the_flat_template(tmp_path):
    assert residual.spectrum(lambda nu: 1 + nu**2, coherent=False) is residual.unit_power
    with pytest.raises(OSError):
        residual.spectrum(tmp_path / "missing.txt", coherent=False)


def _line(sigma, area=0.6, offset=-2.69):
    """A level of one across the channel and a Gaussian line at the ATSC pilot holding 10% of the total."""
    return lambda nu: 1 + area * np.exp(-0.5 * ((nu - offset) / sigma) ** 2) / (sigma * np.sqrt(2 * np.pi))


def _line_power(k_par, scale, sigma, area=0.6, offset=-2.69, width=6.0):
    x = np.asarray(k_par) * scale
    shelf = np.where(x == 0, width, 2 * np.sin(x * width / 2) / np.where(x == 0, 1, x))
    transform = shelf + area * np.exp(1j * x * offset - (x * sigma) ** 2 / 2)
    return np.abs(transform) ** 2 / (width + area) ** 2


@pytest.mark.parametrize("sigma", [0.01, 0.001])
def test_a_narrow_line_goes_in_as_a_table(sigma):
    """A function must be smooth on the scale of the quadrature nodes (0.047 MHz pieces here): a 0.01 MHz line
    passes, a 0.001 MHz line is refused as a function and is right as a table, whose rows are piece edges."""
    scale, width, k_max = 8.355, 6.0, 1.0  # CHIME's channel 29
    k_par = np.linspace(0, k_max, 5001)
    exact = _line_power(k_par, scale, sigma)
    if sigma >= 0.01:
        computed = residual.coherent_power(_line(sigma), width, scale, k_max)(k_par)
        np.testing.assert_allclose(computed, exact, rtol=0, atol=1e-7)
    else:
        with pytest.raises(ValueError, match="as a table"):
            residual.coherent_power(_line(sigma), width, scale, k_max)
    rows = np.unique(np.r_[np.linspace(-3, 3, 1201), -2.69 + np.linspace(-10, 10, 401) * sigma])
    computed = residual.coherent_power((rows, _line(sigma)(rows)), width, scale, k_max)(k_par)
    np.testing.assert_allclose(computed, exact, rtol=0, atol=1e-6)


def test_a_piece_of_a_spectrum_has_the_width_of_the_piece():
    """A level spectrum on a part of its channel is a top hat of that part's depth, wherever the part lies, and
    bound to another band it keeps that depth instead of taking the band's width."""
    scale, k_max = 8.355, 0.5  # CHIME's channel 29
    k_par = np.linspace(0, k_max, 801)
    for low, high in ((-3.0, 3.0), (-3.0, 1.0), (0.5, 3.0)):
        power = residual.coherent_power(residual.level, 6.0, scale, k_max, (low, high))(k_par)
        np.testing.assert_allclose(power, np.sinc(k_par * scale * (high - low) / (2 * np.pi)) ** 2, rtol=0, atol=1e-9)
    whole = residual.coherent_power(residual.level, 6.0, scale, k_max)(k_par)
    np.testing.assert_array_equal(whole, residual.coherent_power(residual.level, 6.0, scale, k_max, (-3.0, 3.0))(k_par))
    rows = np.linspace(-3.0, 1.0, 401)  # a table of the piece alone covers the piece and not the channel
    residual.coherent_power((rows, np.ones_like(rows)), 6.0, scale, k_max, (-3.0, 1.0))
    with pytest.raises(ValueError, match="not the band, -3 to 3"):
        residual.coherent_power((rows, np.ones_like(rows)), 6.0, scale, k_max)
    with pytest.raises(ValueError, match="lower to a higher offset"):
        residual.coherent_power(residual.level, 6.0, scale, k_max, (1.0, 1.0))
    wide = forecast.prepare(Band(0, 546.0, 568.0))  # a band 22 MHz wide
    cosmo, expt = wide["cosmo"], wide["expt"]
    bound = DTV.bind(cosmo, expt, forecast.K_RANGE)
    piece = DTV.piece(-3.0, 3.0).bind(cosmo, expt, forecast.K_RANGE)
    per_mhz = cosmo["rnu"] / expt["nu_line"]
    assert bound.depth_mpc == pytest.approx(22.0 * per_mhz) and piece.depth_mpc == pytest.approx(6.0 * per_mhz)
    assert piece.model == bound.model == DTV_MODEL and DTV.span is None


@pytest.mark.parametrize("telescope", ["chime", "chord"])
def test_the_dtv_template_has_unit_mean_over_the_supported_modes(telescope):
    """The supported modes of normalization (on a dish, from the cut at one diameter): a vanishing depth gives
    amplitude 1, and the bound template averages to one over an independent grid of that volume."""
    from rfisher import telescopes

    p = forecast.prepare(channel(29), expt=telescopes.experiment(telescope=telescope), template=DTV)
    c, e, bound = p["cosmo"], p["expt"], p["expt"]["P_res"]
    narrow = DTV.bind(c, dict(e, dnutot=1e-9), forecast.K_RANGE)
    assert narrow.amplitude == pytest.approx(1, rel=1e-12)
    kfg, knl, lo, hi = residual._support(c, e, forecast.K_RANGE)
    n = 3000
    k_par = kfg + (np.arange(n) + 0.5) * (knl - kfg) / n
    k_perp = (np.arange(n) + 0.5) * hi.max() / n
    inside = ((k_perp[:, None] >= lo) & (k_perp[:, None] <= hi)).any(axis=1)
    kk = np.hypot(k_par[None, :], k_perp[:, None])
    weight = k_perp[:, None] * inside[:, None] * (kk <= knl)
    mean = (weight * bound(kk, k_par[None, :] / kk, 0.0, 0.0)).sum() / weight.sum()
    assert mean == pytest.approx(1, rel=2e-3)


def test_a_vanishing_channel_width_returns_the_flat_template(shared):
    p = forecast.prepare(channel(29), *shared)
    flat, names = forecast.integrate(p)
    p["expt"]["P_res"] = DTV.bind(p["cosmo"], dict(p["expt"], dnutot=1e-9), forecast.K_RANGE)
    narrow, same = forecast.integrate(p)
    assert same == names
    np.testing.assert_allclose(narrow, flat, rtol=1e-9, atol=0)


@pytest.mark.parametrize("telescope, damping", [("chime", "survey"), ("chord", "local")])
def test_the_table_command_runs_the_dtv_template(tmp_path, telescope, damping):
    from rfisher.cli import main
    from rfisher.science.bao.table import read_table

    args = ["--telescope", telescope, "--damping", damping, "--template", "dtv", "--channels", "29"]
    main(["table", "--out", str(tmp_path), *args, "--workers", "1"])
    t = read_table(tmp_path / "channel_table.json")
    assert t["inputs"]["residual"] == DTV_MODEL
    assert t["inputs"]["strength_normalization"] == residual.NORMALIZATION
    (row,) = t["channels"]
    assert row["a_tol"] > 0 and row["normalization"]["power_scale"] > 0
