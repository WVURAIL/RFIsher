"""The forecast reproduces the full RadioFisher code at commit ae723f7, and the
residual hook behaves as documented. (Moved from RadioFisher's tests/test_forecast.py,
release 1.2.0; Academic Free License 3.0, see src/rfisher/radiofisher/NOTICE.)

The matrices are integrated on the grid of the full code (reference_grid), to
compare like with like; the forecast itself integrates with the segmented
quadrature. The reference was recorded with numpy 2.3.5 and scipy 1.18.0, where this code
reproduces it exactly. The fit of the smooth spectrum amplifies roundoff, and on
the reduced 121 x 201 grid other builds differ from the reference by up to
1.0046e-8 relative (NumPy 1 builds, in the A-bs8 cross term; review of
2026-12-13), so the matrix comparisons allow 3e-8.
"""
import copy
import json
from pathlib import Path

import numpy as np
import pytest
import scipy.integrate
from scipy.constants import hour, mega

from rfisher import radiofisher as rf
from rfisher.inputs import pk_table_path
from rfisher.radiofisher import baofisher as bf
from rfisher.radiofisher import reference_grid
from rfisher.radiofisher.instrument import LIGHT_SPEED_KM_S, mode_limits

DATA = Path(__file__).parent / "data"
REFERENCE = json.loads((DATA / "reference_ae723f7.json").read_text())
PK = pk_table_path("planck2018")   # the P(k) table of the reference (RadioFisher's tests/data/pk_planck2018.dat)
ZMIN, ZMAX = 1.20, 1.25
FITTED = ["A", "s_NL", "aperp", "apar", "fs8", "bs8"]
RTOL_REFERENCE = 3e-8   # cross-build spread on the reduced grid (module docstring)


def shelf(k, u, cn, cs):
    return cn * 1e-3 * (k < 0.2) * (1 + u)


@pytest.fixture(scope="module")
def inputs():
    """The full code's inputs: its constants and baseline table (reference_grid.published)."""
    cosmo, expt = reference_grid.published(rf.chime.cosmo, rf.chime.CHIME)
    cosmo = rf.load_power_spectrum(copy.deepcopy(cosmo), str(PK))
    fns = rf.background_evolution_splines(cosmo)
    expt = copy.deepcopy(expt)
    expt["ttot"] = 8760.0 * hour * mega
    return cosmo, expt, fns


@pytest.fixture
def small_grid(monkeypatch):
    monkeypatch.setattr(reference_grid, "NSAMP_K", 121)
    monkeypatch.setattr(reference_grid, "NSAMP_U", 201)


@pytest.mark.parametrize("label,pres", [("scalar", 0.25), ("callable", shelf)])
def test_fisher_matches_the_full_code(inputs, small_grid, label, pres):
    cosmo, expt, fns = inputs
    F, names = reference_grid.fisher(ZMIN, ZMAX, cosmo, dict(expt, P_res=pres), fns)
    assert names == FITTED + ["_Pres"]
    ref = REFERENCE[label]
    expected_names = list(ref["names"])
    expected_names[3] = "s_NL"  # the reference file names this variance row sigma_NL
    ix = [expected_names.index(n) for n in names]
    np.testing.assert_allclose(F, np.array(ref["F"])[np.ix_(ix, ix)], rtol=RTOL_REFERENCE, atol=0)


def test_bin_setup_matches_the_full_code(inputs):
    cosmo, expt, fns = inputs
    c, e, volume_factor = rf.prepare_bin(ZMIN, ZMAX, cosmo, expt, fns)
    for key, value in REFERENCE["setup"].items():
        got = e[key] if key == "dnutot" else c[key]
        assert got == pytest.approx(value, rel=1e-13), key
    assert volume_factor > 0


def test_integrands_match_the_full_code(inputs, small_grid):
    cosmo, expt, fns = inputs
    c, e, *_ = rf.prepare_bin(ZMIN, ZMAX, cosmo, dict(expt, P_res=shelf), fns)
    c["dfbao_dk"] = reference_grid.fbao_derivative(c["fbao"], reference_grid.grids()[0])   # as it was recorded
    ref = REFERENCE["integrands"]
    rows, names = rf.fisher_integrands(np.array(ref["k"]), np.array(ref["u"]), c, e)
    expected_names = list(ref["names"])
    expected_names[3] = "s_NL"  # the reference file names this variance row sigma_NL
    ix = [expected_names.index(n) for n in names]
    assert names == FITTED + ["_Pres"]
    np.testing.assert_allclose(np.asarray(rows), np.array(ref["D"])[ix], rtol=RTOL_REFERENCE, atol=1e-300)


def test_residual_never_enters_the_covariance(inputs, small_grid):
    """The residual changes only the '_Pres' row and column of F."""
    cosmo, expt, fns = inputs
    clean, names = reference_grid.fisher(ZMIN, ZMAX, cosmo, expt, fns)
    dirty, dnames = reference_grid.fisher(ZMIN, ZMAX, cosmo, dict(expt, P_res=shelf), fns)
    assert dnames == names + ["_Pres"]
    np.testing.assert_array_equal(dirty[:-1, :-1], clean)


def test_bias_is_linear_in_the_residual(inputs, small_grid):
    cosmo, expt, fns = inputs
    one, _ = reference_grid.fisher(ZMIN, ZMAX, cosmo, dict(expt, P_res=0.1), fns)
    two, _ = reference_grid.fisher(ZMIN, ZMAX, cosmo, dict(expt, P_res=0.2), fns)
    np.testing.assert_allclose(two[:-1, -1], 2 * one[:-1, -1], rtol=1e-12)


def test_noise_cuts(inputs):
    cosmo, expt, fns = inputs
    c, e, *_ = rf.prepare_bin(ZMIN, ZMAX, cosmo, expt, fns)
    kfg = 2 * np.pi * e["nu_line"] / (e["survey_dnutot"] * c["rnu"])
    knl = e["k_nl0"] * (1 + c["z"]) ** (2 / (2 + c["ns"]))
    q = np.array([[c["r"] * 0.05, c["r"] * 0.05, c["r"] * 0.05]])
    y = np.array([[c["rnu"] * kfg / 2, c["rnu"] * 0.05, c["rnu"] * 2 * knl]])
    cn = rf.Cnoise(q, y, c, e)
    assert cn[0, 0] == bf.INF_NOISE and cn[0, 2] == bf.INF_NOISE
    assert 0 < cn[0, 1] < bf.INF_NOISE


def test_an_unknown_mode_is_refused(inputs):
    cosmo, expt, fns = inputs
    c, e, *_ = rf.prepare_bin(ZMIN, ZMAX, cosmo, expt, fns)
    with pytest.raises(ValueError, match="interferometer modes"):
        rf.Cnoise(np.ones((1, 1)), np.ones((1, 1)), c, dict(e, mode="dish"))


def test_paired_nodes_match_cartesian_grid(inputs):
    cosmo, expt, fns = inputs
    c, e, *_ = rf.prepare_bin(ZMIN, ZMAX, cosmo, dict(expt, P_res=shelf), fns)
    k, mu = np.array([0.04, 0.09, 0.15]), np.array([0.0, 0.3, 0.7, 1.0])
    grid, names = rf.fisher_integrands(k, mu, c, e)
    kk, mm = np.meshgrid(k, mu)
    paired, paired_names = rf.fisher_integrands(kk.ravel(), mm.ravel(), c, e, paired=True)
    assert paired_names == names
    np.testing.assert_array_equal(paired, np.asarray(grid).reshape(len(names), -1))
    scalar, _ = rf.fisher_integrands(k[0], mu[1], c, e, paired=True)
    np.testing.assert_array_equal(np.asarray(scalar)[:, 0], np.asarray(grid)[:, 1, 0])


def test_s_nl_is_the_damping_variance_derivative(inputs):
    cosmo, expt, fns = inputs
    c, e, *_ = rf.prepare_bin(ZMIN, ZMAX, cosmo, expt, fns)
    k, mu = np.array([0.04, 0.09]), np.array([0.3, 0.7])
    derivs, names = rf.fisher_integrands(k, mu, c, e)
    kk, mm = np.meshgrid(k, mu)
    q, y = c["r"] * kk * np.sqrt(1 - mm**2), c["rnu"] * kk * mm
    step = 1e-3  # step in the damping variance sigma_nl^2
    high = dict(c, sigma_nl=np.sqrt(c["sigma_nl"]**2 + step))
    low = dict(c, sigma_nl=np.sqrt(c["sigma_nl"]**2 - step))
    total = rf.Csignal(q, y, c, e) + rf.Cnoise(q, y, c, e)
    numeric = (rf.Csignal(q, y, high, e) - rf.Csignal(q, y, low, e)) / (2 * step * total)
    np.testing.assert_allclose(derivs[names.index("s_NL")], numeric, rtol=1e-8)


def test_the_reference_grid_integrates_a_separable_polynomial():
    k = np.linspace(0, 2, 7)
    mu = np.linspace(-1, 1, 9)
    integrand = mu[:, None]**2 * k[None, :]**2
    assert reference_grid.integrate_grid(integrand, k, mu) == pytest.approx(16 / 9)


def test_bao_derivative_grid_entirely_below_cutoff():
    k = np.linspace(0.001, 0.02, 7)
    derivative = reference_grid.fbao_derivative(lambda nodes: nodes**2, k)
    np.testing.assert_array_equal(derivative(k), 0)


@pytest.mark.parametrize("bounds", [(1.3, 1.2), (1.2, 1.2), (-1, 1), (0, np.nan)])
def test_invalid_redshift_bin_is_refused(inputs, bounds):
    cosmo, expt, fns = inputs
    with pytest.raises(ValueError, match="redshift bounds"):
        rf.prepare_bin(*bounds, cosmo, expt, fns)


@pytest.mark.parametrize("bounds", [(0.1, 0.2), (6.1, 6.3)])
def test_a_bin_centered_outside_the_bias_table_is_refused(inputs, bounds):
    cosmo, expt, fns = inputs
    with pytest.raises(ValueError, match="HI bias table, z = 0.2 to 6.1"):
        rf.prepare_bin(*bounds, cosmo, expt, fns)


def test_brightness_temperature_follows_the_dark_energy_model():
    z = np.array([0.5, 1.5, 2.5])
    cosmo = dict(rf.chime.cosmo, w0=-0.9, wa=0.2)
    expected = 188 * cosmo["h"] * bf.omega_HI(z) * (1 + z) ** 2 / bf.Ez(cosmo, z)
    np.testing.assert_allclose(bf.Tb(z, cosmo), expected, rtol=1e-14)
    assert np.all(bf.Tb(z, cosmo) != bf.Tb(z, rf.chime.cosmo))
    # LambdaCDM keeps the earlier expression to the last bit
    om, ol = rf.chime.cosmo["omega_M_0"], rf.chime.cosmo["omega_lambda_0"]
    flat = (188 * rf.chime.cosmo["h"] * bf.omega_HI(z) * (1 + z) ** 2.0
            / np.sqrt(om * (1 + z) ** 3.0 + (1 - om - ol) * (1 + z) ** 2.0 + ol))
    np.testing.assert_array_equal(bf.Tb(z, rf.chime.cosmo), flat)


def test_the_bin_takes_the_direct_derivative(inputs):
    cosmo, expt, fns = inputs
    direct, *_ = rf.prepare_bin(ZMIN, ZMAX, cosmo, expt, fns, bao_step=2e-7)
    assert isinstance(direct["dfbao_dk"], rf.DirectBAODerivative)
    assert direct["dfbao_dk"].fbao is direct["fbao"] and direct["dfbao_dk"].step == 2e-7


def test_the_reference_grid_takes_the_grid_derivative(inputs, monkeypatch):
    """reference_grid.fisher replaces the direct derivative with the one interpolated on its k grid."""
    cosmo, expt, fns = inputs
    seen = {}
    monkeypatch.setattr(reference_grid, "fisher_integrands",
                        lambda k, u, c, e: seen.update(c=c) or ([np.ones((u.size, k.size))], ["x"]))
    reference_grid.fisher(ZMIN, ZMAX, cosmo, expt, fns)
    kgrid, _ = reference_grid.grids()
    k = np.array([0.01, 0.03, 0.075, 0.15])
    np.testing.assert_array_equal(seen["c"]["dfbao_dk"](k), reference_grid.fbao_derivative(cosmo["fbao"], kgrid)(k))


@pytest.mark.parametrize("bounds", [(0.0, 1.0), (1.0, 1e-7), (1e-7, np.inf)])
def test_invalid_reference_grid_wavenumbers_are_refused(bounds):
    with pytest.raises(ValueError, match="wavenumber bounds"):
        reference_grid.grids(*bounds)


def test_default_grid_is_the_historical_even_grid():
    assert (reference_grid.NSAMP_K, reference_grid.NSAMP_U) == (500, 1500)
    kgrid, ugrid = reference_grid.grids()
    np.testing.assert_array_equal(kgrid, np.logspace(-7, 0, 500))
    np.testing.assert_array_equal(ugrid, np.linspace(-1, 1, 1500))


def test_rows_follow_their_names(inputs):
    """The dilation rows carry k (1 - mu^2) and k mu^2, and fs8 / bs8 = mu^2 (aperp = apar = 1)."""
    cosmo, expt, fns = inputs
    c, e, *_ = rf.prepare_bin(ZMIN, ZMAX, cosmo, expt, fns)
    k, mu = np.array([0.06, 0.1, 0.15]), np.array([0.3, 0.6, 0.8])
    derivs, names = rf.fisher_integrands(k, mu, c, e)
    assert names == FITTED
    row = dict(zip(names, np.asarray(derivs), strict=True))
    mu2 = mu[:, None] ** 2
    np.testing.assert_allclose(row["aperp"] / row["apar"], (1 - mu2) / mu2 + 0 * k, rtol=1e-12)
    np.testing.assert_allclose(row["fs8"] / row["bs8"], mu2 + 0 * k, rtol=1e-12)
    np.testing.assert_allclose(row["s_NL"] / row["bs8"], -(k * k * mu2) * (c["bHI"] + c["f"] * mu2)
                               * c["sigma_8"] * c["D"] / 2, rtol=1e-12)


def test_the_residual_callback_receives_the_absolute_angle(inputs):
    cosmo, expt, fns = inputs
    seen = []

    def record(k, mu, cn, cs):
        seen.append(np.asarray(mu))
        return np.ones_like(k)
    c, e, *_ = rf.prepare_bin(ZMIN, ZMAX, cosmo, dict(expt, P_res=record), fns)
    rf.fisher_integrands(np.array([0.1]), np.array([-0.5, 0.5]), c, e)
    np.testing.assert_allclose(seen[0].ravel(), [0.5, 0.5], rtol=1e-14)


def test_noise_masks_are_elementwise_after_broadcasting(inputs):
    cosmo, expt, fns = inputs
    c, e, *_ = rf.prepare_bin(ZMIN, ZMAX, cosmo, expt, fns)
    q = c["r"] * np.array([[0.04], [0.05], [0.06]])      # a column of k_perp
    y = c["rnu"] * np.array([[0.0, 0.05]])               # a row: k_par = 0 is below the foreground cut
    cn = rf.Cnoise(q, y, c, e)
    q_full, y_full = (np.array(a) for a in np.broadcast_arrays(q, y))
    np.testing.assert_array_equal(cn, rf.Cnoise(q_full, y_full, c, e))
    assert np.all(cn[:, 0] == bf.INF_NOISE) and np.all(cn[:, 1] < bf.INF_NOISE)
    assert rf.Cnoise(q[1, 0], y[0, 0], c, e) == bf.INF_NOISE
    assert rf.Cnoise(q[1, 0], y[0, 1], c, e) == cn[1, 1]
    np.testing.assert_array_equal(rf.interferometer_response(q, y, c, e),
                                  rf.interferometer_response(q_full, y_full, c, e))


def test_the_signal_reads_the_prepared_bias(inputs):
    cosmo, expt, fns = inputs
    c, e, *_ = rf.prepare_bin(ZMIN, ZMAX, cosmo, expt, fns)
    kk, mm = np.meshgrid([0.05, 0.1], [0.2, 0.7])
    q, y = c["r"] * kk * np.sqrt(1 - mm**2), c["rnu"] * kk * mm
    fresh = rf.Csignal(q, y, c, e)              # no earlier call is needed
    rf.fisher_integrands(kk[0], mm[:, 0], c, e)
    assert "btot" not in c                      # no hidden state is written
    np.testing.assert_array_equal(rf.Csignal(q, y, c, e), fresh)
    b, f = c["bHI"], c["f"]
    ratio = rf.Csignal(q, y, dict(c, bHI=1.1 * b), e) / fresh
    np.testing.assert_allclose(ratio, ((1.1 * b + f * mm**2) / (b + f * mm**2)) ** 2, rtol=1e-13)
    np.testing.assert_array_equal(rf.Csignal(q, y, dict(c, btot=b), e), fresh)
    with pytest.raises(ValueError, match="btot"):
        rf.Csignal(q, y, dict(c, btot=1.1 * b), e)


def test_bao_derivatives_promote_single_precision(inputs):
    cosmo, _expt, _fns = inputs
    k = np.array([0.05, 0.1, 0.15])
    direct = bf.DirectBAODerivative(cosmo["fbao"])
    np.testing.assert_array_equal(direct(k.astype(np.float32)), direct(k.astype(np.float32).astype(float)))
    grid = np.logspace(-3, 0, 200).astype(np.float32)
    np.testing.assert_array_equal(reference_grid.fbao_derivative(cosmo["fbao"], grid)(k),
                                  reference_grid.fbao_derivative(cosmo["fbao"], grid.astype(float))(k))


@pytest.mark.parametrize("change", [{"aperp": 1.01}, {"apar": 0.99}])
def test_non_unit_fiducial_dilations_are_refused(inputs, change):
    cosmo, expt, fns = inputs
    with pytest.raises(ValueError, match="unit fiducial dilations"):
        rf.prepare_bin(ZMIN, ZMAX, dict(cosmo, **change), expt, fns)


@pytest.mark.parametrize("key,value", [("ttot", 0.0), ("Sarea", -1.0), ("Ndish", 0), ("Nbeam", np.nan),
                                       ("dnu", 0.0), ("Ddish", -20.0), ("cyl_area", np.inf),
                                       ("survey_dnutot", 0.0), ("Ncyl", 0), ("npol", -2.0), ("k_nl0", 0.0),
                                       ("ttot", 1j)])
def test_nonpositive_telescope_inputs_are_refused(inputs, key, value):
    cosmo, expt, fns = inputs
    with pytest.raises(ValueError, match=key):
        rf.prepare_bin(ZMIN, ZMAX, cosmo, dict(expt, **{key: value}), fns)


def test_a_nonpositive_system_temperature_is_refused(inputs):
    cosmo, expt, fns = inputs
    with pytest.raises(ValueError, match="T_sys"):
        rf.prepare_bin(ZMIN, ZMAX, cosmo, dict(expt, **{"Tsys_tot(z)": lambda z: 0.0}), fns)


def test_a_background_that_stops_short_is_refused(inputs):
    cosmo, expt, _ = inputs
    with pytest.raises(ValueError, match="background functions do not cover"):
        rf.prepare_bin(ZMIN, ZMAX, cosmo, expt, rf.background_evolution_splines(cosmo, zmax=1.0))


def test_a_spectrum_that_misses_the_supported_modes_is_refused(inputs):
    cosmo, expt, fns = inputs
    c, e, *_ = rf.prepare_bin(ZMIN, ZMAX, cosmo, expt, fns)
    kfg, _ = mode_limits(c, e)
    k, p = np.genfromtxt(PK).T
    keep = k >= 2 * kfg
    late = rf.load_power_spectrum(copy.deepcopy(rf.chime.cosmo), _table(k[keep], p[keep]))
    with pytest.raises(ValueError, match="does not cover the supported modes"):
        rf.prepare_bin(ZMIN, ZMAX, late, expt, fns)


def _table(k, p):
    from io import StringIO
    out = StringIO()
    np.savetxt(out, np.c_[k, p])
    out.seek(0)
    return out


def test_a_spectrum_without_anchors_above_the_fit_is_refused():
    """A table that ends at k = 0.357 covers a forecast to 0.30 but not the fit to 0.45 (review, RF-06)."""
    k, p = np.genfromtxt(PK).T
    keep = k <= 0.357
    with pytest.raises(ValueError, match="two at or above k = 0.45"):
        bf.spline_pk_nobao(k[keep], p[keep])
    with pytest.raises(ValueError, match="two at or above k = 0.45"):
        rf.load_power_spectrum(copy.deepcopy(rf.chime.cosmo), _table(k[keep], p[keep]))


@pytest.mark.parametrize("damage", ["reversed", "repeated", "nan", "zero_power", "negative_k", "complex"])
def test_invalid_spectrum_samples_are_refused(damage):
    k, p = np.genfromtxt(PK).T
    if damage == "reversed":
        k, p = k[::-1], p[::-1]
    elif damage == "repeated":
        k, p = np.r_[k[:10], k[9:]], np.r_[p[:10], p[9:]]
    elif damage == "nan":
        p = np.where(np.arange(p.size) == 500, np.nan, p)
    elif damage == "zero_power":
        p = np.where(np.arange(p.size) == 500, 0.0, p)
    elif damage == "negative_k":
        k = np.r_[-k[0], k[1:]]
    else:
        p = p.astype(complex)
    with pytest.raises(ValueError, match="finite, positive"):
        bf.spline_pk_nobao(k, p)


@pytest.mark.filterwarnings("ignore::UserWarning")
def test_a_fit_without_positive_smooth_power_is_refused():
    k, p = np.genfromtxt(PK).T
    p = np.where((k > 0.1) & (k < 0.12), 1e-3 * p, p)      # a deep notch in the wiggle region
    with pytest.raises(ValueError, match="fitted smooth power"):
        bf.spline_pk_nobao(k, p)


def test_the_fitted_arrays_are_exposed():
    k, p = np.genfromtxt(PK).T
    pk_nobao, fbao = rf.spline_pk_nobao(k, p)
    cosmo = rf.load_power_spectrum(copy.deepcopy(rf.chime.cosmo), str(PK))
    for fitted, attached in ((pk_nobao, cosmo["pk_nobao"]), (fbao, cosmo["fbao"])):
        np.testing.assert_array_equal(fitted.x, k)
        np.testing.assert_array_equal(fitted.y, attached.y)


def test_a_complex_residual_is_refused(inputs):
    cosmo, expt, fns = inputs
    c, e, *_ = rf.prepare_bin(ZMIN, ZMAX, cosmo, dict(expt, P_res=lambda k, u, cn, cs: (1 + 1j) * cn), fns)
    with pytest.raises(ValueError, match="real"):
        rf.fisher_integrands(np.array([0.1]), np.array([0.5]), c, e)


@pytest.mark.filterwarnings("ignore::RuntimeWarning")
def test_a_nonfinite_fisher_matrix_is_refused(inputs, small_grid):
    cosmo, expt, fns = inputs
    with pytest.raises(ValueError, match="not finite"):
        reference_grid.fisher(ZMIN, ZMAX, cosmo, dict(expt, P_res=lambda k, u, cn, cs: np.full_like(k, np.inf)), fns)


# Options another telescope or survey would select. CHIME leaves them at their defaults, so these tests pin what
# each one does.

@pytest.mark.parametrize("omega_k", [0.05, -0.05])
def test_a_curved_background_uses_the_curved_distance(omega_k):
    """r(z) = c / (H0 sqrt|Omega_k|) sinh or sin of sqrt|Omega_k| times the integral of dz / E(z)."""
    cosmo = dict(rf.chime.cosmo, omega_lambda_0=1 - rf.chime.cosmo["omega_M_0"] - omega_k)
    _, distance, _, _ = rf.background_evolution_splines(cosmo, zmax=3.0, nsamples=3001)
    z = 1.5
    chi, _ = scipy.integrate.quad(lambda x: 1 / bf.Ez(cosmo, x), 0, z, epsabs=0, epsrel=1e-12)
    shape = np.sinh if omega_k > 0 else np.sin
    hubble_distance = LIGHT_SPEED_KM_S / (100 * cosmo["h"])
    expected = hubble_distance / np.sqrt(abs(omega_k)) * shape(np.sqrt(abs(omega_k)) * chi)
    assert distance(z) == pytest.approx(expected, rel=1e-6)


@pytest.mark.parametrize("key,value,power", [("npol", 1.0, -1), ("Nbeam", 2, -1), ("effic", 0.35, -2)])
def test_the_noise_follows_the_receiver_inputs(inputs, key, value, power):
    """C_N scales as 1 / n_pol, 1 / N_beam and 1 / effic^2 (the collecting area enters squared)."""
    cosmo, expt, fns = inputs
    c, e, *_ = rf.prepare_bin(ZMIN, ZMAX, cosmo, expt, fns)
    default = {"npol": 2.0, "Nbeam": 1, "effic": 0.7}[key]
    q, y = c["r"] * np.array([0.05, 0.08]), c["rnu"] * np.array([0.05, 0.1])
    ratio = rf.Cnoise(q, y, c, dict(e, **{key: value})) / rf.Cnoise(q, y, c, e)
    np.testing.assert_allclose(ratio, (value / default) ** power, rtol=1e-13)


def test_the_foreground_cut_follows_its_factor(inputs):
    cosmo, expt, fns = inputs
    c, e, *_ = rf.prepare_bin(ZMIN, ZMAX, cosmo, expt, fns)
    kfg, knl = mode_limits(c, e)
    wider, same = mode_limits(c, dict(e, kfg_fac=3.0))
    assert wider == pytest.approx(3 * kfg, rel=1e-15) and same == knl


@pytest.mark.parametrize("change", [{"epsilon_fg": 0.1}, {"use": dict(rf.chime.USE, alpha_volume=True)}])
def test_a_forecast_outside_the_adopted_model_is_refused(inputs, change):
    """Only the BAO-shift dilations with no foreground residual are implemented; other settings are refused."""
    cosmo, expt, fns = inputs
    c, e, *_ = rf.prepare_bin(ZMIN, ZMAX, cosmo, expt, fns)
    with pytest.raises(ValueError, match="BAO-shift|epsilon_fg"):
        rf.fisher_integrands(np.array([0.1]), np.array([0.5]), c, dict(e, **change))
