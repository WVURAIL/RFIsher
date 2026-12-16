"""The rough FRB dispersion-measure forecast (rfisher.frb) against its published case and its own limits."""

import numpy as np
import pytest

from rfisher import cosmologies, frb
from rfisher.bands import channel


@pytest.fixture(scope="module")
def no_feedback():
    """The published case with no feedback cutoff."""
    survey = frb.SURVEYS["sharma"]
    return survey, frb.field(survey, frb.Model(k_cut=np.inf))


@pytest.fixture(scope="module")
def chime():
    survey = frb.SURVEYS["chime"]._replace(ell=(10, 200))
    return survey, frb.field(survey)


@pytest.mark.parametrize(("bursts", "noise", "published"), [(1e4, 8.0, 18.07), (1e5, 0.7, 79.87)])
def test_the_published_signal_to_noise(no_feedback, bursts, noise, published):
    """arXiv:2509.05866, Table 2, at the noise levels its Section III prints."""
    survey, dm = no_feedback
    r = frb.forecast(survey._replace(bursts=bursts), dm, noise_level=noise)
    assert r["detection"] == pytest.approx(published, rel=0.05)
    assert r["sigma_lnA"] == pytest.approx(1 / r["detection"], rel=1e-12)


def test_halofit_returns_the_linear_power_on_large_scales_and_raises_small_ones():
    cosmo = cosmologies.cosmology(frozen=True)
    k = cosmo["pk_nobao"].x[1:]
    linear = cosmo["pk_nobao"](k)
    ratio = frb.halofit(k, linear, cosmo["omega_M_0"]) / linear
    assert np.interp(0.005, k, ratio) == pytest.approx(1, abs=0.01)
    assert np.interp(1.0, k, ratio) > 5
    assert np.array_equal(frb.halofit(k, 1e-8 * linear, 1.0), 1e-8 * linear)


def test_the_cutoff_derivative_matches_a_difference():
    survey = frb.SURVEYS["chord-no-z"]._replace(ell=(50, 52))
    step = 1e-3
    up, down = (frb.field(survey, frb.Model(k_cut=1.6 * np.exp(s))).signal for s in (step, -step))
    assert frb.field(survey).dlnk == pytest.approx((up - down) / (2 * step), rel=1e-5)


def test_clustered_bursts_partly_cancel_the_electrons_without_redshifts(chime):
    """A nearby clump raises the DM behind it and also holds bursts of low DM."""
    survey, dm = chime
    unclustered = frb.field(survey, frb.Model(b_f=0.0))
    known = frb.field(survey._replace(redshifts_known=True))
    assert np.array_equal(unclustered.signal, known.signal)
    assert np.all((dm.signal > 0) & (dm.signal < known.signal))


def test_unknown_redshifts_dominate_the_noise(chime):
    survey, dm = chime
    assert frb.noise(survey, dm) == pytest.approx(survey.scatter**2 / frb.density(survey))
    survey = survey._replace(scatter=None)
    assert dm.sigma_z > 3 * np.hypot(dm.sigma_field, survey.sigma_host / (1 + dm.z_mean))
    assert frb.noise(survey, dm) > 9 * frb.noise(survey._replace(redshifts_known=True), dm)


def test_masking_all_dtv_channels_costs_a_quarter_of_the_bursts(chime):
    survey, dm = chime
    dtv = [channel(c) for c in range(14, 37)]
    lost = frb.lost_band(dtv)
    assert lost == pytest.approx(23 * 6 / 400)
    assert frb.lost_band(dtv, kept=[1.0] * 23) == 0
    assert frb.burst_fraction(lost) == pytest.approx((1 - lost) ** 0.75)
    clean, masked = frb.forecast(survey, dm), frb.forecast(survey, dm, lost=lost)
    assert masked["noise"] == pytest.approx(clean["noise"] / frb.burst_fraction(lost))
    assert masked["sigma_lnA"] > clean["sigma_lnA"]


def test_the_residual_limit_is_one_error_and_a_fitted_noise_level_absorbs_a_flat_residual(no_feedback):
    survey, dm = no_feedback
    r = frb.forecast(survey, dm)
    weight = (2 * dm.ell + 1) / (dm.signal + r["noise"]) ** 2
    shift = r["a_tol"] * np.sum(weight * dm.signal) / np.sum(weight * dm.signal**2)
    assert shift == pytest.approx(r["sigma_lnA"], rel=1e-12)
    assert r["scatter_tol"] ** 2 / frb.density(survey) == pytest.approx(r["a_tol"])
    # fitting the noise level takes up a residual of the same shape, and lnA is left almost unbiased
    assert frb.forecast(survey, dm, fitted=("lnA", "lnN"))["a_tol"] > 1e6 * r["a_tol"]


def test_bad_inputs_are_refused(no_feedback):
    survey, dm = no_feedback
    with pytest.raises(ValueError, match="fit lnA"):
        frb.forecast(survey, dm, fitted=("lnk",))
    with pytest.raises(ValueError, match="lost share"):
        frb.burst_fraction(1.0)
