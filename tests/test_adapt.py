"""The closed forms for other science (rfisher.science.adapt): values, limits and agreement with a Fisher matrix."""

import math

import numpy as np
import pytest

from rfisher.science import adapt
from rfisher.science.bao.tolerance import target_tolerance


def test_the_allowance_is_the_growth_from_a_bias_of_zeta_errors():
    assert adapt.allowance(1.0) == pytest.approx(math.sqrt(2) - 1, rel=1e-15)
    assert adapt.allowance(0.0) == 0.0
    for zeta in (0.1, 0.5, 2.0):
        assert (1 + adapt.allowance(zeta)) ** 2 == pytest.approx(1 + zeta**2, rel=1e-14)


def test_closed_forms_at_the_criterion():
    assert adapt.timing_tolerance(1.0) == pytest.approx(0.41421356, rel=1e-8)
    assert adapt.count_tolerance(-1.40) == pytest.approx(2 ** (1 / 1.4) - 1, rel=1e-14)
    assert adapt.count_tolerance(-1.40) == pytest.approx(0.64067, abs=1e-5)
    assert adapt.count_tolerance(adapt.EUCLIDEAN_ALPHA) == pytest.approx(2 ** (2 / 3) - 1, rel=1e-14)


@pytest.mark.parametrize("alpha", [-0.8, -1.40, -1.5, -2.0, -3.0])
@pytest.mark.parametrize("zeta", [0.3, 1.0, 2.0])
def test_each_tolerance_is_where_its_growth_reaches_the_allowance(alpha, zeta):
    x = adapt.count_tolerance(alpha, zeta)
    assert adapt.count_growth(x, alpha) == pytest.approx(adapt.allowance(zeta), rel=1e-12)
    assert adapt.timing_growth(adapt.timing_tolerance(zeta)) == pytest.approx(adapt.allowance(zeta), rel=1e-15)


def test_no_residual_no_growth_and_the_first_order_slopes():
    assert adapt.timing_growth(0.0) == 0.0
    assert adapt.count_growth(0.0, -1.4) == 0.0
    x = 1e-7
    assert adapt.count_growth(x, -1.4) / x == pytest.approx(0.7, rel=1e-6)  # -alpha/2
    assert adapt.timing_growth(x) / x == 1.0


def test_counts_and_timing_coincide_at_alpha_minus_two():
    for x in (0.01, 0.3, 2.0):
        assert adapt.count_growth(x, -2.0) == pytest.approx(adapt.timing_growth(x), rel=1e-14)
    assert adapt.count_tolerance(-2.0, 1.0) == pytest.approx(adapt.allowance(1.0), rel=1e-14)


def test_a_steeper_population_tolerates_less():
    assert adapt.count_tolerance(-1.40) > adapt.count_tolerance(-1.5) > adapt.timing_tolerance()


@pytest.mark.parametrize("weighting", adapt.WEIGHTINGS)
def test_band_rise_over_the_whole_band_is_the_level(weighting):
    for x in (0.0, 0.2, 5.0):
        assert adapt.band_rise(x, 1.0, weighting) == pytest.approx(x, rel=1e-14, abs=1e-15)
        assert adapt.band_tolerance(x, 1.0, weighting) == pytest.approx(x, rel=1e-14, abs=1e-15)


def test_band_rise_in_one_television_channel():
    f = 6 / 400  # one 6 MHz channel of CHIME's 400 MHz band
    ceiling = (1 - f) ** -0.5 - 1
    assert adapt.band_rise(1e12, f) == pytest.approx(ceiling, rel=1e-9)
    assert ceiling < adapt.timing_tolerance()
    assert adapt.band_tolerance(adapt.timing_tolerance(), f) == math.inf
    # uniform weights: no ceiling, a finite level reaches the allowance, and the round trip holds
    x = adapt.band_tolerance(adapt.timing_tolerance(), f, "uniform")
    assert x == pytest.approx(math.sqrt((2 - (1 - f)) / f) - 1, rel=1e-14)
    assert adapt.band_rise(x, f, "uniform") == pytest.approx(adapt.timing_tolerance(), rel=1e-12)
    # inverse-variance weights: the round trip holds below the ceiling
    x = adapt.band_tolerance(0.5 * ceiling, f)
    assert adapt.band_rise(x, f) == pytest.approx(0.5 * ceiling, rel=1e-12)


def test_band_rise_is_smaller_with_inverse_variance_weights():
    for f in (0.01, 0.3, 0.9):
        assert adapt.band_rise(1.0, f) < adapt.band_rise(1.0, f, "uniform")


def _timing_fisher(scale=1.0):
    """A toy timing fit: phase offset, spin frequency and its derivative over 200 TOAs of equal error."""
    t = np.linspace(-1, 1, 200)
    J = np.stack([np.ones_like(t), t, t**2 / 2], axis=1)
    sigma_toa = 1e-3 * scale
    return J, J.T @ J / sigma_toa**2


def test_fisher_growth_agrees_with_the_timing_form():
    names = ["phi0", "f0", "f1"]
    x = 0.3
    _, F = _timing_fisher()
    _, F_x = _timing_fisher(1 + x)  # every TOA error scales with T_eff
    for target in ({"f0": 1.0}, {"f1": 1.0}, {"phi0": 1.0, "f1": 2.0}):
        assert adapt.fisher_growth(F, F_x, names, target) == pytest.approx(adapt.timing_growth(x), rel=1e-12)


def test_fisher_growth_agrees_with_the_count_form():
    # information proportional to the count, N proportional to (1 + x)^alpha
    F = np.array([[4.0, 1.0], [1.0, 2.0]])
    x, alpha = 0.5, -1.40
    F_x = F * (1 + x) ** alpha
    assert adapt.fisher_growth(F, F_x, ["rate", "index"], {"index": 1.0}) == pytest.approx(
        adapt.count_growth(x, alpha), rel=1e-12
    )


def test_target_tolerance_takes_another_fisher_matrix_and_its_bias_projection():
    # a residual that delays every TOA by a times a template r, in units of the TOA error
    names = ["phi0", "f0", "f1"]
    J, F = _timing_fisher()
    t = J[:, 1]
    r = np.sin(2 * np.pi * t)
    B = J.T @ r / 1e-3**2
    result = target_tolerance(F, names, {"f0": 1.0}, fitted=names, bias_projection=B)
    shift = np.linalg.solve(F, B)[1]
    assert result["bias_per_unit_a"] == pytest.approx(shift, rel=1e-10)
    assert result["a_tol"] == pytest.approx(result["sigma"] / abs(shift), rel=1e-10)


@pytest.mark.parametrize(
    ("call", "args"),
    [
        (adapt.allowance, (-1.0,)),
        (adapt.timing_growth, (-0.1,)),
        (adapt.count_growth, (0.1, 1.4)),
        (adapt.count_tolerance, (0.0,)),
        (adapt.band_rise, (0.1, 0.0)),
        (adapt.band_rise, (0.1, 0.5, "equal")),
        (adapt.band_tolerance, (math.nan, 0.5)),
    ],
)
def test_bad_inputs_are_refused(call, args):
    with pytest.raises(ValueError):
        call(*args)


def test_fisher_growth_refuses_unfitted_or_empty_targets():
    F = np.eye(2)
    with pytest.raises(ValueError):
        adapt.fisher_growth(F, F, ["a", "b"], {"c": 1.0})
    with pytest.raises(ValueError):
        adapt.fisher_growth(F, F, ["a", "b"], {"a": 0.0})
