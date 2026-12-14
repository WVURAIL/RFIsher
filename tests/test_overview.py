"""The CHIME Overview forecast, reproduced."""
import numpy as np
import pytest

from rfisher import overview
from rfisher.tolerance import DV_WEIGHTS

NAMES = ["A", "b_HI", "Tb", "s_NL", "sigma8tot", "n_s", "f", "aperp", "apar", "fs8", "bs8", "pk"]

# Per-bin sigma(D_V)/D_V (percent, four places), one clean year, Planck 2018: the joint calculation, all 15 bins
# fitted together with s_NL shared (overview.forecast(overview_bins())), from the forecast goldens of RFIsher 1483cd1
# (planck2018, S1_clean). The comparator is this package's own earlier result, not the published figure or the
# published pipeline: the test guards the reproduction, it does not reconstruct the published numbers independently.
# A separate one-bin calculation (the bin z = 1.2 to 1.3 alone, s_NL fitted in it) gives a different number in the
# tenth digit: 0.0054443314143 one-bin, 0.0054443313733 joint, both 0.5444% (test below).
OVERVIEW_PERCENT = [0.4663, 0.4811, 0.4974, 0.5123, 0.5442, 0.5826, 0.6146, 0.6587, 0.7058, 0.7608,
                    0.8508, 0.7748, 0.7847, 0.9444, 1.0291]


def diagonal(sig_perp, sig_par, coupling=0.0):
    F = np.eye(len(NAMES))
    F[NAMES.index("aperp"), NAMES.index("aperp")] = 1 / sig_perp ** 2
    F[NAMES.index("apar"), NAMES.index("apar")] = 1 / sig_par ** 2
    i, j = NAMES.index("aperp"), NAMES.index("s_NL")
    F[i, j] = F[j, i] = coupling
    return F


def test_independent_bins_give_each_bin_its_own_d_v():
    out = overview.combine([diagonal(0.02, 0.03), diagonal(0.01, 0.01)], NAMES)
    for (sp, sa), got in zip(((0.02, 0.03), (0.01, 0.01)), out["sigma_dv"]):
        assert got == pytest.approx(np.sqrt((DV_WEIGHTS ** 2 * np.array([sp, sa]) ** 2).sum()))


def test_the_growth_error_is_that_of_f_sigma_8():
    # distinct errors on f sigma_8 (0.05) and b sigma_8 (0.07): the growth column must be read by name
    F = diagonal(0.02, 0.03)
    F[NAMES.index("fs8"), NAMES.index("fs8")] = 1 / 0.05 ** 2
    F[NAMES.index("bs8"), NAMES.index("bs8")] = 1 / 0.07 ** 2
    G = diagonal(0.01, 0.01)
    G[NAMES.index("fs8"), NAMES.index("fs8")] = 1 / 0.04 ** 2
    out = overview.combine([F, G], NAMES)
    assert out["sigma_fs8"] == pytest.approx([0.05, 0.04], rel=1e-12)


def test_the_shared_parameter_couples_the_bins():
    free = overview.combine([diagonal(0.02, 0.03), diagonal(0.02, 0.03)], NAMES)["sigma_dv"][0]
    coupled = overview.combine([diagonal(0.02, 0.03, 30.0), diagonal(0.02, 0.03, 30.0)], NAMES)["sigma_dv"][0]
    assert coupled > free


def test_the_overview_bins():
    assert len(overview.overview_bins()) == 15 and overview.overview_bins()[0] == (0.8, 0.9)
    assert len(overview.channel_bins()) == 24


def test_empty_forecast_is_refused():
    with pytest.raises(ValueError, match="at least one"):
        overview.forecast([])


def test_single_worker_stays_in_process(monkeypatch):
    monkeypatch.setattr(overview, "bin_fisher", lambda task: (diagonal(0.02, 0.03), NAMES))
    result = overview.forecast([(1.2, 1.3)], workers=1)
    assert len(result["sigma_dv"]) == 1


@pytest.fixture(scope="module")
def joint():
    return overview.forecast(overview.overview_bins())


def test_reproduces_the_overview_forecast(joint):
    got = 100 * np.array(joint["sigma_dv"])
    np.testing.assert_allclose(got, OVERVIEW_PERCENT, rtol=2e-3)


def test_the_one_bin_and_joint_values_of_the_central_bin_are_different_calculations(joint):
    """Each long value belongs to its own calculation. The fork agrees with itself across numpy and scipy builds to
    1e-8, so each is checked to that; the two differ by 7.5e-9 of the value, and both round to 0.5444%."""
    one_bin = overview.forecast([(1.2, 1.3)], workers=1)["sigma_dv"][0]
    assert joint["bins"][4]["z_min"] == 1.2 and joint["bins"][4]["z_max"] == 1.3
    assert one_bin == pytest.approx(0.0054443314143, rel=1e-8, abs=0)
    assert joint["sigma_dv"][4] == pytest.approx(0.0054443313733, rel=1e-8, abs=0)
    assert round(100 * one_bin, 4) == round(100 * joint["sigma_dv"][4], 4) == 0.5444


def test_malformed_bin_matrices_are_refused():
    with pytest.raises(ValueError, match="repeat"):
        overview.combine([diagonal(0.02, 0.03)], NAMES[:-1] + ["A"])
    with pytest.raises(ValueError, match="lack"):
        overview.combine([diagonal(0.02, 0.03)], [n if n != "fs8" else "x" for n in NAMES])
    bigger = np.eye(len(NAMES) + 1)
    with pytest.raises(ValueError, match="as its names"):
        overview.combine([diagonal(0.02, 0.03), bigger], NAMES)
