"""The CHIME Overview forecast, reproduced."""
import numpy as np
import pytest

from rfisher import inputs, overview
from rfisher.radiofisher import reference_grid
from rfisher.tolerance import DV_WEIGHTS

NAMES = ["A", "b_HI", "Tb", "s_NL", "sigma8tot", "n_s", "f", "aperp", "apar", "fs8", "bs8", "pk"]

# Per-bin sigma(D_V)/D_V (percent, four places), one clean year, Planck 2018: the joint calculation, all 15 bins
# fitted together with s_NL shared (overview.forecast(overview_bins())), on the segmented quadrature, RFIsher 2.1.0
# (2026-12-14). The comparator is this package's own result, not the published figure or the published pipeline:
# the test guards the reproduction, it does not reconstruct the published numbers independently. On the published
# code's Simpson grid (radiofisher/reference_grid.py) the same bins give -1.13% to +0.56% different values
# (RFIsher 2.0.0 recorded those).
OVERVIEW_PERCENT = [0.4612, 0.4767, 0.4931, 0.5116, 0.5397, 0.5802, 0.6125, 0.6568, 0.7081, 0.7583,
                    0.8478, 0.7780, 0.7838, 0.9349, 1.0349]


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
    """Each long value belongs to its own calculation (the bin z = 1.2 to 1.3 alone with s_NL fitted in it, and the
    joint fit). The forecast agrees with itself across numpy and scipy builds to 1e-8, so each is checked to that;
    the two differ by 3.8e-6 of the value, and both round to 0.5397%."""
    one_bin = overview.forecast([(1.2, 1.3)], workers=1)["sigma_dv"][0]
    assert joint["bins"][4]["z_min"] == 1.2 and joint["bins"][4]["z_max"] == 1.3
    assert one_bin == pytest.approx(0.005396818648263, rel=1e-8, abs=0)
    assert joint["sigma_dv"][4] == pytest.approx(0.005396798250215, rel=1e-8, abs=0)
    assert round(100 * one_bin, 4) == round(100 * joint["sigma_dv"][4], 4) == 0.5397


def test_the_published_grid_gives_the_value_the_published_code_gives():
    """On the published code's own grid (reference_grid), the bin z = 1.2 to 1.3 alone gives 0.0054443314143, the
    value the published pipeline (RadioFisher chime-update 99a80dd) gives to 1e-8 with this package's power spectrum
    and baseline density (run of 2026-12-05). This keeps that like-with-like comparison regenerable."""
    cosmo = inputs.cosmology(overview.OVERVIEW_COSMOLOGY)
    F, names = reference_grid.fisher(1.2, 1.3, cosmo, inputs.experiment(baselines="all"), inputs.background(cosmo))
    assert overview.combine([F], names)["sigma_dv"][0] == pytest.approx(0.0054443314143, rel=1e-8, abs=0)


def test_malformed_bin_matrices_are_refused():
    with pytest.raises(ValueError, match="repeat"):
        overview.combine([diagonal(0.02, 0.03)], NAMES[:-1] + ["A"])
    with pytest.raises(ValueError, match="lack"):
        overview.combine([diagonal(0.02, 0.03)], [n if n != "fs8" else "x" for n in NAMES])
    bigger = np.eye(len(NAMES) + 1)
    with pytest.raises(ValueError, match="as its names"):
        overview.combine([diagonal(0.02, 0.03), bigger], NAMES)
