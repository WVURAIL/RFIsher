"""The CHIME Overview forecast, reproduced."""

import numpy as np
import pytest

from rfisher import cosmologies, telescopes
from rfisher.science.bao import overview, validation
from rfisher.science.bao import radiofisher as rf
from rfisher.science.bao.tolerance import DV_WEIGHTS

NAMES = ["A", "b_HI", "Tb", "s_NL", "sigma8tot", "n_s", "f", "aperp", "apar", "fs8", "bs8", "pk"]

# Per-bin sigma(D_V)/D_V (percent, four places), one clean year, Planck 2018: the joint calculation, all 15 bins
# fitted together with s_NL shared (overview.forecast(overview_bins())), on the segmented quadrature with RFIsher's
# constants and background, RFIsher 3.0.0 (2026-12-15). The comparator is this package's own result, not the
# published figure or the published pipeline: the test guards the reproduction, it does not reconstruct the
# published numbers independently. With the published inputs (validation.published()) the same bins give 1.4%
# to 2.3% larger values on the quadrature (RFIsher 2.1.0) and 1.6% to 3.3% larger on the published code's
# Simpson grid (2.0.0).
# fmt: off
OVERVIEW_PERCENT = [0.4546, 0.4697, 0.4847, 0.5032, 0.5306, 0.5691, 0.6015, 0.6442, 0.6944, 0.7425,
                    0.8290, 0.7625, 0.7668, 0.9139, 1.0118]
# fmt: on


def diagonal(sig_perp, sig_par, coupling=0.0):
    F = np.eye(len(NAMES))
    F[NAMES.index("aperp"), NAMES.index("aperp")] = 1 / sig_perp**2
    F[NAMES.index("apar"), NAMES.index("apar")] = 1 / sig_par**2
    i, j = NAMES.index("aperp"), NAMES.index("s_NL")
    F[i, j] = F[j, i] = coupling
    return F


def test_independent_bins_give_each_bin_its_own_d_v():
    out = overview.combine([diagonal(0.02, 0.03), diagonal(0.01, 0.01)], NAMES)
    for (sp, sa), got in zip(((0.02, 0.03), (0.01, 0.01)), out["sigma_dv"], strict=True):
        assert got == pytest.approx(np.sqrt((DV_WEIGHTS**2 * np.array([sp, sa]) ** 2).sum()))


def test_the_growth_error_is_that_of_f_sigma_8():
    # distinct errors on f sigma_8 (0.05) and b sigma_8 (0.07): the growth column must be read by name
    F = diagonal(0.02, 0.03)
    F[NAMES.index("fs8"), NAMES.index("fs8")] = 1 / 0.05**2
    F[NAMES.index("bs8"), NAMES.index("bs8")] = 1 / 0.07**2
    G = diagonal(0.01, 0.01)
    G[NAMES.index("fs8"), NAMES.index("fs8")] = 1 / 0.04**2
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
    the two differ by 4.3e-6 of the value, and both round to 0.5306%."""
    one_bin = overview.forecast([(1.2, 1.3)], workers=1)["sigma_dv"][0]
    assert joint["bins"][4]["z_min"] == 1.2 and joint["bins"][4]["z_max"] == 1.3
    assert one_bin == pytest.approx(0.005306079559749, rel=1e-8, abs=0)
    assert joint["sigma_dv"][4] == pytest.approx(0.005306056531093, rel=1e-8, abs=0)
    assert round(100 * one_bin, 4) == round(100 * joint["sigma_dv"][4], 4) == 0.5306


def test_the_published_grid_gives_the_value_the_published_code_gives():
    """On the published code's own grid (radiofisher.fisher), the bin z = 1.2 to 1.3 alone gives 0.0054443314143, the
    value the published pipeline (RadioFisher chime-update 99a80dd) gives to 1e-8 with this package's power spectrum
    and its own constants and baseline density (run of 2026-12-05). This keeps that like-with-like comparison
    regenerable."""
    cosmo, expt = validation.published(cosmologies.cosmology(overview.OVERVIEW_COSMOLOGY), telescopes.experiment())
    F, names = rf.simpson_fisher(1.2, 1.3, cosmo, expt, rf.background_evolution_splines(cosmo))
    assert overview.combine([F], names)["sigma_dv"][0] == pytest.approx(0.0054443314143, rel=1e-8, abs=0)


def test_malformed_bin_matrices_are_refused():
    with pytest.raises(ValueError, match="repeat"):
        overview.combine([diagonal(0.02, 0.03)], NAMES[:-1] + ["A"])
    with pytest.raises(ValueError, match="lack"):
        overview.combine([diagonal(0.02, 0.03)], [n if n != "fs8" else "x" for n in NAMES])
    bigger = np.eye(len(NAMES) + 1)
    with pytest.raises(ValueError, match="as its names"):
        overview.combine([diagonal(0.02, 0.03), bigger], NAMES)


# The 15 bins on the published code's grid (validation.published_overview), as RFIsher 2.0.0 recorded them for
# rfisher overview (compare_backend run of 2026-12-14 on fbfb777). The fixture tests allow 3e-8 between numerical
# builds (tests/test_radiofisher.py); the same bound is used here.
# fmt: off
PUBLISHED_GRID_SIGMA_DV = [0.004665256752366983, 0.004813760184644658, 0.004977072737409138, 0.005125894787413232,
                           0.005444331373093754, 0.00582762505512333, 0.006147890778241905, 0.006587785605442573,
                           0.0070592314334236945, 0.007608365975687433, 0.008508262439565198, 0.007749683007344059,
                           0.007846674152114123, 0.009444471726034192, 0.010292086701606029]
PUBLISHED_GRID_SIGMA_FS8 = [0.003103417412436511, 0.003086814271139201, 0.003133621713774164, 0.003173639875792125,
                            0.003252491093870675, 0.0033299724704388737, 0.003439003766442918, 0.0035687638814930773,
                            0.003688088535657992, 0.0038423027924709614, 0.003983616562589397, 0.0034794178479690845,
                            0.0034687970537572157, 0.003706675390089008, 0.003838117806181209]
# fmt: on


def test_the_published_grid_repeats_the_recorded_overview():
    result = validation.published_overview()
    np.testing.assert_allclose(result["sigma_dv"], PUBLISHED_GRID_SIGMA_DV, rtol=3e-8, atol=0)
    np.testing.assert_allclose(result["sigma_fs8"], PUBLISHED_GRID_SIGMA_FS8, rtol=3e-8, atol=0)


# The modular path: the Overview is the forecast call with three choices, and every choice comes from a registry.


def test_a_registered_telescope_and_cosmology_flow_through_the_same_call(monkeypatch):
    """A dummy telescope (CHIME's description under another name, with two survey bins of its own) and a dummy
    cosmology (Planck 2018's parameters and table under another name) give CHIME's numbers through the same call,
    and a hotter copy of the telescope gives larger errors."""
    import copy

    edges = (1.2, 1.3, 1.4)
    original = telescopes.TELESCOPES["chime"]
    dummy_entry = original._replace(description="a copy of CHIME", survey_z_edges=edges)
    hot = dict(copy.deepcopy(original.experiment), **{"Tsys_tot(z)": lambda z: 110e3})
    hot_entry = telescopes.Telescope("CHIME at twice the system temperature", hot, original.baselines, edges)
    monkeypatch.setitem(telescopes.TELESCOPES, "dummy", dummy_entry)  # each telescope is one entry
    monkeypatch.setitem(telescopes.TELESCOPES, "hot", hot_entry)
    planck = cosmologies.entry("planck2018")
    entry = cosmologies.Cosmology(
        "a copy of Planck 2018", planck.parameters, str(cosmologies.pk_table_path("planck2018"))
    )
    monkeypatch.setitem(cosmologies.COSMOLOGIES, "dummy", entry)  # one entry; its table by absolute path
    assert overview.overview_bins("dummy") == [(1.2, 1.3), (1.3, 1.4)]
    chime = overview.forecast(overview.overview_bins("dummy"), workers=1, cosmology="planck2018", telescope="chime")
    dummy = overview.forecast(overview.overview_bins("dummy"), workers=1, cosmology="dummy", telescope="dummy")
    hotter = overview.forecast(overview.overview_bins("hot"), workers=1, cosmology="dummy", telescope="hot")
    assert dummy["sigma_dv"] == chime["sigma_dv"] and dummy["sigma_fs8"] == chime["sigma_fs8"]
    assert all(h > c for h, c in zip(hotter["sigma_dv"], chime["sigma_dv"], strict=True))


def test_a_telescope_without_survey_bins_is_refused(monkeypatch):
    bare = telescopes.TELESCOPES["chime"]._replace(description="a telescope without survey bins", survey_z_edges=None)
    monkeypatch.setitem(telescopes.TELESCOPES, "bare", bare)
    with pytest.raises(ValueError, match="'bare' has no survey bins"):
        overview.overview_bins("bare")
    with pytest.raises(ValueError, match="unknown telescope"):
        overview.overview_bins("nowhere")


def test_the_clean_forecast_is_the_template_forecast_without_its_residual_row():
    """No interferer (template=None) takes the same path as a template and leaves out only the '_Pres' row."""
    from rfisher.bands import Band, RedshiftBin
    from rfisher.science.bao import forecast

    band = RedshiftBin(1.2, 1.3)
    clean, names, p = forecast.band_fisher(band, cosmology="planck2018", baselines="all", template=None)
    dirty, dirty_names, _ = forecast.band_fisher(band, cosmology="planck2018", baselines="all")
    assert "P_res" not in p["expt"] and "_Pres" not in names and dirty_names == list(names) + ["_Pres"]
    # 6 against 7 parameters, so the BLAS summation order differs: equal to roundoff, not bit for bit
    np.testing.assert_allclose(clean, dirty[:-1, :-1], rtol=1e-12, atol=0)
    # a band given by its frequency edges that is not a DTV channel takes the same call
    by_frequency, _, q = forecast.band_fisher(
        Band(0, band.low_mhz, band.high_mhz, role="bin"), cosmology="planck2018", baselines="all", template=None
    )
    assert q["band"].z_min == pytest.approx(1.2, rel=1e-14)
    np.testing.assert_allclose(by_frequency, clean, rtol=1e-9)
