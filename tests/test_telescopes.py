"""The telescope registry: experiment() is a copy of a telescope's plain description with the retained hours set."""

import numpy as np
import pytest
from scipy.constants import Julian_year, hour, mega

from rfisher import telescopes
from rfisher.telescopes import chime


def test_one_retained_year():
    assert telescopes.experiment()["ttot"] == Julian_year * mega
    assert telescopes.experiment(100.0)["ttot"] == 100.0 * hour * mega


def test_unknown_baselines_are_refused():
    with pytest.raises(ValueError, match="unknown baselines"):
        telescopes.experiment(baselines="intra")


@pytest.mark.parametrize("hours", [0, -1, float("nan"), float("inf")])
def test_invalid_exposure_is_refused(hours):
    with pytest.raises(ValueError, match="hours"):
        telescopes.experiment(hours)


def test_an_unknown_telescope_is_refused():
    with pytest.raises(ValueError, match="telescope"):
        telescopes.experiment(telescope="nope")
    with pytest.raises(ValueError, match="telescope"):
        telescopes.describe("nope")
    assert telescopes.describe("chime", "all") == "CHIME (CHIME Overview), all baselines"
    assert telescopes.experiment(hours=10.0)["ttot"] == pytest.approx(10.0 * hour * mega)


def test_a_telescope_is_plain_data():
    """experiment() is a copy of the telescope's dict with the retained hours set; the dict is untouched."""
    expt = telescopes.experiment(baselines="all")
    assert {k: v for k, v in expt.items() if k != "ttot"} == {
        k: v for k, v in telescopes.inputs("chime").items() if k != "ttot"
    }
    assert telescopes.inputs("chime") == {**chime.CHIME, **telescopes.SURVEY}
    assert telescopes.TELESCOPES["chime"].experiment == chime.CHIME  # untouched


# The nominal CHORD forecast of channel 29 with s_NL fitted on the channel alone, on the saved P(k) split of
# record (as the CHIME table test); quadrature and linear-algebra roundoff are left between builds.
CHORD_29 = {"sigma_dv": 0.009388111413016069, "a_tol": 4.3757774213152834e-10}
# The same with CHIME's 31,000 deg^2 as the survey area, the comparison at equal area of docs/EXAMPLES.md
CHORD_29_EQUAL_AREA = {"sigma_dv": 0.0092862881884551, "a_tol": 7.123989812139462e-10}


def test_chord_is_one_entry_with_its_nominal_inputs():
    from rfisher.telescopes import chord

    assert telescopes.TELESCOPES["chord"].experiment is chord.CHORD
    expt = telescopes.experiment(telescope="chord")
    assert expt["mode"] == "idish" and expt["Ndish"] == 22 * 24 and expt["Ddish"] == 6
    assert [expt["Tsys_tot(z)"](z) for z in (0, 1, 2.5)] == [30e3] * 3
    assert (expt["survey_numax"] - expt["survey_dnutot"], expt["survey_numax"]) == (300, 1500)
    assert expt["dnu"] == 1200 / 6144 and expt["Sarea"] == pytest.approx(13_200 * (np.pi / 180) ** 2, rel=1e-15)
    assert expt["ttot"] == telescopes.experiment()["ttot"] and expt["n(d)"] == str(chord.table_file())
    assert telescopes.describe("chord") == "CHORD (nominal), all baselines"
    with pytest.raises(ValueError, match="unknown baselines 'inter-cylinder' for 'chord'"):
        telescopes.experiment(telescope="chord", baselines="inter-cylinder")
    with pytest.raises(ValueError, match="'chord' has no survey bins"):
        telescopes.survey_z_edges("chord")


def test_the_chord_table_rebuilds_and_holds_every_pair(tmp_path):
    from rfisher.telescopes import chord

    d, n = np.loadtxt(chord.table_file()).T
    np.testing.assert_allclose(
        np.loadtxt(chord.build(tmp_path / "nd.dat")), np.c_[d, n], rtol=1e-10, atol=0
    )  # NumPy 1 sums in another order
    assert (n * 2 * np.pi * d * (d[1] - d[0])).sum() == pytest.approx(528 * 527 / 2, rel=1e-12)
    inside = (d > chord.DISH_DIAMETER_M) & (d < chord.longest_baseline_m())
    assert (n[inside] > 0).all()  # no empty bin inside the array
    assert not n[-2:].any()


def test_a_dish_collects_its_own_area_and_sees_lambda_over_d():
    import numpy as np

    from rfisher.science.bao import radiofisher as rf

    expt = telescopes.experiment(telescope="chord")
    assert rf.collecting_area_m2(expt) == pytest.approx(0.7 * np.pi * 3.0**2, rel=1e-15)
    assert rf.beam_width(0.5, expt) == pytest.approx(0.5 / 6, rel=1e-15)
    assert rf.collecting_area_m2(telescopes.experiment()) == pytest.approx(0.7 * 20 * 256 * 0.3048 / 256, rel=1e-15)


def test_a_dish_forecast_has_no_baseline_shorter_than_the_dish():
    """Two dishes cannot be closer than one diameter: n(x) starts at D, with a quadrature break there."""
    from rfisher import cosmologies
    from rfisher.bands import channel
    from rfisher.science.bao import forecast
    from rfisher.science.bao import radiofisher as rf

    expt = telescopes.experiment(telescope="chord")
    p = forecast.prepare(channel(29), cosmo=cosmologies.cosmology(frozen=True), expt=expt)
    length = rf.meters_per_x(rf.light_speed_km_s(p["cosmo"]))
    cut, table = p["expt"]["n(x)"], rf.load_baseline_density(expt["n(d)"], rf.light_speed_km_s(p["cosmo"]))
    assert p["knots"][0] * length == pytest.approx(expt["Ddish"], rel=1e-15)
    assert table(5.99 / length) > 1 and cut(5.99 / length) == 1 / rf.INF_NOISE  # the binned table spreads below D
    for d in (6.01, 6.3, 8.5, 100.0):
        assert cut(d / length) == pytest.approx(float(table(d / length)), rel=1e-12)
    with pytest.raises(ValueError, match="no baseline longer than the dish"):
        rf._cut_below(table, 1e3 / length)
    assert rf._cut_below(table, 0.0) is table


@pytest.mark.parametrize("area, expected", [({}, CHORD_29), ({"Sarea": chime.CHIME["Sarea"]}, CHORD_29_EQUAL_AREA)])
def test_the_nominal_chord_forecast_of_channel_29(area, expected):
    from rfisher import cosmologies
    from rfisher.bands import channel
    from rfisher.science.bao import damping, forecast
    from rfisher.science.bao.tolerance import tolerance

    expt = {**telescopes.experiment(telescope="chord"), **area}
    F, names, _ = forecast.channel_fisher(channel(29), cosmo=cosmologies.cosmology(frozen=True), expt=expt)
    t = tolerance(F, names, damping.LOCAL["prior_information"])
    # the tolerances allow for roundoff between numerical stacks (1.2e-9 on sigma_dv with NumPy 1.26)
    assert t["sigma_dv"] == pytest.approx(expected["sigma_dv"], rel=1e-8, abs=0)
    assert t["a_tol"] == pytest.approx(expected["a_tol"], rel=1e-6, abs=0)


def test_the_nominal_chord_forecast_is_stable_to_the_bin_width(tmp_path, monkeypatch):
    """Spread over the aperture, the table gives the same forecast of channel 29 on bins twice as wide."""
    from rfisher.bands import channel
    from rfisher.science.bao.table import row
    from rfisher.telescopes import chord

    packaged = row(channel(29), telescope="chord", damping="local")
    path = str(chord.build(tmp_path / "nd.dat", 2 * chord.BIN_WIDTH_M))
    entry = telescopes.TELESCOPES["chord"]
    replaced = entry._replace(experiment={**chord.CHORD, "n(d)": path}, baselines={"all": path})
    monkeypatch.setitem(telescopes.TELESCOPES, "chord", replaced)
    wider = row(channel(29), telescope="chord", damping="local")
    assert wider["sigma_dv"] == pytest.approx(packaged["sigma_dv"], rel=1e-3)
    assert wider["a_tol"] == pytest.approx(packaged["a_tol"], rel=1e-2)


def test_the_table_command_runs_chord_with_local_damping(tmp_path, capsys):
    from rfisher.cli import main
    from rfisher.science.bao.table import read_table

    with pytest.raises(SystemExit) as error:
        main(["table", "--out", str(tmp_path), "--telescope", "chord", "--channels", "29"])
    assert error.value.code == 2 and "--damping local" in capsys.readouterr().err
    main(["table", "--out", str(tmp_path), "--telescope", "chord", "--channels", "29", "--damping", "local"])
    t = read_table(tmp_path / "channel_table.json")
    assert t["inputs"]["telescope"] == "chord" and t["inputs"]["experiment"] == "CHORD (nominal), all baselines"
    assert t["provenance"]["baseline_density"]["name"] == "nd_CHORD.dat"
    (r,) = t["channels"]
    assert r["channel"] == 29 and r["sigma_dv"] > 0


# The nominal HIRAX forecast of South African channel 34 (574 to 582 MHz) with s_NL fitted on the channel alone,
# on the saved P(k) split of record and the packaged table; as CHORD_29, roundoff is left between builds.
HIRAX_34 = {"sigma_dv": 0.008890142293245617, "a_tol": 6.37288911194751e-10}


def test_hirax_is_one_entry_with_its_nominal_inputs():
    from rfisher.telescopes import hirax

    assert telescopes.TELESCOPES["hirax"].experiment is hirax.HIRAX
    expt = telescopes.experiment(telescope="hirax")
    assert expt["mode"] == "idish" and expt["Ndish"] == 32 * 32 and expt["Ddish"] == 6
    assert [expt["Tsys_tot(z)"](z) for z in (0, 1, 2.5)] == [50e3] * 3
    assert (expt["survey_numax"] - expt["survey_dnutot"], expt["survey_numax"]) == (400, 800)
    assert expt["dnu"] == 400 / 1024 and expt["Sarea"] == pytest.approx(15_000 * (np.pi / 180) ** 2, rel=1e-15)
    assert expt["ttot"] == telescopes.experiment()["ttot"] and expt["n(d)"] == str(hirax.table_file())
    assert telescopes.describe("hirax") == "HIRAX (nominal, 1024 dishes), all baselines"
    with pytest.raises(ValueError, match="'hirax' has no survey bins"):
        telescopes.survey_z_edges("hirax")


def test_the_hirax_table_rebuilds_and_holds_every_pair(tmp_path):
    from rfisher.telescopes import hirax

    d, n = np.loadtxt(hirax.table_file()).T
    np.testing.assert_allclose(np.loadtxt(hirax.build(tmp_path / "nd.dat")), np.c_[d, n], rtol=1e-12, atol=0)
    width = d[1] - d[0]
    assert width == hirax.BIN_WIDTH_M
    assert (n * 2 * np.pi * d * width).sum() == pytest.approx(1024 * 1023 / 2, rel=1e-12)
    inside = (d > hirax.DISH_DIAMETER_M) & (d < hirax.longest_baseline_m())
    assert (n[inside] > 0).all()  # no empty bin inside the array
    assert not n[-2:].any()


def _hirax_row(tmp_path, monkeypatch, width=None):
    """The table row of HIRAX channel 34, on the packaged table or on one rebuilt on bins of ``width``."""
    from rfisher import rfi
    from rfisher.science.bao.table import row
    from rfisher.telescopes import hirax

    if width is not None:
        path = str(hirax.build(tmp_path / f"nd_{width}.dat", width))
        entry = telescopes.TELESCOPES["hirax"]
        monkeypatch.setitem(
            telescopes.TELESCOPES,
            "hirax",
            entry._replace(experiment={**hirax.HIRAX, "n(d)": path}, baselines={"all": path}),
        )
    (band,) = [b for b in rfi.bands("dvbt2_za") if b.channel == 34]
    return row(band, telescope="hirax", damping="local")


def test_the_nominal_hirax_forecast_of_channel_34():
    from rfisher import cosmologies, rfi
    from rfisher.science.bao import damping, forecast
    from rfisher.science.bao.tolerance import tolerance

    (band,) = [b for b in rfi.bands("dvbt2_za") if b.channel == 34]
    F, names, _ = forecast.channel_fisher(
        band, cosmo=cosmologies.cosmology(frozen=True), expt=telescopes.experiment(telescope="hirax")
    )
    t = tolerance(F, names, damping.LOCAL["prior_information"])
    assert t["sigma_dv"] == pytest.approx(HIRAX_34["sigma_dv"], rel=1e-8, abs=0)
    assert t["a_tol"] == pytest.approx(HIRAX_34["a_tol"], rel=1e-6, abs=0)


def test_the_nominal_hirax_forecast_is_stable_to_the_bin_width(tmp_path, monkeypatch):
    """Spread over the aperture, the table gives the same forecast on bins twice as wide."""
    packaged = _hirax_row(tmp_path, monkeypatch)
    wider = _hirax_row(tmp_path, monkeypatch, width=2 * telescopes.hirax.BIN_WIDTH_M)
    assert wider["sigma_dv"] == pytest.approx(packaged["sigma_dv"], rel=1e-3)
    assert wider["a_tol"] == pytest.approx(packaged["a_tol"], rel=1e-2)
