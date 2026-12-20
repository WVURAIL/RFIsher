"""The power limit and the shelf limit of each channel (power_limit.py, rfisher limits).

The assembly is checked on the dissertation's record (tests/data/power_limits_6358b525.json), made with this
package's search and shared tolerance: its searched limits and shared tolerances give its power limits, and with the
shipped table's normalization the shelf limits of the article (paper 1, Table B.1 and
tables/shelf_limit_numbers.tex). One channel runs through the whole route with a stand-in for the finite fits (a
search takes ten minutes or more even at the coarsest orders); with RFISHER_SLOW=1 the full searches of channels
21, 29 and 37 run and give the record's searched limits.
"""

import json
import math
import os
from pathlib import Path

import pytest
from test_options import SLOPE, Shifted

from rfisher import cosmologies, read_table, telescopes
from rfisher.cli import main
from rfisher.science.bao import limits, power_limit, shared

DATA = Path(__file__).parent / "data"
RECORD = json.loads((DATA / "power_limits_6358b525.json").read_text())
SLOW = pytest.mark.skipif(not os.environ.get("RFISHER_SLOW"), reason="a full search takes 10 to 40 min; RFISHER_SLOW=1")
# Table B.1 of the article: x_lim in 1e-6, to five figures
ARTICLE_X_LIM = {
    14: 2.6491, 15: 2.6491, 16: 2.6491, 17: 2.9135, 18: 2.3897, 19: 2.3897, 20: 3.1694, 21: 3.4534,
    22: 2.8399, 23: 1.9617, 24: 1.6134, 25: 1.6134, 26: 1.8738, 27: 1.9370, 28: 1.9370, 29: 1.9370,
    30: 2.0213, 31: 1.6004, 32: 1.6004, 33: 1.6004, 34: 1.8667, 35: 1.5522, 36: 1.5522, 37: 1.7922,
}  # fmt: skip


def recorded_search(channel, table=None, *, zeta=None, target=None, **options):
    """limits.channel_limit as the record has it, without the search."""
    found = RECORD["searched"][str(channel)]
    return dict(found, channel=channel, seconds=0.0)


def recorded_shared(channels=None, **options):
    """shared.shared_tolerances as the record has it (its channels keyed by number), without the forecast."""
    rows = [dict(row, channel=int(c)) for c, row in RECORD["shared"]["channels"].items()]
    return dict(RECORD["shared"], channels=rows)


@pytest.fixture
def recorded(monkeypatch):
    monkeypatch.setattr(limits, "channel_limit", recorded_search)
    monkeypatch.setattr(shared, "shared_tolerances", recorded_shared)


def test_the_record_gives_its_power_limits_and_the_article_shelf_limits(recorded):
    lines = []
    result = power_limit.power_limits(workers=1, progress=lines.append)
    assert len(lines) == 26 and lines[0].startswith("shared tolerance") and lines[-1].endswith("[24/24]")
    assert lines[1] == "searching 24 channels, 1 at a time"
    by_channel = {r["channel"]: r for r in result["channels"]}
    for c, limit in RECORD["power_limits_mK2"].items():
        r = by_channel[int(c)]
        assert r["power_limit_mK2"] == limit, c  # the same min of the same numbers
        binds = RECORD["shared"]["channels"][c]["binds"]
        assert r["set_by"] == binds, c
        assert round(r["x_lim"] * 1e6, 4) == ARTICLE_X_LIM[int(c)], c
        assert r["x_tol"] == r["x_lim"] and r["x_tol_db"] == r["x_lim_db"]
        # np.log10 and math.log10 may differ in the last bit
        assert r["x_lim_db"] == pytest.approx(10 * math.log10(r["x_lim"]), rel=1e-15)
    # tables/shelf_limit_numbers.tex: -54.6 dB on channel 21, -58.1 dB on channels 35 and 36, channel 29 at 1.94e-6
    dbs = {c: r["x_lim_db"] for c, r in by_channel.items()}
    assert max(dbs, key=dbs.get) == 21 and round(dbs[21], 1) == -54.6
    assert {c for c, v in dbs.items() if round(v, 1) == -58.1} == {35, 36} and round(min(dbs.values()), 1) == -58.1
    assert f"{by_channel[29]['x_lim']:.2e}" == "1.94e-06" and round(dbs[29], 2) == -57.13
    assert by_channel[37]["shared_tolerance_mK2"] is None and by_channel[37]["set_by"] == "searched_limit"
    assert result["inputs"]["counted"] == "dtv" and len(result["shared"]["bins"]) == 15


def test_a_coupling_and_a_selection(recorded, tmp_path):
    result = power_limit.power_limits([29, 37], coupling=0.01, workers=1)
    assert [r["channel"] for r in result["channels"]] == [29, 37]
    for r in result["channels"]:
        assert r["x_tol"] == pytest.approx(10 * r["x_lim"], rel=1e-15)
        assert r["x_tol_db"] == pytest.approx(r["x_lim_db"] + 10, abs=1e-12)  # 5 log10(1/f_c) dB
    js, cs, folder = power_limit.write_limits(result, tmp_path)
    assert power_limit.read_limits(js)["channels"] == result["channels"]
    assert sorted(p.name for p in folder.iterdir()) == ["channel_29.json", "channel_37.json"]
    assert power_limit.read_searches(tmp_path) == {c: result["searches"][str(c)] for c in (29, 37)}
    header, first = cs.read_text().splitlines()[:2]
    assert header.split(",") == power_limit.CSV_COLUMNS and first.startswith("29,dtv,560.0,566.0,")


def test_without_survey_bins_the_searched_limit_is_the_power_limit(recorded, monkeypatch):
    unbinned = telescopes.TELESCOPES["chime"]._replace(survey_z_edges=None)
    monkeypatch.setitem(telescopes.TELESCOPES, "chime", unbinned)
    result = power_limit.power_limits([29], workers=1)
    (r,) = result["channels"]
    assert result["shared"] is None and r["shared_tolerance_mK2"] is None
    assert r["power_limit_mK2"] == r["searched_limit_mK2"] and r["set_by"] == "searched_limit"


def test_the_command_writes_the_limits(recorded, tmp_path, capsys):
    main(["limits", "--out", str(tmp_path), "--channels", "21,29", "--workers", "1", "--coupling", "0.25"])
    out, err = capsys.readouterr()
    assert [Path(p).name for p in out.split()] == ["power_limits.json", "power_limits.csv", "searches"]
    assert "channel 21: searched limit" in err and "[2/2]" in err
    result = power_limit.read_limits(tmp_path / "power_limits.json")
    assert result["inputs"]["coupling"] == 0.25 and result["inputs"]["zeta"] == 1.0
    assert [r["set_by"] for r in result["channels"]] == ["searched_limit", "shared_tolerance"]


@pytest.mark.parametrize(
    "extra, message",
    [
        (["--hours", "4383"], "retained hours is 8766.0"),
        (["--cosmology", "planck2018"], "cosmology is 'cmbspa2026'"),
        (["--telescope", "chord"], "telescope is 'chime'"),
        (["--template", "dtv"], "residual is"),
        (["--coupling", "2"], "--coupling"),
        (["--channels", "99"], "unknown channels"),
        (["--edges", "1.3,x"], "--edges"),
    ],
)
def test_a_table_of_other_inputs_and_bad_options_are_usage_errors(recorded, tmp_path, capsys, extra, message):
    with pytest.raises(SystemExit) as error:
        main(["limits", "--out", str(tmp_path), "--workers", "1", *extra])
    assert error.value.code == 2 and message in capsys.readouterr().err


def test_the_counted_role():
    assert power_limit.counted_role([{"role": "dtv"}, {"role": "control"}]) == "dtv"
    assert power_limit.counted_role([{"role": "interferer"}]) == "interferer"
    with pytest.raises(ValueError, match="counted="):
        power_limit.counted_role([{"role": "a"}, {"role": "b"}])


# --- a real search through the whole route, cheapened


# from a local run of the test (NumPy 2.5.4, SciPy 1.18.1)
SHARED_IN_ONE_BIN = 1.4929865205119257e-10


def test_the_whole_route_with_a_stand_in_for_the_fits(monkeypatch):
    """Channel 29 of a three-channel table through channel_limit and search_limit, the finite fits replaced by
    test_options' stand-in (the distance does not move, so the search reaches a_tol), and its tolerance shared, by
    the forecast, in the one survey bin z = 1.5 to 1.6 with channels 28 and 30."""
    monkeypatch.setattr(limits, "finite_model", lambda band, orders, **_: Shifted(SLOPE))
    shipped = read_table()
    table = dict(shipped, channels=[r for r in shipped["channels"] if r["channel"] in (28, 29, 30)])
    row = table["channels"][1]
    frozen = cosmologies.cosmology(frozen=True)  # the forecast of record on any build (test_cosmologies)
    result = power_limit.power_limits([29], table, edges=(1.5, 1.6), workers=1, cosmo=frozen)
    (r,) = result["channels"]
    assert r["search"]["fraction"] == 1.0 and r["searched_limit_mK2"] == row["a_tol"]
    assert result["shared"]["bins"][0]["channels"] == [28, 29, 30] and result["shared"]["bins"][0]["M_b"] == 3
    assert r["shared_tolerance_mK2"] == pytest.approx(SHARED_IN_ONE_BIN, rel=1e-7)
    assert r["set_by"] == "shared_tolerance" and r["power_limit_mK2"] == r["shared_tolerance_mK2"]
    assert r["x_lim"] == math.sqrt(r["power_limit_mK2"] / row["normalization"]["power_scale"])
    assert list(r["search"]["parameters"]) == ["A", "s_NL", "aperp", "apar", "fs8", "bs8"]


def test_searches_already_made_are_reused(recorded, tmp_path, capsys, monkeypatch):
    """--resume reuses a search written to --out/searches when it is the one the run would make."""
    table = read_table()
    row = next(r for r in table["channels"] if r["channel"] == 29)
    made = dict(
        recorded_search(29),
        a_tol=row["a_tol"],
        sigma_dv=row["sigma_dv"],
        damping_information=row["damping_prior_information"],
        zeta=1.0,
    )
    assert power_limit.reusable(made, row, 1.0) and not power_limit.reusable(made, row, 0.5)
    assert not power_limit.reusable(dict(made, a_tol=2 * row["a_tol"]), row, 1.0)
    power_limit.write_search(tmp_path, 29, dict(made, power_limit_mK2=1.0))
    main(["limits", "--out", str(tmp_path), "--channels", "21,29", "--workers", "1", "--resume"])
    err = capsys.readouterr().err
    assert "searching 1 channel (1 reused)" in err and "channel 29:" not in err
    result = power_limit.read_limits(tmp_path / "power_limits.json")
    assert result["channels"][1]["searched_limit_mK2"] == 1.0  # the saved search, not a new one
    assert power_limit.read_searches(tmp_path)[21]["channel"] == 21  # each search is written as it ends
    main(["limits", "--out", str(tmp_path), "--channels", "29", "--workers", "1"])  # without --resume: searched
    assert "channel 29:" in capsys.readouterr().err


@SLOW
@pytest.mark.parametrize("c", [21, 29, 37])
def test_the_full_search_of_record(c):
    result = power_limit.power_limits([c], workers=1, cosmo=cosmologies.cosmology(frozen=True))
    (r,) = result["channels"]
    assert r["searched_limit_mK2"] == RECORD["searched"][str(c)]["power_limit_mK2"]
    assert r["power_limit_mK2"] == pytest.approx(RECORD["power_limits_mK2"][str(c)], rel=1e-7)
    assert r["set_by"] == RECORD["shared"]["channels"][str(c)]["binds"]
