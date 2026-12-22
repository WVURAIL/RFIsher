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
import re
from concurrent.futures import Future
from pathlib import Path
from typing import ClassVar

import pytest
from test_options import SLOPE, Shifted

from rfisher import bands, cosmologies, read_table, residual, telescopes
from rfisher.cli import main
from rfisher.science.bao import forecast, limits, power_limit, shared, table

DATA = Path(__file__).parent / "data"
EXAMPLE = Path(__file__).parents[1] / "docs" / "examples" / "single_dish.json"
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


def recorded_fit(band, power, a_tol, sigma_dv, seed, **options):
    """limits.fit_ladder at a shared tolerance as the record has it, without the fits."""
    found = RECORD["shared"]["channels"][str(band.channel)]
    assert found["binds"] == "shared_tolerance" and power == found["power_limit_mK2"]
    return {
        "power_mK2": power,
        "coarse": {},
        "refits": [{"orders": found["orders"]}],
        "accepted": True,
        "bias_over_sigma": found["bias_over_sigma"],
        "orders": found["orders"],
        "order_change_over_sigma": 0.0,
        "orders_converged": True,
    }


def recorded_shared(channels=None, **options):
    """shared.shared_tolerances as the record has it (its channels keyed by number), without the forecast."""
    rows = [dict(row, channel=int(c)) for c, row in RECORD["shared"]["channels"].items()]
    return dict(RECORD["shared"], channels=rows)


@pytest.fixture
def recorded(monkeypatch):
    """The record in place of the searches, the fits at the shared tolerances, the shared forecast and the
    forecast that checks the table's inputs."""
    monkeypatch.setattr(limits, "channel_limit", recorded_search)
    monkeypatch.setattr(limits, "fit_ladder", recorded_fit)
    monkeypatch.setattr(shared, "shared_tolerances", recorded_shared)
    monkeypatch.setattr(power_limit, "check_row", lambda row, **options: None)


def test_inputs_that_do_not_give_the_table_are_refused(monkeypatch, tmp_path, capsys):
    """A telescope changed under the same name passes the comparison of names; the forecast of one row does not."""
    from rfisher.telescopes import chime
    from rfisher.telescopes.temperature import SystemTemperature

    row = read_table()["channels"][0]
    power_limit.check_row(row)  # the shipped table with the shipped inputs
    monkeypatch.setattr(limits, "channel_limit", recorded_search)
    monkeypatch.setattr(shared, "shared_tolerances", recorded_shared)
    hot = dict(chime.CHIME, **{"Tsys_tot(z)": SystemTemperature(2 * chime.T_SYS_K)})  # the same name, twice T_sys
    monkeypatch.setitem(telescopes.TELESCOPES, "chime", telescopes.TELESCOPES["chime"]._replace(experiment=hot))
    power_limit.check_table(read_table())
    with pytest.raises(power_limit.TableMismatch, match="channel 14 of the table has sigma_dv = 0.0159165 .* again"):
        power_limit.power_limits([14], workers=1)
    with pytest.raises(SystemExit) as error:  # on the command line, a usage error
        main(["limits", "--out", str(tmp_path), "--channels", "14", "--workers", "1"])
    assert error.value.code == 2 and "build it again with these inputs" in capsys.readouterr().err


def test_a_telescope_file_changed_since_the_table_is_refused(tmp_path):
    """A table records the SHA-256 of a telescope file: the file edited under its name is refused by that, before
    any forecast and whatever the edit."""
    file, conf = tmp_path / "example.json", json.loads(EXAMPLE.read_text())
    file.write_text(json.dumps(conf))
    made = {
        "inputs": {
            "experiment": conf["description"],
            "retained_hours": telescopes.retained_hours(file),
            "telescope": telescopes.label(file),
            "cosmology": cosmologies.label(cosmologies.DEFAULT_COSMOLOGY),
            "residual": residual.MODEL,
        },
        "provenance": table.given_inputs(file),
    }
    assert set(made["provenance"]["telescope"]) == {"description", "file", "sha256"}
    power_limit.check_table(made, file)  # the file the table was made with
    read = telescopes.load(file)
    conf["experiment"].update(Tsys_K=60, Nbeam=4)
    file.write_text(json.dumps(conf))
    with pytest.raises(power_limit.TableMismatch, match="telescope file example.json has changed since the table"):
        power_limit.check_table(made, file)
    with pytest.raises(ValueError, match="this telescope differs from example.json"):  # read before the edit
        power_limit.check_table(made, read)
    power_limit.check_table(dict(made, provenance={}), file)  # a table without the hash is left to check_row


@pytest.mark.parametrize("key", ["baseline_density", "pk_table"])
def test_a_baseline_or_pk_table_changed_since_the_table_is_refused(key, tmp_path, monkeypatch):
    """The forecast reads its baseline density through the telescope and its P(k) table through the cosmology,
    and either can change while the telescope and the cosmology keep their names and files. The survey's damping
    prior then changes, and a selected row may not, so check_row can pass. A table records both hashes
    (table.forecast_files) and check_table compares them."""
    saved = read_table()
    copy = tmp_path / saved["provenance"][key]["name"]
    if key == "baseline_density":
        files, selection = telescopes.entry().baselines, telescopes.baselines_used()
        copy.write_bytes(Path(files[selection]).read_bytes())
        monkeypatch.setitem(files, selection, str(copy))
    else:
        copy.write_bytes(cosmologies.pk_table_path().read_bytes())
        moved = cosmologies.entry()._replace(pk_table=str(copy))
        monkeypatch.setitem(cosmologies.COSMOLOGIES, cosmologies.DEFAULT_COSMOLOGY, moved)
    assert table.forecast_files()[key] == saved["provenance"][key]  # the same bytes at another path
    power_limit.check_table(saved)
    copy.write_bytes(copy.read_bytes() + b"\n")
    changed = re.escape(f"the {power_limit.FILES[key]} {copy.name} has changed since the table")
    with pytest.raises(power_limit.TableMismatch, match=changed):
        power_limit.check_table(saved)
    older = dict(saved["provenance"], **{key: {"name": copy.name}})  # a table that records the name and no hash
    power_limit.check_table(dict(saved, provenance=older))
    del older[key]  # or no record of the file
    power_limit.check_table(dict(saved, provenance=older))


def test_a_table_made_without_a_baseline_table_is_refused_by_a_telescope_that_reads_one():
    """Single-dish mode reads no baseline table and records None: the table of one mode is not the other's."""
    saved = read_table()
    single = dict(saved, provenance=dict(saved["provenance"], baseline_density=None))
    with pytest.raises(power_limit.TableMismatch, match="made without a baseline density table"):
        power_limit.check_table(single)


@pytest.mark.parametrize("workers", [0, -2])
def test_workers_must_be_positive(workers):
    """Zero is refused as on the command line: it would otherwise mean one process per CPU."""
    with pytest.raises(ValueError, match="workers must be positive"):
        power_limit.power_limits(channels=[29], workers=workers)
    with pytest.raises(ValueError, match="workers must be positive"):
        shared.shared_tolerances(workers=workers)


def test_inputs_that_give_the_forecast_and_another_power_scale_are_refused(tmp_path, monkeypatch):
    """Twice the system temperature on four beams: the noise goes as T_sys^2 / N_beam, so the row's error and
    response are the same, and the power scale T_sys^2 / M_c is four times the row's (a shelf limit twice too
    high, 3 dB, were the row's kept)."""
    conf = json.loads(EXAMPLE.read_text())
    one, two = tmp_path / "one.json", tmp_path / "two.json"
    one.write_text(json.dumps(conf))
    conf["experiment"].update(Tsys_K=60, Nbeam=4)
    two.write_text(json.dumps(conf))
    made = table.build_table([bands.channel(29)], workers=1, telescope=one, damping="local", target="aperp")
    (row,) = made["channels"]
    with pytest.raises(power_limit.TableMismatch, match=r"power scale 12\.5781 .* these inputs give 50\.3124"):
        power_limit.check_row(row, telescope=two)
    # the other comparisons, on one forecast of the row's own telescope
    own = forecast.channel_fisher(limits._band(row), **forecast.chosen({"telescope": one}))
    monkeypatch.setattr(forecast, "channel_fisher", lambda band, **options: own)
    power_limit.check_row(row, telescope=one)
    with pytest.raises(power_limit.TableMismatch, match="power scale none .* these inputs give 12.5781"):
        power_limit.check_row(dict(row, normalization=None), telescope=one)  # whether the row has one counts
    with pytest.raises(power_limit.TableMismatch, match="channel 29 of the table has sigma_dv = "):
        power_limit.check_row(dict(row, sigma_dv=1.001 * row["sigma_dv"]), telescope=one)
    other = dict(row["target"], sigma=1.001 * row["target"]["sigma"])
    with pytest.raises(power_limit.TableMismatch, match="channel 29 of the table has the target's sigma = "):
        power_limit.check_row(dict(row, target=other), telescope=one)


def test_every_selected_row_is_forecast_again(recorded, monkeypatch):
    """A search or a fit made earlier is reused only for a row the inputs give: each selected row is checked, and
    a row that fails stops the run before any search."""
    seen, lines = [], []
    monkeypatch.setattr(power_limit, "check_row", lambda row, **options: seen.append(row["channel"]))
    power_limit.power_limits([21, 29, 37], workers=1, progress=lines.append)
    assert seen == [21, 29, 37] and lines[0] == "table: 3 rows forecast again, 0 s"

    def refuse(row, **options):
        if row["channel"] == 29:
            raise power_limit.TableMismatch("channel 29")

    monkeypatch.setattr(power_limit, "check_row", refuse)
    monkeypatch.setattr(limits, "channel_limit", lambda *a, **k: pytest.fail("searched before the rows were checked"))
    with pytest.raises(power_limit.TableMismatch, match="channel 29"):
        power_limit.power_limits([21, 29, 37], workers=1)


def test_the_rows_are_checked_on_the_workers(tmp_path):
    """With more than one worker the rows are forecast again in worker processes, and a refusal there stops the
    run: the second row's power scale is four times what its telescope gives."""
    one = tmp_path / "one.json"
    one.write_text(EXAMPLE.read_text())
    made = table.build_table([bands.channel(28), bands.channel(29)], workers=1, telescope=one, damping="local")
    made["channels"][1]["normalization"]["power_scale"] *= 4
    with pytest.raises(power_limit.TableMismatch, match="channel 29 of the table has the power scale"):
        power_limit.power_limits(table=made, telescope=one, workers=2)


class Pool:
    """In place of ProcessPoolExecutor: notes the number of workers asked for and runs in this process."""

    sizes: ClassVar[list] = []

    def __init__(self, max_workers):
        self.sizes.append(max_workers)

    def __enter__(self):
        return self

    def __exit__(self, *error):
        return False

    def submit(self, function, *args):
        future = Future()
        future.set_result(function(*args))
        return future

    def map(self, function, items):
        return map(function, items)


def test_the_number_of_workers_caps_the_checks_the_searches_and_the_fits(recorded, monkeypatch):
    """workers is the most processes at a time in every step, also where an earlier step had nothing left to
    do: with every search reused, one worker fits the 20 shared tolerances in turn."""
    monkeypatch.setattr(power_limit, "ProcessPoolExecutor", Pool)
    monkeypatch.setattr(power_limit.os, "cpu_count", lambda: 32)
    monkeypatch.setattr(Pool, "sizes", [])
    saved = {
        r["channel"]: dict(
            recorded_search(r["channel"]),
            a_tol=r["a_tol"],
            sigma_dv=r["sigma_dv"],
            damping_information=r["damping_prior_information"],
            zeta=1.0,
        )
        for r in read_table()["channels"]
    }
    fits, lines = {}, []
    power_limit.power_limits(workers=1, searched=saved, on_fit=fits.__setitem__, progress=lines.append)
    assert Pool.sizes == [] and len(fits) == 20  # no pool: the rows, no search, and the 20 fits in turn
    assert "searching 0 channels (24 reused), 1 at a time" in lines
    for workers, searched, fitted, sizes in (
        (2, {c: s for c, s in saved.items() if c != 14}, None, [2, 2]),  # one search in turn, the fits on two
        (3, saved, None, [3, 3]),  # no search left: the cap is still three
        (None, saved, None, [24, 20]),  # one per CPU: every row and every fit at once
        (None, saved, fits, [24]),  # everything reused: only the rows
        (5, None, fits, [5, 5]),  # the searches on five, no fit left
    ):
        Pool.sizes.clear()
        power_limit.power_limits(workers=workers, searched=searched, fitted=fitted)
        assert Pool.sizes == sizes, (workers, sizes)
    Pool.sizes.clear()
    power_limit.power_limits([21, 29], workers=4)  # two rows and two searches on two, one fit in turn
    assert Pool.sizes == [2, 2]


def test_the_state_of_the_fit_at_each_limit_is_reported(recorded, monkeypatch, tmp_path):
    """A fit at a limit that is missing, rejected or still changing at the last orders is named as it ends and
    at the end of the run, where a reused search or fit prints no line of its own, and in the CSV."""

    def fit(**changes):
        monkeypatch.setattr(limits, "fit_ladder", lambda *a, **k: dict(recorded_fit(*a, **k), **changes))
        lines = []
        result = power_limit.power_limits([29, 37], workers=1, progress=lines.append)
        return result, lines

    result, lines = fit()
    assert not any(line.startswith("at the power limit") for line in lines)
    result, lines = fit(orders_converged=False, order_change_over_sigma=0.07)
    assert lines[-3] == (
        "channel 29: fit at the shared tolerance shift -0.0740 errors at orders (8, 16), refits still changing at "
        "the last orders, 0 s [1/1]"
    )
    assert lines[-2] == "at the power limit, refits still changing at the last orders: channel 29"
    assert result["channels"][0]["at_limit"]["orders_converged"] is False
    _, cs, *_ = power_limit.write_limits(result, tmp_path)
    header, first, second = (line.split(",") for line in cs.read_text().splitlines())
    states = ("fit_at_limit", "accepted_at_limit", "orders_converged_at_limit")
    assert [dict(zip(header, first, strict=True))[k] for k in states] == ["fit", "True", "False"]
    # the control keeps its search's fit; the record's searches predate orders_converged, which stays empty
    assert [dict(zip(header, second, strict=True))[k] for k in states] == ["search", "True", ""]
    result, lines = fit(accepted=False)
    assert lines[-2] == "at the power limit, fit rejected: channel 29"
    # a search reused from an earlier run prints no line as it ends: the end of the run names it
    row = next(r for r in read_table()["channels"] if r["channel"] == 37)
    saved = dict(
        recorded_search(37),
        a_tol=row["a_tol"],
        sigma_dv=row["sigma_dv"],
        damping_information=row["damping_prior_information"],
        zeta=1.0,
        orders_converged=False,
    )
    monkeypatch.setattr(limits, "fit_ladder", recorded_fit)
    lines = []
    result = power_limit.power_limits(
        [29, 37], workers=1, searched={37: saved}, fit_at_limit=False, progress=lines.append
    )
    assert "channel 37: searched limit" not in "".join(lines)
    assert lines[-3:-1] == [
        "at the power limit, not fitted: channel 29",
        "at the power limit, refits still changing at the last orders: channel 37",
    ]
    _, cs, *_ = power_limit.write_limits(result, tmp_path)
    header, first, second = (line.split(",") for line in cs.read_text().splitlines())
    assert [dict(zip(header, first, strict=True))[k] for k in states] == ["", "", ""]
    assert [dict(zip(header, second, strict=True))[k] for k in states] == ["search", "True", "False"]


def test_the_record_gives_its_power_limits_and_the_article_shelf_limits(recorded):
    lines = []
    result = power_limit.power_limits(workers=1, progress=lines.append)
    assert len(lines) == 49 and lines[0] == "table: 24 rows forecast again, 0 s"
    assert lines[1].startswith("shared tolerance") and lines[26].endswith("[24/24]")
    assert lines[2] == "searching 24 channels, 1 at a time"
    assert lines[27] == "fitting 20 channels at the shared tolerance" and lines[-2].endswith("[20/20]")
    assert lines[28] == "channel 14: fit at the shared tolerance shift -0.5907 errors at orders (4, 8), 0 s [1/20]"
    # the 23 limits together: the control is in no count, and six bins exceed one error at first order
    assert lines[-1] == (
        "joint first-order shift with 23 channels at the limits: largest -1.973 errors, in z = 2.04 to 2.2; "
        "6 of 15 bins exceed zeta = 1"
    )
    joint = result["joint"]
    assert joint["channels"] == list(range(14, 37)) and joint["largest"] == {
        "bin": 12,
        "z": [2.04, 2.2],
        "shift": joint["shift"][12],
    }
    assert joint["shift"][12] == pytest.approx(-1.9727109753647303, rel=1e-12)
    assert sorted(result["shared"]["response_per_mK2"]) == sorted(map(str, range(14, 38)))
    by_channel = {r["channel"]: r for r in result["channels"]}
    for c, limit in RECORD["power_limits_mK2"].items():
        r = by_channel[int(c)]
        assert r["power_limit_mK2"] == limit, c  # the same min of the same numbers
        binds = RECORD["shared"]["channels"][c]["binds"]
        assert r["set_by"] == binds, c
        # the finite shift at the power limit: the search's own fit, or the fit made at the shared tolerance
        at_limit, recorded_row = r["at_limit"], RECORD["shared"]["channels"][c]
        assert at_limit["power_mK2"] == limit and at_limit["accepted"] is True
        assert at_limit["fit"] == ("search" if binds == "searched_limit" else "fit"), c
        assert at_limit["bias_over_sigma"] == r["shift_at_limit_over_sigma"] == recorded_row["bias_over_sigma"], c
        assert at_limit["orders"] == recorded_row["orders"], c
        assert (r["search"]["bias_over_sigma"] == at_limit["bias_over_sigma"]) == (binds == "searched_limit"), c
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
    js, cs, folder, fits = power_limit.write_limits(result, tmp_path)
    assert power_limit.read_limits(js)["channels"] == result["channels"]
    assert sorted(p.name for p in folder.iterdir()) == ["channel_29.json", "channel_37.json"]
    assert power_limit.read_searches(tmp_path) == {c: result["searches"][str(c)] for c in (29, 37)}
    # channel 29 is fitted at its shared tolerance; the control keeps its search's fit
    assert [p.name for p in fits.iterdir()] == ["channel_29.json"]
    assert power_limit.read_searches(tmp_path, power_limit.FITS) == {29: result["fits"]["29"]}
    header, first = cs.read_text().splitlines()[:2]
    assert header.split(",") == power_limit.CSV_COLUMNS and first.startswith("29,dtv,560.0,566.0,")
    row = dict(zip(header.split(","), first.split(","), strict=True))
    assert float(row["shift_at_limit_over_sigma"]) == -0.0740126735488824  # the fit at the limit, not the search's
    assert float(row["power_scale"]) == result["channels"][0]["power_scale"]
    unfitted = power_limit.power_limits([29, 37], workers=1, fit_at_limit=False)
    assert unfitted["fits"] == {} and unfitted["channels"][0]["at_limit"] == {
        "power_mK2": unfitted["channels"][0]["power_limit_mK2"],
        "fit": None,
    }
    assert unfitted["channels"][0]["shift_at_limit_over_sigma"] is None
    assert unfitted["channels"][1]["at_limit"]["fit"] == "search"


def test_without_survey_bins_the_searched_limit_is_the_power_limit(recorded, monkeypatch):
    unbinned = telescopes.TELESCOPES["chime"]._replace(survey_z_edges=None)
    monkeypatch.setitem(telescopes.TELESCOPES, "chime", unbinned)
    result = power_limit.power_limits([29], workers=1)
    (r,) = result["channels"]
    assert result["shared"] is None and result["joint"] is None and r["shared_tolerance_mK2"] is None
    assert r["power_limit_mK2"] == r["searched_limit_mK2"] and r["set_by"] == "searched_limit"


def test_the_command_writes_the_limits(recorded, tmp_path, capsys):
    main(["limits", "--out", str(tmp_path), "--channels", "21,29", "--workers", "1", "--coupling", "0.25"])
    out, err = capsys.readouterr()
    assert [Path(p).name for p in out.split()] == ["power_limits.json", "power_limits.csv", "searches", "fits_at_limit"]
    assert "channel 21: searched limit" in err and "[2/2]" in err
    assert "fitting 1 channel at the shared tolerance" in err and "channel 29: fit at the shared tolerance" in err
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
    # the search ends at a_tol, above the shared tolerance, where the channel is fitted again from the search's
    # coarse fit at the largest sampled power below it
    fit = result["fits"]["29"]
    assert r["at_limit"] == {
        "power_mK2": r["shared_tolerance_mK2"],
        "fit": "fit",
        "accepted": True,
        "bias_over_sigma": 0.0,
        "orders": [4, 8],
        "order_change_over_sigma": 0.0,
        "orders_converged": True,
        "start_spread_over_sigma": 0.0,
    }
    assert r["search"]["start_spread_over_sigma"] == 0.0 and r["search"]["orders_converged"] is True
    assert fit["power_mK2"] == r["power_limit_mK2"] and fit["channel"] == 29 and fit["a_tol"] == row["a_tol"]
    scan = result["searches"]["29"]["scan"]
    below = max((s for s in scan if s["power_mK2"] <= fit["power_mK2"]), key=lambda s: s["power_mK2"])
    assert power_limit._seed(result["searches"]["29"], fit["power_mK2"]) == below["selected"]["theta"]
    assert power_limit._seed({}, 1.0) is None and power_limit.reusable(fit, row, 1.0)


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
    assert "searching 1 channel (1 reused)" in err and "channel 29: searched limit" not in err
    result = power_limit.read_limits(tmp_path / "power_limits.json")
    assert result["channels"][1]["searched_limit_mK2"] == 1.0  # the saved search, not a new one
    assert power_limit.read_searches(tmp_path)[21]["channel"] == 21  # each search is written as it ends
    # the fit at channel 29's shared tolerance is written as it ends and reused where it is at the same power
    assert "fitting 1 channel at the shared tolerance" in err
    saved = power_limit.read_searches(tmp_path, power_limit.FITS)
    assert list(saved) == [29] and saved[29]["power_mK2"] == result["channels"][1]["power_limit_mK2"]
    main(["limits", "--out", str(tmp_path), "--channels", "29", "--workers", "1", "--resume"])
    assert "fitting 0 channels at the shared tolerance (1 reused)" in capsys.readouterr().err
    power_limit.write_search(tmp_path, 29, dict(saved[29], power_mK2=1.0), power_limit.FITS)  # of another power
    main(["limits", "--out", str(tmp_path), "--channels", "29", "--workers", "1", "--resume"])
    assert "fitting 1 channel at the shared tolerance" in capsys.readouterr().err
    main(["limits", "--out", str(tmp_path), "--channels", "29", "--workers", "1", "--no-fit-at-limit"])
    assert "fitting" not in capsys.readouterr().err
    main(["limits", "--out", str(tmp_path), "--channels", "29", "--workers", "1"])  # without --resume: searched
    assert "channel 29: searched limit" in capsys.readouterr().err


@SLOW
@pytest.mark.parametrize("c", [21, 29, 37])
def test_the_full_search_of_record(c):
    result = power_limit.power_limits([c], workers=1, cosmo=cosmologies.cosmology(frozen=True))
    (r,) = result["channels"]
    assert r["searched_limit_mK2"] == RECORD["searched"][str(c)]["power_limit_mK2"]
    assert r["power_limit_mK2"] == pytest.approx(RECORD["power_limits_mK2"][str(c)], rel=1e-7)
    assert r["set_by"] == RECORD["shared"]["channels"][str(c)]["binds"]
