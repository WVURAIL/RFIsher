"""The shipped table, and that one channel rebuilds to it."""

import json
from functools import partial

import pytest

from rfisher import read_table
from rfisher.bands import channel, channels
from rfisher.science.bao.results import DECLARED
from rfisher.science.bao.table import CSV_COLUMNS, SCHEMA, build_table, row, write_table


def assert_reciprocal(r):
    """a_tol |R| = 1 to rounding, on the distance and on a target; a zero response has a null tolerance."""
    for response, a_tol in [(r["response_dv"], r["a_tol"])] + (
        [(r["target"]["response"], r["target"]["a_tol"])] if "target" in r else []
    ):
        if response == 0:
            assert a_tol is None and r["unbounded"] is True
        else:
            assert a_tol * abs(response) == pytest.approx(1, rel=1e-15, abs=0)


@pytest.fixture(scope="module")
def fresh19():
    """Channel 19 forecast now, with a target, as row() assembles it."""
    return row(channel(19), target="aperp")


def test_the_shipped_table_covers_every_channel():
    t = read_table()
    assert t["schema"] == SCHEMA
    assert [r["channel"] for r in t["channels"]] == [b.channel for b in channels()]
    for r in t["channels"]:
        assert_reciprocal(r)
        assert 0.01 < r["sigma_dv"] < 0.02
        assert all(0.015 < s < 0.05 for s in r["dilations"]["sigma"])


def test_a_fresh_row_keeps_its_reciprocal_through_the_files(fresh19, tmp_path):
    assert_reciprocal(fresh19)
    t = read_table()
    write_table(dict(t, channels=[fresh19]), tmp_path)
    (reloaded,) = read_table(tmp_path / "channel_table.json")["channels"]
    assert reloaded == fresh19  # floats round-trip exactly through the JSON
    assert_reciprocal(reloaded)


def test_a_channel_rebuilds_to_the_shipped_row(fresh19):
    shipped = next(r for r in read_table()["channels"] if r["channel"] == 19)
    fresh = fresh19
    assert fresh["normalization"]["power_scale"] == pytest.approx(shipped["normalization"]["power_scale"], rel=1e-10)
    for key in ("z_center", "sigma_dv"):
        assert fresh[key] == pytest.approx(shipped[key], rel=1e-5, abs=0), key
    # The comparison is with a table built elsewhere. The two dilation responses partly cancel in D_V, and the
    # fitted BAO template (RadioFisher's spline_pk_nobao) moves in its last digits between numpy and scipy builds:
    # the largest change measured across builds is 3.2e-5 of a tolerance (channel 16, review of 2026-12-13,
    # RFI-05). Each response is compared to 1e-4 of the larger dilation response, three times that.
    scale = max(abs(v) for v in shipped["dilations"]["response"])
    for fr, sh in zip(fresh["dilations"]["response"], shipped["dilations"]["response"], strict=True):
        assert abs(fr - sh) <= 1e-4 * scale
    assert abs(fresh["response_dv"] - shipped["response_dv"]) <= 1e-4 * scale


def test_write_and_read(tmp_path):
    t = read_table()
    small = dict(t, channels=t["channels"][:2])
    js, cs = write_table(small, tmp_path)
    assert read_table(js) == json.loads(js.read_text())
    header, first = cs.read_text().splitlines()[:2]
    assert header.split(",") == CSV_COLUMNS and first.startswith("14,dtv,470.0,476.0,")


def test_a_foreign_file_is_refused(tmp_path):
    bad = tmp_path / "x.json"
    bad.write_text(json.dumps({"schema": "other"}))
    with pytest.raises(ValueError):
        read_table(bad)


def test_empty_channel_selection_is_refused():
    with pytest.raises(ValueError, match="at least one"):
        build_table([])


def test_nonpositive_worker_count_is_refused():
    with pytest.raises(ValueError, match="workers"):
        build_table(workers=0)


def test_a_row_with_a_template_and_a_target():
    from test_residual import doubled

    from rfisher import residual

    base, other = row(channel(19)), row(channel(19), template=doubled, target="aperp")
    assert "target" not in base and base["normalization"] is not None
    assert other["normalization"] is None
    assert other["residual"]["model"].endswith(":doubled") and base["residual"]["model"] == residual.MODEL
    assert other["response_dv"] == pytest.approx(2 * base["response_dv"], rel=1e-12)
    assert other["target"]["weights"] == {"aperp": 1.0}
    assert other["target"]["response"] == pytest.approx(2 * base["dilations"]["response"][0], rel=1e-12)


def test_the_table_records_only_options_that_differ(monkeypatch):
    import rfisher.science.bao.table as module

    monkeypatch.setattr(module, "row", lambda band, **options: {"channel": band.channel})
    default = build_table([channel(19)], workers=1)
    assert "target" not in default["inputs"] and "telescope" not in default["inputs"]
    assert default["inputs"]["experiment"] == "CHIME (CHIME Overview), inter-cylinder baselines only"
    assert default["inputs"]["baselines"] == "inter-cylinder"
    assert default["provenance"]["baseline_density"] == read_table()["provenance"]["baseline_density"]
    assert build_table([channel(19)], workers=1, target="fs8")["inputs"]["target"] == "fs8"


def test_an_unknown_telescope_is_refused():
    with pytest.raises(ValueError, match="telescope"):
        build_table([channel(19)], workers=1, telescope="nope")


def synthetic_backend(band, template, telescope):
    """A backend with a known answer: diagonal dilation errors of 0.02 and B on aperp only."""
    import numpy as np

    names = ["A", "s_NL", "aperp", "apar", "fs8", "bs8", "_Pres"]
    F = np.diag([1.0, 1.0, 2500.0, 2500.0, 1.0, 1.0, 0.0])
    F[2, 6] = F[6, 2] = 5e4
    return {
        "F": F,
        "names": names,
        "z_center": band.z_center,
        "normalization": None,
        "declaration": {
            "model": "diagonal known answer (test)",
            "power_units": "Jy^2",
            "support": {"frequency_mhz": [400.0, 800.0]},
            "quadrature": None,
        },
    }


def test_another_backend_fills_the_row():
    r = row(channel(19), backend=synthetic_backend, target="aperp")
    assert r["dilations"]["bias_per_unit_a"] == pytest.approx([20.0, 0.0])
    assert r["target"]["response"] == pytest.approx(1000.0)
    assert r["z_center"] == channel(19).z_center and r["normalization"] is None
    t = build_table([channel(19)], workers=1, backend=synthetic_backend)
    assert t["inputs"]["backend"].endswith(":synthetic_backend")


def test_an_unknown_backend_is_refused():
    with pytest.raises(ValueError, match="backend"):
        build_table([channel(19)], workers=1, backend="nope")


def test_another_telescope_is_one_more_description(monkeypatch):
    """A telescope added as plain data runs, and the table names it and the n(x) file its forecast read."""
    import math

    from rfisher import pk_cache, telescopes
    from rfisher.telescopes import chime

    # CHIME at twice the system temperature
    hot = dict(chime.CHIME, **{"Tsys_tot(z)": lambda z: 110e3})
    monkeypatch.setitem(telescopes.TELESCOPES, "hot", telescopes.Telescope("CHIME at 110 K", hot, {"all": hot["n(d)"]}))
    r = row(channel(19), telescope="hot", damping="local")
    assert r["sigma_dv"] > 0 and math.isfinite(r["a_tol"]) and r["a_tol"] > 0
    assert r["normalization"]["temperature_mK"] == 110e3
    t = build_table([channel(19)], workers=1, telescope="hot", damping="local")
    assert t["inputs"]["telescope"] == "hot" and t["inputs"]["experiment"] == "CHIME at 110 K, all baselines"
    density = chime.CHIME["n(d)"]
    assert t["inputs"]["baselines"] == "all"
    assert t["provenance"]["baseline_density"] == {"name": "nd_CHIME_all.dat", "sha256": pk_cache.file_sha256(density)}


def test_another_backend_declares_its_model_units_and_support(tmp_path):
    """A row of another backend carries that backend's declaration, not RadioFisher's inputs, through the files."""
    from rfisher.science.bao import figures

    t = build_table([channel(19)], workers=1, backend=synthetic_backend, damping="local")
    declared = synthetic_backend(channel(19), None, "chime")["declaration"]
    assert t["inputs"]["declaration"] == declared and t["inputs"]["power_units"] == "Jy^2"
    for inherited in ("cosmology", "experiment", "baselines", "retained_hours", "quadrature", "strength_normalization"):
        assert inherited not in t["inputs"], inherited
    assert set(t["provenance"]) == {"rfisher", "python", "numpy", "scipy"}
    write_table(t, tmp_path)
    reloaded = read_table(tmp_path / "channel_table.json")
    (r,) = reloaded["channels"]
    assert r["residual"]["power_units"] == "Jy^2" and r["declaration"] == declared
    assert reloaded["inputs"] == t["inputs"]
    assert figures.summary_title(reloaded).endswith("forecast per 6 MHz channel, flat additive DTV power, D_V")


def test_the_radiofisher_backend_declares_what_the_table_records():
    from rfisher.science.bao import forecast

    declared = forecast.declaration()
    assert set(DECLARED) <= set(declared) and declared["power_units"] == "mK^2"
    assert declared["quadrature"] == read_table()["inputs"]["quadrature"]
    assert declared["support"]["frequency_mhz"] == [400.0, 800.0]


def undeclared_backend(band, template, telescope):
    out = synthetic_backend(band, template, telescope)
    del out["declaration"]
    return out


def test_a_backend_that_declares_nothing_is_refused():
    with pytest.raises(ValueError, match="does not declare"):
        row(channel(19), backend=undeclared_backend, damping="local")


@pytest.mark.parametrize("method", ["spawn", "forkserver"])
def test_a_backend_registered_at_run_time_reaches_spawned_workers(monkeypatch, method):
    """Python 3.14 starts workers with forkserver on Linux; their registry of backends starts clean."""
    import multiprocessing

    import rfisher.science.bao.table as module
    from rfisher.science.bao import forecast

    monkeypatch.setitem(forecast.BACKENDS, "synthetic", synthetic_backend)
    monkeypatch.setattr(
        module,
        "ProcessPoolExecutor",
        partial(module.ProcessPoolExecutor, mp_context=multiprocessing.get_context(method)),
    )
    t = build_table([channel(19), channel(20)], workers=2, backend="synthetic", damping="local")
    assert t["inputs"]["backend"] == "synthetic"
    assert [r["dilations"]["bias_per_unit_a"] for r in t["channels"]] == [[20.0, 0.0], [20.0, 0.0]]


def test_a_backend_workers_cannot_import_is_refused_before_they_start():
    def nested(band, template, telescope):
        return synthetic_backend(band, template, telescope)

    with pytest.raises(ValueError, match="module-level function"):
        build_table([channel(19), channel(20)], workers=2, backend=nested, damping="local")


def silent_backend(band, template, telescope):
    """A residual with no projection on any fitted parameter: zero response."""
    out = synthetic_backend(band, template, telescope)
    out["F"][2, 6] = out["F"][6, 2] = 0.0
    return out


def test_a_zero_response_is_unbounded_and_strict_json(tmp_path):
    r = row(channel(19), backend=silent_backend, damping="local", target="aperp")
    assert r["response_dv"] == 0 and r["a_tol"] is None and r["target"]["a_tol"] is None and r["unbounded"] is True
    t = build_table([channel(19)], workers=1, backend=silent_backend, damping="local", target="aperp")
    js, cs = write_table(t, tmp_path)
    assert "Infinity" not in js.read_text() and '"a_tol": null' in js.read_text()
    assert_reciprocal(read_table(js)["channels"][0])
    assert cs.read_text().splitlines()[1].split(",")[CSV_COLUMNS.index("a_tol")] == ""


def edited(tmp_path, change):
    t = read_table()
    t = dict(t, channels=[dict(r) for r in t["channels"]])
    change(t["channels"])
    path = tmp_path / "edited.json"
    path.write_text(json.dumps(t))
    return path


@pytest.mark.parametrize(
    "change, message",
    [
        (lambda rows: rows[0].update(a_tol=2 * rows[0]["a_tol"]), "1/|response|"),
        (lambda rows: rows[1].update(channel=rows[0]["channel"]), "distinct"),
        (lambda rows: rows[0].pop("sigma_dv"), "lacks"),
        (lambda rows: rows[0].update(sigma_dv=-rows[0]["sigma_dv"]), "positive"),
        (lambda rows: rows[0].update(a_tol=None), "1/|response|"),
    ],
)
def test_a_table_that_breaks_its_identities_is_refused(tmp_path, change, message):
    with pytest.raises(ValueError, match=message):
        read_table(edited(tmp_path, change))
    t = json.loads(edited(tmp_path, change).read_text())
    with pytest.raises(ValueError, match=message):
        write_table(t, tmp_path / "out")


def test_nonstandard_json_is_refused(tmp_path):
    path = edited(tmp_path, lambda rows: None)
    path.write_text(path.read_text().replace(str(read_table()["channels"][0]["a_tol"]), "Infinity", 1))
    with pytest.raises(ValueError, match="Infinity"):
        read_table(path)


def test_a_band_the_forecast_cannot_take_is_refused_before_it_runs():
    from rfisher.bands import Band

    # outside CHIME's 400 to 800 MHz
    with pytest.raises(ValueError, match="outside the telescope's band"):
        build_table([Band(99, 800.0, 806.0)], workers=1, damping="local")
    # inside the receiver but above the survey (404.6 to 789.2 MHz): no rest of the survey to take as a prior
    beyond = Band(98, 790.0, 796.0)
    with pytest.raises(ValueError, match="not inside the survey"):
        build_table([beyond], workers=1, backend=synthetic_backend)
    with pytest.raises(ValueError, match="not inside the survey"):
        row(beyond, backend=synthetic_backend)
    assert build_table([beyond], workers=1, backend=synthetic_backend, damping="local")["channels"][0]["a_tol"] > 0


def test_provenance_names_only_the_package_checkout(tmp_path):
    """An installed copy inside an unrelated repository has no commit; a local path is not recorded."""
    import subprocess

    from rfisher.science.bao.table import _git_commit, provenance

    package = tmp_path / "repo" / "site-packages" / "rfisher"
    package.mkdir(parents=True)
    (package / "__init__.py").write_text("")
    (tmp_path / "repo" / "other.txt").write_text("x")
    git = ["git", "-C", str(tmp_path / "repo"), "-c", "user.name=t", "-c", "user.email=t@t"]
    subprocess.run(git[:3] + ["init", "-q"], check=True)
    subprocess.run(git + ["add", "other.txt"], check=True)
    subprocess.run(git + ["commit", "-q", "-m", "unrelated"], check=True)
    assert _git_commit(package) is None
    subprocess.run(git + ["add", "."], check=True)
    subprocess.run(git + ["commit", "-q", "-m", "package"], check=True)
    assert _git_commit(package) is not None
    assert provenance()["radiofisher"] == {
        "package": "rfisher.science.bao.radiofisher",
        "derived_from": {
            "url": "https://github.com/WVURAIL/RadioFisher",
            "version": "1.2.0",
            "commit": "be8c93baebc87b0a5fa7826062d799e3290bf5d7",
        },
    }
