"""A telescope, cosmology and interferer of one's own, as files: a copy of a shipped one gives its rows bit for bit."""

import json
import multiprocessing
import pickle
import re
import shutil
from functools import partial
from pathlib import Path

import numpy as np
import pytest

from rfisher import cosmologies, pk_cache, residual, rfi, telescopes
from rfisher.bands import Band
from rfisher.cli import main
from rfisher.science.bao import damping, forecast, limits, shared, table
from rfisher.telescopes import baselines, chord
from rfisher.telescopes.temperature import SystemTemperature

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "docs" / "examples"


def chord_file(folder: Path, **changes) -> Path:
    """The shipped CHORD written by hand as a telescope file, beside a copy of its baseline table."""
    shutil.copy(chord.table_file(), folder / "nd_CHORD.dat")
    experiment = {k: v for k, v in chord.CHORD.items() if k not in ("Tsys_tot(z)", "n(d)")}
    experiment["Tsys_K"] = chord.T_SYS_K
    given = {"description": "CHORD (nominal)", "experiment": experiment, "baselines": {"all": "nd_CHORD.dat"}}
    for key, value in changes.items():
        target = given["experiment"] if key in experiment or key in ("Ncyl", "Tsys_K") else given
        if value is None:
            target.pop(key)
        else:
            target[key] = value
    path = folder / "my_chord.json"
    path.write_text(json.dumps(given, indent=1))
    return path


def cosmology_file(folder: Path) -> Path:
    """The shipped Planck 2018 as a cosmology file, beside a copy of its P(k) table."""
    shutil.copy(cosmologies.pk_table_path("planck2018"), folder)
    given = json.loads((Path(cosmologies.__file__).parent / "planck2018.json").read_text())
    path = folder / "my_planck2018.json"
    path.write_text(json.dumps(given, indent=1))
    return path


def interferer_file(folder: Path) -> Path:
    """The shipped South African DVB-T2 as an interferer file (its name, dvbt2_za, is the role of its bands)."""
    for name in ("dvbt2_za.json", "dvbt2_za.csv"):
        shutil.copy(Path(rfi.__file__).parent / name, folder)
    return folder / "dvbt2_za.json"


@pytest.fixture(scope="module")
def own(tmp_path_factory):
    folder = tmp_path_factory.mktemp("own")
    return chord_file(folder), cosmology_file(folder), interferer_file(folder)


def without_time(rows):
    return [{k: v for k, v in r.items() if k != "seconds"} for r in rows]


def test_copies_of_shipped_inputs_give_their_rows_bit_for_bit(own, tmp_path, monkeypatch):
    """CHORD, Planck 2018 and DVB-T2 by name and as files of one's own: the same rows to the last bit, through the
    command line and two spawned workers (which receive the files' contents, not their names)."""
    spawn = multiprocessing.get_context("spawn")
    monkeypatch.setattr(table, "ProcessPoolExecutor", partial(table.ProcessPoolExecutor, mp_context=spawn))
    telescope, cosmology, interferer = (str(p) for p in own)
    common = ["table", "--channels", "30,41", "--damping", "local", "--workers", "2"]
    named = ["--telescope", "chord", "--cosmology", "planck2018", "--rfi", "dvbt2_za", "--template", "dvbt2_za"]
    files = ["--telescope", telescope, "--cosmology", cosmology, "--rfi", interferer, "--template", interferer]
    main([*common, "--out", str(tmp_path / "named"), *named])
    main([*common, "--out", str(tmp_path / "files"), *files])
    by_name, by_file = (table.read_table(tmp_path / k / "channel_table.json") for k in ("named", "files"))
    assert [r["channel"] for r in by_file["channels"]] == [30, 41]
    assert without_time(by_file["channels"]) == without_time(by_name["channels"])  # every number, bit for bit
    # the inputs differ only in how the three are named, and the files are recorded by name and SHA-256
    given = by_file["inputs"]
    assert {k for k in given if given[k] != by_name["inputs"].get(k)} == {"telescope", "cosmology", "rfi"}
    assert (given["telescope"], given["cosmology"], given["rfi"]["name"]) == (
        "my_chord.json",
        "my_planck2018.json",
        "dvbt2_za.json",
    )
    assert given["experiment"] == by_name["inputs"]["experiment"] == "CHORD (nominal), all baselines"
    record = by_file["provenance"]
    for key in ("pk_table", "baseline_density"):
        assert record[key] == by_name["provenance"][key]
    for key, path in zip(("telescope", "cosmology", "rfi"), own, strict=True):
        assert record[key]["file"] == path.name and record[key]["sha256"] == pk_cache.file_sha256(path)
        assert key not in by_name["provenance"]
    assert record["telescope"]["description"] == "CHORD (nominal)"


def test_the_files_hold_the_shipped_inputs(own):
    telescope, cosmology, interferer = own
    named, mine = telescopes.experiment(telescope="chord"), telescopes.experiment(telescope=telescope)
    assert {k: v for k, v in mine.items() if k != "n(d)"} == {k: v for k, v in named.items() if k != "n(d)"}
    assert Path(mine["n(d)"]).read_bytes() == Path(named["n(d)"]).read_bytes()
    assert telescopes.describe(telescope) == telescopes.describe("chord")
    assert telescopes.label(telescope) == "my_chord.json" and telescopes.label("chord") == "chord"
    assert isinstance(telescopes.resolve(str(telescope)), telescopes.Telescope)
    assert telescopes.resolve("chord") == "chord"
    assert cosmologies.parameters(cosmology) == cosmologies.parameters("planck2018")
    assert Path(cosmologies.pk_table_path(cosmology)).parent == telescope.parent
    assert rfi.bands(interferer) == rfi.bands("dvbt2_za")
    assert residual.template_name(rfi.load_template(str(interferer))) == "dvbt2-coherent-flat-channel-v1"


def test_shipped_telescopes_are_plain_data():
    """A Telescope crosses to a worker process as data: T_sys is a SystemTemperature, equal to the value it held."""
    assert pickle.loads(pickle.dumps(telescopes.TELESCOPES)) == telescopes.TELESCOPES
    assert [telescopes.experiment(telescope=t)["Tsys_tot(z)"](1.0) for t in ("chime", "chord", "hirax")] == [
        55e3,
        30e3,
        50e3,
    ]


def test_a_system_temperature_table_is_interpolated_in_frequency():
    constant = SystemTemperature(30)
    assert constant(0.5) == 30e3 and constant(np.array([1.0, 2.0])) == 30e3
    table_ = SystemTemperature((40.0, 60.0), (400.0, 800.0))
    z = 1420.405751768 / np.array([400.0, 600.0, 800.0]) - 1
    np.testing.assert_allclose(table_(z), [40e3, 50e3, 60e3], rtol=1e-12)
    assert pickle.loads(pickle.dumps(table_)) == table_ and table_.range_mhz == (400.0, 800.0)
    with pytest.raises(ValueError, match="covers 400 to 800 MHz"):
        table_(1420.405751768 / 850 - 1)
    for kelvin, frequency in (((40.0,), (400.0,)), ((40.0, 50.0), (800.0, 400.0)), ((40.0, -1.0), (400.0, 800.0))):
        with pytest.raises(ValueError):
            SystemTemperature(kelvin, frequency)
    for bad in (0, -1, float("nan"), True, "30"):
        with pytest.raises(ValueError):
            SystemTemperature(bad)


@pytest.mark.parametrize(
    "changes, message",
    [
        ({"baselines": None}, r"a telescope needs \['baselines'\]"),
        ({"colour": "red"}, r"unknown keys \['colour'\]"),
        ({"mode": "cylinder"}, "mode must be one of"),
        ({"Ddish": None}, r"the experiment needs \['Ddish'\]"),
        ({"Ncyl": 4}, r"unknown experiment keys \['Ncyl'\] \(cylinders only\)"),
        ({"Ndish": -1}, "Ndish must be a finite, positive number"),
        ({"Tsys_K": "30 K"}, "Tsys_K: T_sys must be"),
        ({"Tsys_K": {"frequency_mhz": [300, 1000], "kelvin": [30, 40]}}, "covers 300 to 1000 MHz, not the band"),
        ({"baselines": {"all": "missing.dat"}}, r"the baseline table of 'all', .*missing.dat, is not a file"),
        ({"survey_z_edges": [0.5, 0.4]}, "increasing redshifts"),
        ({"survey_z_edges": [3.0, 4.0]}, "the survey bins, 284.081 to 355.101 MHz, leave the band, 300 to 1500 MHz"),
    ],
)
def test_a_bad_telescope_file_is_refused(tmp_path, changes, message):
    with pytest.raises(ValueError, match=f"my_chord.json: .*{message}"):
        telescopes.load(chord_file(tmp_path, **changes))


def test_a_telescope_file_that_is_not_one_is_refused(tmp_path, capsys):
    broken = tmp_path / "broken.json"
    broken.write_text("{")
    with pytest.raises(ValueError, match="broken.json: "):
        telescopes.load(broken)
    with pytest.raises(ValueError, match="no telescope file 'missing.json'"):
        telescopes.entry("missing.json")
    with pytest.raises(SystemExit) as error:
        main(["table", "--out", str(tmp_path), "--telescope", str(broken)])
    assert error.value.code == 2 and "broken.json" in capsys.readouterr().err


def test_a_band_outside_a_telescope_file_and_survey_damping_without_bins_are_usage_errors(tmp_path, capsys):
    telescope = str(EXAMPLES / "telescope.json")  # 400 to 800 MHz, no survey bins
    bands = tmp_path / "bands.csv"
    bands.write_text("channel,low_mhz,high_mhz\n1,850.0,856.0\n")
    with pytest.raises(SystemExit) as error:
        main(["table", "--out", str(tmp_path), "--telescope", telescope, "--bands", str(bands), "--damping", "local"])
    assert error.value.code == 2 and "outside the telescope's band, 400 to 800 MHz" in capsys.readouterr().err
    with pytest.raises(SystemExit) as error:
        main(["table", "--out", str(tmp_path), "--telescope", telescope, "--rfi", str(EXAMPLES / "interferer.json")])
    assert error.value.code == 2 and "telescope.json has none" in (err := capsys.readouterr().err)
    assert "--damping local" in err


def test_write_gives_a_telescope_file_that_loads_back(tmp_path):
    """A shipped telescope written out is a start for one's own: the file and copies of its tables."""
    path = telescopes.write("chime", tmp_path / "my_chime.json")
    assert sorted(p.name for p in tmp_path.iterdir()) == ["my_chime.json", "nd_CHIME_all.dat", "nd_CHIME_inter.dat"]
    mine = telescopes.load(path)
    assert mine.survey_z_edges == telescopes.entry("chime").survey_z_edges and mine.source == str(path.resolve())
    for selection in ("inter-cylinder", "all"):
        named = telescopes.experiment(baselines=selection)
        written = telescopes.experiment(baselines=selection, telescope=mine)
        assert {k: v for k, v in written.items() if k != "n(d)"} == {k: v for k, v in named.items() if k != "n(d)"}
        assert Path(written["n(d)"]).read_bytes() == Path(named["n(d)"]).read_bytes()
    assert telescopes.write(mine, path) == path  # its own tables are already in place
    (tmp_path / "nd_CHIME_all.dat").write_text("0 0\n1 1\n")
    with pytest.raises(ValueError, match="in the way"):
        telescopes.write("chime", path)
    hot = telescopes.entry("chime")._replace(experiment=dict(telescopes.entry("chime").experiment))
    hot.experiment["Tsys_tot(z)"] = lambda z: 110e3
    with pytest.raises(TypeError, match="SystemTemperature"):
        telescopes.write(hot, tmp_path / "hot.json")


def recording_backend(band, template, telescope, cosmology=cosmologies.DEFAULT_COSMOLOGY):
    """The test backend of test_damping (a known answer), refusing a telescope file passed by its name."""
    from test_damping import synthetic_backend

    assert not isinstance(telescope, str) or telescope in telescopes.TELESCOPES, telescope
    assert telescopes.experiment(telescope=telescope)["survey_numax"] == 800.0
    return synthetic_backend(band, template, telescope)


def test_a_telescope_file_with_survey_bins_takes_the_survey_prior_in_spawned_workers(tmp_path, monkeypatch):
    spawn = multiprocessing.get_context("spawn")
    monkeypatch.setattr(table, "ProcessPoolExecutor", partial(table.ProcessPoolExecutor, mp_context=spawn))
    path = telescopes.write("chime", tmp_path / "my_chime.json")
    survey = damping.survey_information(telescopes.load(path), backend=recording_backend)
    assert survey["information"] == damping.survey_information(backend=recording_backend)["information"]
    bands = [Band(19, 548.0, 554.0), Band(20, 554.0, 560.0)]
    t = table.build_table(bands, workers=2, telescope=path, backend=recording_backend, cosmology="planck2018")
    assert t["inputs"]["telescope"] == "my_chime.json" and t["inputs"]["damping"]["mode"] == "survey"
    assert t["inputs"]["damping"]["information"] == survey["information"]
    assert t["provenance"]["telescope"]["sha256"] == pk_cache.file_sha256(path)
    assert "cosmology" not in t["provenance"]  # a shipped cosmology is named in the inputs alone


def test_a_telescope_workers_cannot_receive_and_a_backend_without_cosmologies_are_refused():
    from test_damping import synthetic_backend

    hot = telescopes.entry("chime")._replace(experiment=dict(telescopes.entry("chime").experiment))
    hot.experiment["Tsys_tot(z)"] = lambda z: 110e3
    bands = [Band(19, 548.0, 554.0), Band(20, 554.0, 560.0)]
    with pytest.raises(ValueError, match="plain data"):
        table.build_table(bands, workers=2, telescope=hot, backend=synthetic_backend, damping="local")
    assert table.build_table(bands[:1], workers=1, telescope=hot, backend=synthetic_backend, damping="local")
    with pytest.raises(ValueError, match="takes no cosmology keyword"):
        table.build_table(bands, workers=1, backend=synthetic_backend, damping="local", cosmology="planck2018")


def test_cosmology_and_interferer_files_are_checked(tmp_path):
    path = tmp_path / "mine.json"
    given = json.loads((Path(cosmologies.__file__).parent / "planck2018.json").read_text())
    path.write_text(json.dumps(given))
    with pytest.raises(ValueError, match=r"mine.json: its pk_table, .*pk_planck2018.dat, is not a file"):
        cosmologies.load(path)
    path.write_text(json.dumps(dict(given, colour="red")))
    with pytest.raises(ValueError, match=r"mine.json: unknown keys \['colour'\]"):
        cosmologies.load(path)
    with pytest.raises(ValueError, match="no cosmology file 'missing.json'"):
        cosmologies.entry("missing.json")
    # an interferer's files may be absolute, and its name is its file's
    bands = tmp_path / "elsewhere.csv"
    bands.write_text("channel,low_mhz,high_mhz\n1,600.0,606.0\n")
    keys = {"label": "Mine", "description": "mine", "source": "a test", "spectrum": "level", "coherent": False}
    (tmp_path / "mine_rfi.json").write_text(json.dumps(dict(keys, bands=str(bands))))
    mine = rfi.entry(str(tmp_path / "mine_rfi.json"))
    assert mine.bands == [Band(1, 600.0, 606.0, "mine_rfi")] and mine.template is residual.unit_power
    assert rfi.label(mine) == "mine_rfi.json"
    with pytest.raises(ValueError, match="no interferer file 'missing.json'"):
        rfi.entry("missing.json")
    with pytest.raises(ValueError, match="named NAME.json"):
        rfi.load(bands)


def no_forecast(band, template, telescope):
    raise AssertionError("a forecast ran")


def test_a_telescope_or_cosmology_that_differs_from_its_file_is_refused(tmp_path):
    """A table records the SHA-256 of the file, so an object read from it must still hold the file's values. Only
    the retained hours may differ. The refusal comes before any forecast."""
    from test_damping import synthetic_backend

    path, band = chord_file(tmp_path), [Band(19, 548.0, 554.0)]
    read = telescopes.load(path)
    longer = telescopes.observing(telescopes.observing(read, 100), 200)
    named = {"file": "my_chord.json", "sha256": pk_cache.file_sha256(path)}
    assert table.given_inputs(read) == {"telescope": {"description": "CHORD (nominal)", **named}}
    assert table.given_inputs(longer) == {"telescope": {"description": longer.description, **named}}
    made = table.build_table(band, workers=1, telescope=longer, backend=synthetic_backend, damping="local")
    assert made["provenance"]["telescope"] == table.given_inputs(longer)["telescope"]
    # the object changes after it is read
    fewer = read._replace(experiment=dict(read.experiment, Ndish=read.experiment["Ndish"] // 2))
    with pytest.raises(ValueError, match="this telescope differs from my_chord.json, the file it was read from"):
        table.given_inputs(fewer)
    assert table.given_inputs(fewer._replace(source=None)) == {"telescope": {"description": "CHORD (nominal)"}}
    # the file changes after it is read
    chord_file(tmp_path, Sarea=0.5 * chord.CHORD["Sarea"])
    for stale in (read, longer):
        with pytest.raises(ValueError, match="this telescope differs from my_chord.json"):
            table.given_inputs(stale)
        with pytest.raises(ValueError, match="this telescope differs from my_chord.json"):
            table.build_table(band, workers=1, telescope=stale, backend=no_forecast, damping="local")
    again = table.given_inputs(telescopes.load(path))["telescope"]
    assert again == table.given_inputs(path)["telescope"] and again["sha256"] != named["sha256"]

    path = cosmology_file(tmp_path)
    read = cosmologies.load(path)
    assert table.given_inputs(cosmology=read) == table.given_inputs(cosmology=path)
    given = json.loads(path.read_text())
    given["parameters"]["h"] += 0.01
    path.write_text(json.dumps(given))
    with pytest.raises(ValueError, match="this cosmology differs from my_planck2018.json"):
        table.given_inputs(cosmology=read)
    with pytest.raises(ValueError, match="this cosmology differs from my_planck2018.json"):
        table.build_table(band, workers=1, cosmology=read, backend=no_forecast, damping="local")
    assert table.given_inputs(cosmology=cosmologies.load(path)) == table.given_inputs(cosmology=path)


def test_a_loaded_telescope_with_its_baseline_tables_in_another_order_is_refused(tmp_path):
    """The first baseline table is the default selection, so the order is one of the file's values. Dictionaries
    compare equal in any order."""
    read = telescopes.load(telescopes.write("chime", tmp_path / "example.json"))
    turned = read._replace(baselines=dict(reversed(read.baselines.items())))
    assert turned.baselines == read.baselines
    assert (telescopes.baselines_used(read), telescopes.baselines_used(turned)) == ("inter-cylinder", "all")
    assert table.given_inputs(read._replace(baselines=dict(read.baselines))) == table.given_inputs(read)
    with pytest.raises(ValueError, match="this telescope differs from example.json"):
        table.given_inputs(turned)
    with pytest.raises(ValueError, match="this telescope differs from example.json"):
        table.build_table([Band(29, 560.0, 566.0)], workers=1, telescope=turned, backend=no_forecast, damping="local")


def test_retained_hours_other_than_the_file_s_are_those_observing_recorded(tmp_path):
    """The comparison leaves the retained hours to telescopes.observing, which ends the description in them: a table
    records the description under any backend, and the hours themselves only under RadioFisher. Hours that differ
    from the file's in any other way are refused, with the way to record them."""
    from test_damping import synthetic_backend

    refusal = "retained hours are not those of my_chord.json.*set other hours with telescopes.observing"
    path, band = chord_file(tmp_path), [Band(19, 548.0, 554.0)]
    read = telescopes.load(path)
    by_hand = read._replace(experiment=dict(read.experiment, retained_hours=100.0))
    assert telescopes.retained_hours(by_hand) == 100.0 and by_hand.description == read.description
    with pytest.raises(ValueError, match=refusal):
        table.given_inputs(by_hand)
    observed = telescopes.observing(read, 100.0)
    assert observed.description == read.description + ", 100 retained hours"
    made = table.build_table(band, workers=1, telescope=observed, backend=synthetic_backend, damping="local")
    assert "retained_hours" not in made["inputs"]
    assert made["provenance"]["telescope"]["description"].endswith(", 100 retained hours")
    # the note holds the hours in full, so hours that differ from it in any digit are refused
    assert telescopes.hours_note(12345.678) == ", 12345.678 retained hours"
    assert telescopes.hours_note(1e6) == ", 1000000 retained hours"
    assert telescopes.hours_note(0.5) == ", 0.5 retained hours"
    assert telescopes.hours_note(0.1 + 0.2) == ", 0.30000000000000004 retained hours"  # all 17 digits, where needed
    assert telescopes.hours_note(2**53 + 1) == ", 9007199254740993 retained hours"  # a whole number in all its digits
    assert table.given_inputs(telescopes.observing(read, 12345.678))["telescope"]["description"].endswith(
        "12345.678 retained hours"
    )
    with pytest.raises(ValueError, match=refusal):
        table.given_inputs(observed._replace(experiment=dict(observed.experiment, retained_hours=100.00004)))
    # the description must end in the hours: an older note inside it does not count
    twice = telescopes.observing(observed, 200.0)
    assert twice.description.endswith(", 100 retained hours, 200 retained hours")
    assert table.given_inputs(twice)["telescope"]["file"] == "my_chord.json"
    with pytest.raises(ValueError, match=refusal):
        table.given_inputs(twice._replace(experiment=dict(twice.experiment, retained_hours=100.0)))
    # the file's hours change after it is read: the object still holds a year, which no description records
    given = json.loads(path.read_text())
    given["experiment"]["retained_hours"] = 100.0
    path.write_text(json.dumps(given, indent=1))
    assert telescopes.retained_hours(read) == telescopes.RETAINED_HOURS
    for backend in (no_forecast, synthetic_backend):
        with pytest.raises(ValueError, match=refusal):
            table.build_table(band, workers=1, telescope=read, backend=backend, damping="local")
    assert table.given_inputs(telescopes.load(path))["telescope"]["file"] == "my_chord.json"
    assert table.given_inputs(observed)["telescope"]["sha256"] == pk_cache.file_sha256(path)


# a coherent spectrum under the flat template's model name, where --template can load it (module:name)
flat_named = residual.spectrum(residual.level, coherent=True, model=residual.MODEL)


def test_the_flat_template_s_name_is_its_alone(tmp_path, monkeypatch, capsys):
    """A table records the flat template by its model name alone, so no other template may carry that name."""
    coherent = residual.spectrum(residual.level, coherent=True, model=residual.MODEL)
    assert coherent is not residual.unit_power
    with pytest.raises(ValueError, match="names the flat template"):
        residual.template_name(coherent)
    # build_table refuses it before any forecast, the survey bins of the default damping included
    for damping_mode in ("local", "survey"):
        with pytest.raises(ValueError, match="names the flat template"):
            table.build_table(
                [Band(19, 548.0, 554.0)], workers=1, template=coherent, backend=no_forecast, damping=damping_mode
            )
    # the command line refuses it as a usage error with the same message: `rfisher table` before the survey bins of
    # the default damping are forecast, and `rfisher limits` before it checks the table or searches
    monkeypatch.setitem(forecast.BACKENDS, "none", no_forecast)
    out = str(tmp_path / "out")
    build = ["table", "--out", out, "--channels", "19", "--workers", "1", "--backend", "none"]
    for command in (build, [*build, "--damping", "local"], ["limits", "--out", out, "--workers", "1"]):
        with pytest.raises(SystemExit) as error:
            main([*command, "--template", f"{__name__}:flat_named"])
        assert error.value.code == 2 and "names the flat template" in capsys.readouterr().err
    # noise-like across frequency is the flat template itself, whatever name is given
    assert residual.spectrum(residual.level, coherent=False, model=residual.MODEL) is residual.unit_power
    path = interferer_file(tmp_path)
    given = json.loads(path.read_text())
    assert given["coherent"] is True
    path.write_text(json.dumps(dict(given, model=residual.MODEL)))
    with pytest.raises(ValueError, match="dvbt2_za.json: model 'flat-additive-power-v1' is the flat template's name"):
        rfi.load(path)
    path.write_text(json.dumps(dict(given, model=residual.MODEL, coherent=False)))
    assert rfi.load(path).template is residual.unit_power


def test_the_power_limit_studies_take_the_files(own, monkeypatch):
    """The searched limit and the shared tolerance forecast with what the files hold (forecast.chosen)."""
    telescope, cosmology, _ = own
    options = forecast.chosen({"telescope": telescope, "cosmology": cosmology, "template": None})
    named = forecast.chosen({"telescope": "chord", "cosmology": "planck2018", "template": None})
    assert options.keys() == named.keys() == {"expt", "cosmo", "template"}
    assert {k: v for k, v in options["expt"].items() if k != "n(d)"} == {
        k: v for k, v in named["expt"].items() if k != "n(d)"
    }
    assert np.array_equal(options["cosmo"]["fbao"].y, named["cosmo"]["fbao"].y)
    assert forecast.chosen({"expt": {}}) == {"expt": {}}
    with pytest.raises(ValueError, match="not both"):
        forecast.chosen({"telescope": telescope, "expt": {}})

    class Reached(Exception):
        pass

    seen = []

    def prepared(band, **given):
        seen.append(given)
        raise Reached

    monkeypatch.setattr(forecast, "prepare", prepared)
    band = rfi.bands("dvbt2_za")[9]
    for study in (
        lambda: limits.search_limit(band, 1e-9, 0.01, telescope=telescope, cosmology=cosmology),
        lambda: shared.shared_tolerances(
            [band], edges=(1.05, 2.0), workers=1, counted="dvbt2_za", telescope=telescope, cosmology=cosmology
        ),
    ):
        with pytest.raises(Reached):
            study()
        reached = seen.pop()
        assert reached["expt"]["n(d)"] == str(telescope.parent / "nd_CHORD.dat")
        assert {k: v for k, v in reached["expt"].items() if k != "n(d)"} == {
            k: v for k, v in named["expt"].items() if k != "n(d)"
        }
        assert reached["cosmo"]["h"] == cosmologies.parameters("planck2018")["h"]
    with pytest.raises(ValueError, match="no channel has the counted role 'dtv'"):
        shared.shared_tolerances([band], edges=(1.05, 2.0), workers=1, telescope=telescope)


def test_the_example_files_load_and_the_example_table_rebuilds(tmp_path):
    """docs/examples: the README's telescope file, its baseline table from the layout, and the other two files."""
    example = json.loads((EXAMPLES / "telescope.json").read_text())
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    match = re.search(r"<!-- example: telescope-file -->\n```json\n(.*?)```", readme, re.DOTALL)
    assert match and json.loads(match.group(1)) == example
    mine = telescopes.load(EXAMPLES / "telescope.json")
    assert mine.description == example["description"] and mine.survey_z_edges is None
    layout = {"rows": 8, "columns": 8, "row_spacing_m": 7.0, "column_spacing_m": 7.0, "min_baseline_m": 6.0}
    d = (np.arange(153) + 0.5) * 0.5  # bins of 0.5 m, to two empty bins past the coverage of the longest baseline
    rebuilt = np.loadtxt(baselines.build_aperture(tmp_path / "nd.dat", d, layout, 6.0))
    np.testing.assert_allclose(rebuilt, np.loadtxt(EXAMPLES / "nd_telescope.dat"), rtol=1e-10, atol=0)
    assert [b.channel for b in rfi.bands(EXAMPLES / "interferer.json")] == [1, 2, 3]
    shutil.copy(EXAMPLES / "cosmology.json", tmp_path)  # its P(k) table is the shipped planck2018's
    shutil.copy(cosmologies.pk_table_path("planck2018"), tmp_path)
    assert cosmologies.parameters(tmp_path / "cosmology.json") == cosmologies.parameters("planck2018")


def test_the_overview_command_takes_files(own, tmp_path, monkeypatch, capsys):
    """A telescope file with survey bins and an "all" selection, and a cosmology file; the output is named by it."""
    from test_cli_and_figures import fake_forecast

    from rfisher.science.bao import overview

    seen = []
    monkeypatch.setattr(overview, "forecast", lambda bins, *a: seen.append(a) or fake_forecast(bins, *a))
    _, cosmology, _ = own
    chime = telescopes.write("chime", tmp_path / "my_chime.json")
    main(["overview", "--out", str(tmp_path), "--telescope", str(chime), "--cosmology", str(cosmology)])
    written = json.loads((tmp_path / "overview_my_planck2018.json").read_text())
    assert written["cosmology"] == "my_planck2018.json"
    assert all(isinstance(t, telescopes.Telescope) and t.source == str(chime) for _, _, t in seen)
    capsys.readouterr()
    with pytest.raises(SystemExit) as error:  # no survey bins
        main(["overview", "--out", str(tmp_path), "--telescope", str(own[0])])
    assert error.value.code == 2 and "my_chord.json' has no survey bins" in capsys.readouterr().err
