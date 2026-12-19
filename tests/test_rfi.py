import itertools
import json
from importlib import resources

import numpy as np
import pytest

from rfisher import bands, residual, rfi
from rfisher.cli import main
from rfisher.science.bao import table

MOBILE = {
    "label": "mobile",
    "description": "two downlink blocks of different widths",
    "source": "made up for this test",
    "bands": "mobile.csv",
    "spectrum": "mobile.txt",
    "coherent": True,
}


def add(folder, **changes):
    """The files of an interferer on two bands of 10 and 5 MHz with a gap between them; None leaves a key out."""
    given = {k: v for k, v in {**MOBILE, **changes}.items() if v is not None}
    (folder / "mobile.json").write_text(json.dumps(given))
    (folder / "mobile.csv").write_text("channel,low_mhz,high_mhz\n1,620.0,630.0\n2,640.0,645.0\n")
    nu = np.linspace(-5, 5, 101)
    np.savetxt(folder / "mobile.txt", np.column_stack((nu, 1 - 0.02 * nu**2)))
    return folder


def test_every_file_is_an_interferer_with_a_source():
    folder = resources.files("rfisher.rfi")
    names = sorted(p.name.removesuffix(".json") for p in folder.iterdir() if p.name.endswith(".json"))
    assert names == list(rfi.INTERFERERS) == ["dtv", "dvbt2_za"]
    assert all(json.loads(folder.joinpath(f"{n}.json").read_text())["source"] for n in names)


def test_dtv_is_the_default():
    assert rfi.bands() == rfi.bands("dtv") == bands.channels()
    assert residual.template_name(rfi.entry().template) == "dtv-coherent-flat-channel-v1"


def test_south_african_dvb_t2_is_the_8_mhz_uhf_channels_of_470_to_694_mhz():
    from rfisher.telescopes import hirax

    za = rfi.bands("dvbt2_za")
    assert [b.channel for b in za] == list(range(21, 49))
    assert all(b.high_mhz - b.low_mhz == 8.0 and b.role == "dvbt2_za" for b in za)
    assert all(a.high_mhz == b.low_mhz for a, b in itertools.pairwise(za))  # contiguous
    assert (za[0].low_mhz, za[-1].high_mhz) == (470.0, 694.0)
    assert hirax.BAND_LOW_MHZ <= za[0].low_mhz and za[-1].high_mhz <= hirax.BAND_HIGH_MHZ  # inside HIRAX's band
    assert residual.template_name(rfi.entry("dvbt2_za").template) == "dvbt2-coherent-flat-channel-v1"


def test_an_unknown_interferer_is_refused(tmp_path, capsys):
    with pytest.raises(ValueError, match="unknown interferer 'nope'; choose one of"):
        rfi.entry("nope")
    for extra in (["--rfi", "nope"], ["--rfi", "dtv", "--bands", "mine.csv"]):
        with pytest.raises(SystemExit) as error:
            main(["table", "--out", str(tmp_path), *extra])
        assert error.value.code == 2
    assert "not allowed with" in capsys.readouterr().err


def test_templates_load_by_name():
    assert rfi.load_template("rfisher.residual:unit_power") is residual.unit_power
    assert rfi.load_template("flat") is residual.unit_power
    assert rfi.load_template("dtv") is rfi.entry("dtv").template
    for spec in ("rfisher.residual", ":unit_power", "rfisher.residual:"):
        with pytest.raises(ValueError):
            rfi.load_template(spec)
    with pytest.raises(TypeError):
        rfi.load_template("rfisher.residual:MODEL")


def test_a_new_file_is_read_as_an_interferer(tmp_path):
    new = rfi.read(add(tmp_path), "mobile")
    assert [(b.channel, b.low_mhz, b.high_mhz, b.role) for b in new.bands] == [
        (1, 620.0, 630.0, "mobile"),
        (2, 640.0, 645.0, "mobile"),
    ]
    assert residual.template_name(new.template) == "coherent-spectrum-v1:mobile"
    # noise-like across frequency, any spectrum is flat
    assert rfi.read(add(tmp_path, coherent=False), "mobile").template is residual.unit_power


@pytest.mark.parametrize(
    "changes, message",
    [
        ({"source": None}, r"needs \['source'\]"),
        ({"width_mhz": 6}, r"unknown keys \['width_mhz'\]"),
        ({"coherent": "yes"}, "coherent must be true or false"),
    ],
)
def test_a_bad_interferer_file_is_refused(tmp_path, changes, message):
    with pytest.raises(ValueError, match=f"mobile.json: .*{message}"):
        rfi.read(add(tmp_path, **changes), "mobile")


def test_a_new_interferer_runs_from_the_command_line(tmp_path, monkeypatch):
    """Its bands, of their own widths, with its own spectrum and with the flat template."""
    from rfisher.science.bao import figures

    monkeypatch.setitem(rfi.INTERFERERS, "mobile", rfi.read(add(tmp_path), "mobile"))
    args = ["table", "--out", str(tmp_path), "--rfi", "mobile", "--damping", "local", "--workers", "1"]
    main([*args, "--template", "mobile"])
    own = table.read_table(tmp_path / "channel_table.json")
    main(args)
    flat = table.read_table(tmp_path / "channel_table.json")
    assert own["inputs"]["rfi"] == {"name": "mobile", "label": "mobile", "description": MOBILE["description"]}
    assert own["inputs"]["residual"] == "coherent-spectrum-v1:mobile"
    assert [r["high_mhz"] - r["low_mhz"] for r in own["channels"]] == [10.0, 5.0]
    assert all(r["a_tol"] > 0 for r in own["channels"] + flat["channels"])
    assert "per channel, flat additive mobile power" in figures.summary_title(flat)
