"""The residual of foreground subtraction: RadioFisher's foreground power, off unless a telescope sets epsilon_fg.

The reference, tests/data/foreground_fe25f96.json, is RadioFisher's own baofisher.Cfg at commit fe25f96 with its
foreground components and its default epsilon_fg = 1e-6, made by tools/foreground_reference.py; this test imports
nothing of RadioFisher.
"""

import json
from pathlib import Path

import numpy as np
import pytest

from rfisher import bands, cosmologies, telescopes
from rfisher.science.bao import forecast
from rfisher.science.bao import radiofisher as rf

ORDERS = {"radial_order": 4, "angular_order": 8}  # coarse: the test compares two forecasts
REFERENCE = json.loads((Path(__file__).parent / "data" / "foreground_fe25f96.json").read_text())


def test_the_foreground_components_are_radiofishers():
    assert {key: list(v) if isinstance(v, tuple) else v for key, v in rf.FOREGROUNDS.items()} == REFERENCE[
        "foregrounds"
    ]


@pytest.mark.parametrize("z", ["0.8", "1.4"])
def test_the_foreground_power_is_radiofishers(z):
    expt = {"nu_line": REFERENCE["nu_line"], "epsilon_fg": REFERENCE["epsilon_fg"]}
    ours = rf.foreground_power(np.array(REFERENCE["q"]), np.array(REFERENCE["y"]), {"z": float(z)}, expt)
    np.testing.assert_allclose(ours, REFERENCE["z"][z], rtol=1e-15, atol=0)
    assert ours[0] == 4 * rf.INF_NOISE * REFERENCE["epsilon_fg"] ** 2  # q = 0, each component INF_NOISE


def test_the_foreground_power_scales_as_epsilon_squared_and_reads_the_components():
    q, y = np.array([10.0, 100.0]), np.array([1.0, 1.0])
    one = rf.foreground_power(q, y, {"z": 1.0}, {"nu_line": 1420.0, "epsilon_fg": 1e-5})
    two = rf.foreground_power(q, y, {"z": 1.0}, {"nu_line": 1420.0, "epsilon_fg": 2e-5})
    np.testing.assert_allclose(two, 4 * one, rtol=1e-15)
    synchrotron = {"A": (700.0,), "nx": (2.4,), "mx": (-2.8,), "l_p": 1000.0, "nu_p": 130.0}
    alone = rf.foreground_power(q, y, {"z": 1.0, "foregrounds": synchrotron}, {"nu_line": 1420.0, "epsilon_fg": 1e-5})
    np.testing.assert_allclose(alone, 1e-10 * 700.0 * (1000.0 / (2 * np.pi * q)) ** 2.4 * (710.0 / 130.0) ** -2.8)


@pytest.fixture(scope="module")
def channel_29():
    return forecast.prepare(bands.channel(29), cosmo=cosmologies.cosmology(frozen=True), expt=telescopes.experiment())


def test_the_residual_foregrounds_add_to_the_total_power_and_are_off_without_epsilon(channel_29):
    c, e = channel_29["cosmo"], channel_29["expt"]
    k, mu = np.linspace(0.02, 0.3, 40), np.linspace(0.05, 0.95, 40)
    off, names = rf.fisher_integrands(k, mu, c, e, paired=True)
    on, same = rf.fisher_integrands(k, mu, c, dict(e, epsilon_fg=1e-4), paired=True)
    assert names == same
    q, y = c["r"] * k * np.sqrt(1 - mu**2), c["rnu"] * k * mu
    cs, cn = rf.signal_power(q, y, c, e), rf.noise_power(q, y, c, e)
    assert np.array_equal(rf.total_power(q, y, cs, cn, c, e), cs + cn)
    cf = rf.foreground_power(q, y, c, dict(e, epsilon_fg=1e-4))
    np.testing.assert_allclose(rf.total_power(q, y, cs, cn, c, dict(e, epsilon_fg=1e-4)), cs + cn + cf, rtol=1e-15)
    live = cn < rf.INF_NOISE
    assert live.any() and np.any(cf[live] > 0.01 * cn[live])  # large enough to matter here
    for row_on, row_off in zip(on, off, strict=True):
        np.testing.assert_allclose(row_on[live], (row_off * (cs + cn) / (cs + cn + cf))[live], rtol=1e-12, atol=0)


def test_a_telescope_file_sets_the_residual_foregrounds(tmp_path):
    shipped = telescopes.entry("chord")
    mine = shipped._replace(experiment=dict(shipped.experiment, epsilon_fg=1e-5))
    again = telescopes.load(telescopes.write(mine, tmp_path / "mine.json"))
    assert again.experiment["epsilon_fg"] == 1e-5 and telescopes.experiment(telescope=again)["epsilon_fg"] == 1e-5
    assert "epsilon_fg" not in telescopes.experiment(telescope="chord")
    given = json.loads((tmp_path / "mine.json").read_text())
    for bad in (0, -1e-5, "1e-5"):
        given["experiment"]["epsilon_fg"] = bad
        (tmp_path / "bad.json").write_text(json.dumps(given))
        with pytest.raises(ValueError, match="bad.json: experiment epsilon_fg must be a finite, positive number"):
            telescopes.load(tmp_path / "bad.json")


def test_residual_foregrounds_widen_the_forecast():
    chime = telescopes.entry("chime")
    dirty = chime._replace(experiment=dict(chime.experiment, epsilon_fg=1e-4))
    band = bands.channel(29)
    clean_f, names, _ = forecast.band_fisher(band, telescope=chime, template=None, **ORDERS)
    dirty_f, same, _ = forecast.band_fisher(band, telescope=dirty, template=None, **ORDERS)
    assert names == same
    clean, dirty = (np.sqrt(np.diag(np.linalg.inv(f))) for f in (clean_f, dirty_f))
    assert np.all(dirty > clean)
