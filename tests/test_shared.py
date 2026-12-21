"""The shared tolerance of a redshift bin, against the dissertation's record (tests/data/power_limits_6358b525.json).

The record was made with this package's forecast. On the machine of record (NumPy 2.5.4, SciPy
1.18.1) every number agrees exactly; RFISHER_EXACT=1 asks for that. Elsewhere the forecast runs on the saved P(k)
split (cosmology(frozen=True)), and what is left between builds is quadrature and linear-algebra roundoff and the
CODATA edition of SciPy, which the table's test bounds at 1e-7 of a tolerance (test_cosmologies.py).
"""

import json
import os
from pathlib import Path

import pytest

from rfisher import bands, cosmologies, residual, rfi
from rfisher.bands import Band
from rfisher.science.bao import damping, forecast
from rfisher.science.bao.shared import (
    DAMPINGS,
    _piece_projection,
    joint_shift,
    mode_volume,
    overlap,
    share,
    shared_tolerances,
)
from rfisher.science.bao.tolerance import tolerance

RECORD = json.loads((Path(__file__).parent / "data" / "power_limits_6358b525.json").read_text())
SHARED = RECORD["shared"]
RTOL = 0 if os.environ.get("RFISHER_EXACT") else 1e-7


def close(value, expected):
    return value == pytest.approx(expected, rel=RTOL, abs=0)


def test_share_of_the_recorded_responses_is_the_recorded_tolerance():
    """Equation eq:sharedtol on the record's own responses and counts: the same arithmetic, so exact."""
    counts = [b["M_b"] for b in SHARED["bins"]]
    for c, row in SHARED["channels"].items():
        if "shared" not in row:
            continue
        power = [1.0 if b in row["bins"] else 0.0 for b in range(len(counts))]
        for k in DAMPINGS:
            got = share(row["response_per_mK2"][k], power, counts)
            assert got == row[k], (c, k)
            half = share(row["response_per_mK2"][k], power, counts, zeta=0.5)
            assert half["tolerance_mK2"] == 0.5 * got["tolerance_mK2"] and half["bin"] == got["bin"]


def recorded_rows():
    return [dict(row, channel=int(c)) for c, row in SHARED["channels"].items()]


def test_the_limits_of_record_do_not_hold_together():
    """The shared tolerance splits a bin among the channels that overlap it; every channel also shifts the other
    bins through the shared damping. With the 23 television channels at their limits of record the overlapping
    channels keep each bin within one error, and the sum over all of them does not."""
    limits = {c: RECORD["power_limits_mK2"][str(c)] for c in range(14, 37)}
    rows = recorded_rows()
    joint = joint_shift(rows, limits)
    assert len(joint["shift"]) == len(joint["worst"]) == 15
    for b in SHARED["bins"]:
        inside = joint_shift(rows, {c: limits[c] for c in b["channels"]})["worst"][b["bin"]] if b["channels"] else 0
        assert inside <= 1 + 1e-12, b
    over = [i for i, v in enumerate(joint["shift"]) if abs(v) > 1]
    assert over == [0, 7, 8, 9, 12, 13] and joint["shift"][12] == pytest.approx(-1.9727109753647303, rel=1e-12)
    assert all(w >= abs(v) for w, v in zip(joint["worst"], joint["shift"], strict=True))
    # one common factor that holds every bin, whichever channels are kept: 1 / the largest worst case
    assert 1 / max(joint["worst"]) == pytest.approx(0.5069166302048439, rel=1e-12)
    # five channels at 95% of their limits are enough to exceed one error, in z = 1.6 to 1.7
    five = joint_shift(rows, {c: 0.95 * limits[c] for c in (21, 23, 24, 25, 26)})
    assert five["shift"][8] == pytest.approx(1.0208444432119683, rel=1e-12)
    # a channel left out has no residual, and the control can be given one
    assert joint_shift(rows, {})["shift"] == [0.0] * 15
    assert joint_shift(rows, {37: RECORD["power_limits_mK2"]["37"]})["worst"][0] > 0
    assert joint_shift(rows, limits, damping="own")["shift"][12] == 0.0  # with its own damping a bin stands alone


@pytest.mark.parametrize(
    "powers, damping, message",
    [({99: 1.0}, "shared", "no channels"), ({29: -1.0}, "shared", "not negative"), ({29: 1.0}, "survey", "damping")],
)
def test_a_joint_shift_of_bad_input_is_refused(powers, damping, message):
    with pytest.raises(ValueError, match=message):
        joint_shift(recorded_rows(), powers, damping=damping)


def test_overlap_is_the_covered_fraction_of_the_bin():
    b = {"low_mhz": 500.0, "high_mhz": 520.0}
    assert overlap(Band(1, 505.0, 511.0), b) == 0.3
    assert overlap(Band(2, 517.0, 523.0), b) == 0.15
    assert overlap(Band(3, 520.0, 526.0), b) == 0.0


def test_a_coherent_template_keeps_the_width_of_its_channel_in_a_bin(monkeypatch):
    """A top hat's shape along the line of sight comes from the channel's 6 MHz. In a survey bin, 22 MHz here, the
    channel's residual keeps that shape and does not take the bin's width, which would put its first null at
    0.034 Mpc^-1 instead of 0.124. Channel 29 lies inside one bin, where the joint fit is the bin alone with the
    other bins as a prior on s_NL."""
    integrate = forecast.integrate
    monkeypatch.setattr(forecast, "integrate", lambda p, *orders: integrate(p, 2, 4))  # coarse, for the time
    edges, channel, top_hat = (1.4, 1.5, 1.6, 1.7), bands.channel(29), rfi.load_template("dtv")
    got = shared_tolerances([channel], edges=edges, workers=1, template=top_hat)
    (row,) = got["channels"]
    assert row["bins"] == [1] and got["bins"][1]["channels"] == [29]

    survey = damping.survey_bands(edges)
    clean = [forecast.channel_fisher(b) for b in survey]
    prior = sum(damping.marginal_information(F, names) for i, (F, names, _) in enumerate(clean) if i != 1)
    p = clean[1][2]
    placed = overlap(channel, {"low_mhz": survey[1].low_mhz, "high_mhz": survey[1].high_mhz}) * mode_volume(channel)
    placed /= residual.normalization(p["cosmo"], p["expt"])["mode_volume"]
    assert row["bin_power_per_unit_power"][1] == placed

    def response(template):
        F, names, _ = forecast.channel_fisher(survey[1], template=template)
        return tolerance(F, names, prior)["response_dv"] * placed

    channel_width, bin_width = response(top_hat.piece(-3.0, 3.0)), response(top_hat)
    assert row["response_per_mK2"]["shared"][1] == pytest.approx(channel_width, rel=1e-9)
    assert row["shared"]["tolerance_mK2"] == pytest.approx(1 / abs(channel_width), rel=1e-9)
    assert channel_width / bin_width > 1.5  # with the bin's width the response would be about half

    class Bound:  # a channel-dependent template that cannot be cut to a part of its channel
        def bind(self, cosmo, expt, k_range=None):
            return residual.unit_power

    with pytest.raises(ValueError, match=r"give it piece\(low, high\)"):
        shared_tolerances([channel], edges=edges, workers=1, template=Bound())


def test_a_spectrum_with_no_power_in_a_part_of_its_channel_is_refused():
    """A channel across a bin edge is split by bandwidth, and each part takes the spectrum's shape over it. A
    spectrum that is zero over one part has no shape there, and the refusal names the channel and the part."""
    offsets = [i / 10 - 3 for i in range(61)]  # MHz from the channel's center, power in the upper half only
    lobe = residual.spectrum((offsets, [float(x > 0) for x in offsets]), coherent=True, model="upper lobe")
    channel = bands.channel(29)
    lower = Band(0, channel.low_mhz - 16.0, channel.low_mhz + 3.0)  # a bin that ends at the channel's center
    message = r"channel 29, its part from 560 to 563 MHz in a survey bin: the spectrum has no power across the band"
    with pytest.raises(ValueError, match=message):
        _piece_projection((channel, lower), {"template": lobe})


@pytest.fixture(scope="module")
def computed():
    """The shared tolerances of the DTV channels and the control on CHIME's Overview bins (15 bin forecasts)."""
    cosmo = None if os.environ.get("RFISHER_EXACT") else cosmologies.cosmology(frozen=True)
    return shared_tolerances(**({} if cosmo is None else {"cosmo": cosmo}))


def test_bins_and_counts_are_those_of_record(computed):
    assert [{k: b[k] for k in ("bin", "z", "channels", "M_b")} for b in computed["bins"]] == [
        {k: b[k] for k in ("bin", "z", "channels", "M_b")} for b in SHARED["bins"]
    ]
    assert [b["mhz"] for b in computed["bins"]] == [b["mhz"] for b in SHARED["bins"]]
    assert computed["zeta"] == SHARED["zeta"]


def test_shared_tolerances_reproduce_the_record(computed):
    rows = {str(r["channel"]): r for r in computed["channels"]}
    assert set(rows) == set(SHARED["channels"])
    for c, expected in SHARED["channels"].items():
        row = rows[c]
        assert row["bins"] == expected["bins"], c
        for k in DAMPINGS:
            assert all(map(close, row["response_per_mK2"][k], expected["response_per_mK2"][k])), (c, k)
        if c == "37":  # the control: in no count, no shared tolerance
            assert row["role"] == "control" and "shared" not in row
            continue
        for k in DAMPINGS:
            assert row[k]["bin"] == expected[k]["bin"], (c, k)
            assert close(row[k]["tolerance_mK2"], expected[k]["tolerance_mK2"]), (c, k)
            assert row[k]["per_bin_mK2"].keys() == expected[k]["per_bin_mK2"].keys()


def test_power_limit_is_the_smaller_of_the_searched_limit_and_the_shared_tolerance(computed):
    """power_limits.json of record: min(searched limit, shared tolerance), the control at its searched limit."""
    rows = {str(r["channel"]): r for r in computed["channels"]}
    for c, limit in RECORD["power_limits_mK2"].items():
        searched = RECORD["searched"][c]["power_limit_mK2"]
        if c == "37":
            assert limit == searched
            continue
        a_share = rows[c]["shared"]["tolerance_mK2"]
        assert close(min(searched, a_share), limit), c
        assert (a_share < searched) == (SHARED["channels"][c]["binds"] == "shared_tolerance"), c
