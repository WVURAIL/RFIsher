"""The shared tolerance of a redshift bin, against the dissertation's record (tests/data/power_limits_6358b525.json).

The record was made with RFIsher 143bed0, whose forecast is this one's. On the machine of record (NumPy 2.5.4, SciPy
1.18.1) every number agrees exactly; RFISHER_EXACT=1 asks for that. Elsewhere the forecast runs on the saved P(k)
split (cosmology(frozen=True)), and what is left between builds is quadrature and linear-algebra roundoff and the
CODATA edition of SciPy, which the table's test bounds at 1e-7 of a tolerance (test_cosmologies.py).
"""

import json
import os
from pathlib import Path

import pytest

from rfisher import cosmologies
from rfisher.bands import Band
from rfisher.science.bao.shared import DAMPINGS, overlap, share, shared_tolerances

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


def test_overlap_is_the_covered_fraction_of_the_bin():
    b = {"low_mhz": 500.0, "high_mhz": 520.0}
    assert overlap(Band(1, 505.0, 511.0), b) == 0.3
    assert overlap(Band(2, 517.0, 523.0), b) == 0.15
    assert overlap(Band(3, 520.0, 526.0), b) == 0.0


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
