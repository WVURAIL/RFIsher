"""The survey's damping prior: the identity it rests on, and how the table and finite model use it."""

from itertools import pairwise

import numpy as np
import pytest

from rfisher import read_table
from rfisher.bands import channels
from rfisher.science.bao import damping, overview
from rfisher.science.bao.table import build_table, row
from rfisher.science.bao.tolerance import DV_WEIGHTS, FITTED, target_tolerance, tolerance
from rfisher.telescopes import chime

NAMES = list(FITTED) + ["_Pres"]
PER_BIN = [p for p in FITTED if p != "s_NL"]
DECLARATION = {"model": "random correlated blocks (test)", "power_units": "mK^2", "support": None, "quadrature": None}


def random_bin(rng, scale=1.0):
    """A positive-definite fitted block with a residual row, in the order of NAMES."""
    n = len(FITTED)
    root = rng.normal(size=(n, n)) * scale
    block = root @ root.T + n * scale**2 * np.eye(n)
    F = np.zeros((n + 1, n + 1))
    F[:n, :n] = block
    F[:n, n] = F[n, :n] = rng.normal(size=n) * scale
    return F


def joint(bins, residual_in):
    """The joint Fisher matrix of bins that share s_NL, and its residual projection from one bin."""
    k = len(bins)
    size = k * len(PER_BIN) + 1
    F, B = np.zeros((size, size)), np.zeros(size)
    for i, Fi in enumerate(bins):
        rows = list(range(i * len(PER_BIN), (i + 1) * len(PER_BIN))) + [size - 1]
        order = [NAMES.index(p) for p in PER_BIN + ["s_NL"]]
        F[np.ix_(rows, rows)] += Fi[np.ix_(order, order)]
        if i == residual_in:
            B[rows] += Fi[order, NAMES.index("_Pres")]
    return F, B


def test_marginal_information_is_the_inverse_marginal_variance():
    F = random_bin(np.random.default_rng(1))
    covariance = np.linalg.inv(F[: len(FITTED), : len(FITTED)])
    assert damping.marginal_information(F, NAMES) == pytest.approx(1 / covariance[1, 1], rel=1e-12)


@pytest.mark.parametrize("seed", [2, 3, 4])
def test_a_channel_with_the_prior_equals_the_joint_fit_that_shares_s_nl(seed):
    rng = np.random.default_rng(seed)
    bins = [random_bin(rng, scale) for scale in (1.0, 3.0, 0.5, 2.0)]
    channel = 2
    F, B = joint(bins, channel)
    covariance = np.linalg.inv(F)
    start = channel * len(PER_BIN)
    dilations = [start + PER_BIN.index("aperp"), start + PER_BIN.index("apar")]
    sigma_dv = np.sqrt(DV_WEIGHTS @ covariance[np.ix_(dilations, dilations)] @ DV_WEIGHTS)
    response_dv = DV_WEIGHTS @ (covariance @ B)[dilations] / sigma_dv
    rest = sum(damping.marginal_information(b, NAMES) for i, b in enumerate(bins) if i != channel)
    t = tolerance(bins[channel], NAMES, rest)
    assert t["sigma_dv"] == pytest.approx(sigma_dv, rel=1e-10)
    assert t["response_dv"] == pytest.approx(response_dv, rel=1e-9)
    weighted = target_tolerance(bins[channel], NAMES, "dv", damping_information=rest)
    assert weighted["response"] == pytest.approx(response_dv, rel=1e-9)
    # the survey information is additive, so the rest is the survey minus the channel
    survey = {"information": sum(damping.marginal_information(b, NAMES) for b in bins)}
    prior = damping.channel_prior(damping.marginal_information(bins[channel], NAMES), survey)
    assert prior["prior_information"] == pytest.approx(rest, rel=1e-12)


def test_no_prior_is_the_channel_alone_and_a_large_prior_fixes_s_nl():
    F = random_bin(np.random.default_rng(5))
    assert tolerance(F, NAMES, 0.0) == tolerance(F, NAMES)
    keep = [p for p in FITTED if p != "s_NL"]
    fixed = target_tolerance(F, NAMES, "dv", fitted=keep)
    near = tolerance(F, NAMES, 1e12)
    assert near["sigma_dv"] == pytest.approx(fixed["sigma"], rel=1e-8)
    assert near["response_dv"] == pytest.approx(fixed["response"], rel=1e-6)


def test_the_prior_never_loosens_the_distance_error():
    F = random_bin(np.random.default_rng(6))
    errors = [tolerance(F, NAMES, info)["sigma_dv"] for info in (0.0, 1.0, 10.0, 1e3)]
    assert all(a >= b for a, b in pairwise(errors))


@pytest.mark.parametrize("information", [-1.0, np.inf, np.nan])
def test_an_invalid_prior_is_refused(information):
    with pytest.raises(ValueError, match="prior"):
        tolerance(random_bin(np.random.default_rng(7)), NAMES, information)


def test_a_channel_cannot_hold_more_than_the_survey():
    with pytest.raises(ValueError, match="survey bins must contain the channel"):
        damping.channel_prior(2.0, {"information": 1.0})
    with pytest.raises(ValueError):
        damping.channel_prior(-1.0, {"information": 1.0})


def test_a_survey_that_is_the_channel_leaves_no_prior():
    # one bin, the channel itself: nothing is shared, and the row is that of the channel fitted alone
    F = random_bin(np.random.default_rng(8))

    def backend(band, template, telescope):
        return {"F": F, "names": NAMES, "z_center": band.z_center, "normalization": None, "declaration": DECLARATION}

    band = channels()[5]
    survey = damping.survey_information(backend=backend, edges=(band.z_min, band.z_max))
    shared, alone = row(band, backend=backend, damping=survey), row(band, backend=backend, damping="local")
    assert shared["damping"]["prior_information"] == 0.0 and shared["damping"]["prior_sigma"] is None
    for key in ("sigma_dv", "response_dv", "a_tol", "dilations", "condition"):
        assert shared[key] == alone[key]
    # roundoff either way is no prior; a channel that truly holds more than the survey is still refused
    for own in (1.0 + 1e-13, 1.0 - 1e-13):
        assert damping.channel_prior(own, {"information": 1.0})["prior_information"] == 0.0
    with pytest.raises(ValueError, match="survey bins must contain the channel"):
        damping.channel_prior(1.0 + 1e-6, {"information": 1.0})


def test_the_survey_bins_are_the_overview_bins_and_contain_every_channel():
    survey = damping.survey_bands()
    assert len(survey) == 15 == len(overview.overview_bins())
    assert [z for b in survey for z in (b.z_min, b.z_max)] == pytest.approx(
        [z for edges in overview.overview_bins() for z in edges]
    )
    low, high = min(b.low_mhz for b in survey), max(b.high_mhz for b in survey)
    assert all(low <= c.low_mhz and c.high_mhz <= high for c in channels())
    with pytest.raises(ValueError, match="increase"):
        damping.survey_bands((1.0, 0.9))


def synthetic_backend(band, template, telescope):
    """A known-answer backend: correlated blocks seeded by the band, so channel and survey bins differ."""
    rng = np.random.default_rng(int(band.low_mhz * 1000) % 2**32)
    return {
        "F": random_bin(rng, 1.0 + band.channel % 3),
        "names": NAMES,
        "z_center": band.z_center,
        "normalization": None,
        "declaration": DECLARATION,
    }


def test_the_table_records_and_applies_the_survey_prior():
    band = channels()[5]
    survey = damping.survey_information(backend=synthetic_backend)
    assert survey["information"] == pytest.approx(sum(b["information"] for b in survey["bins"]))
    assert survey["sigma"] == pytest.approx(survey["information"] ** -0.5)
    # each bin gives its marginal information: the inverse variance of s_NL in the bin's own fitted block
    n, s_nl = len(FITTED), FITTED.index("s_NL")
    by_bin = [
        1 / np.linalg.inv(synthetic_backend(b, None, "chime")["F"][:n, :n])[s_nl, s_nl] for b in damping.survey_bands()
    ]
    assert [b["information"] for b in survey["bins"]] == pytest.approx(by_bin, rel=1e-12)
    assert survey["information"] == pytest.approx(sum(by_bin), rel=1e-12)
    shared = row(band, backend=synthetic_backend)
    alone = row(band, backend=synthetic_backend, damping="local")
    F = synthetic_backend(band, None, "chime")["F"]
    own = damping.marginal_information(F, NAMES)
    assert shared["damping"]["channel_information"] == pytest.approx(own)
    assert shared["damping_prior_information"] == pytest.approx(survey["information"] - own)
    assert shared["response_dv"] == pytest.approx(tolerance(F, NAMES, survey["information"] - own)["response_dv"])
    assert alone["damping"] == {"mode": "local", "prior_information": 0.0, "channel_information": own}
    assert alone["response_dv"] == pytest.approx(tolerance(F, NAMES)["response_dv"])
    # a target takes the same prior as the distance
    prior = survey["information"] - own
    targeted = row(band, backend=synthetic_backend, target="dv")["target"]
    expected = target_tolerance(F, NAMES, "dv", damping_information=prior)
    assert targeted["response"] == pytest.approx(expected["response"], rel=1e-12)
    assert targeted["sigma"] == pytest.approx(expected["sigma"], rel=1e-12)
    assert targeted["response"] != pytest.approx(target_tolerance(F, NAMES, "dv")["response"], rel=1e-6)
    local_target = row(band, backend=synthetic_backend, target="dv", damping="local")["target"]
    assert local_target["response"] == pytest.approx(target_tolerance(F, NAMES, "dv")["response"], rel=1e-12)
    t = build_table([band], workers=1, backend=synthetic_backend)
    assert t["inputs"]["damping"]["mode"] == "survey"
    assert t["inputs"]["damping"]["information"] == pytest.approx(survey["information"])
    assert t["channels"][0]["response_dv"] == pytest.approx(shared["response_dv"])
    assert build_table([band], workers=1, backend=synthetic_backend, damping="local")["inputs"]["damping"] == {
        "mode": "local"
    }
    # the table holds its own copy of the survey: editing the table leaves the survey as it was
    given = build_table([band], workers=1, backend=synthetic_backend, damping=survey)["inputs"]["damping"]
    assert given["bins"] == survey["bins"] and given["bins"] is not survey["bins"]
    given["bins"][0]["information"] = -1.0
    given["z_edges"].clear()
    assert survey["bins"][0]["information"] > 0 and len(survey["z_edges"]) == 16


def test_a_survey_bin_without_positive_information_is_refused():
    def backend(band, template, telescope):
        out = synthetic_backend(band, template, telescope)
        if band.channel == 3:  # the fourth survey bin: s_NL loses its information
            out["F"][NAMES.index("s_NL"), NAMES.index("s_NL")] = -5.0
        return out

    with pytest.raises(ValueError, match="z = 1.1 to 1.2 holds no positive information"):
        damping.survey_information(backend=backend)


def test_an_unknown_damping_or_telescope_is_refused():
    band = channels()[0]
    with pytest.raises(ValueError, match="damping"):
        row(band, backend=synthetic_backend, damping="shared")
    with pytest.raises(ValueError, match="Overview bins"):
        damping.survey_information("chord", backend=synthetic_backend)


def test_on_chime_the_survey_holds_far_more_than_any_channel():
    survey = damping.default_survey_information()
    assert len(survey["bins"]) == 15 and survey["information"] > 0
    # the prior of every row of the shipped table. 1e-8: m_p and m_e come from the installed SciPy's CODATA edition,
    # which moves the brightness prefactor by 1.35e-9 between the 2018 and 2022 editions (3.6e-9 here)
    assert survey["information"] == pytest.approx(read_table()["inputs"]["damping"]["information"], rel=1e-8)
    r = row(channels()[18])  # channel 32
    assert r["damping"]["mode"] == "survey"
    # a 6 MHz slice is a small part of the survey's grip on s_NL
    assert r["damping"]["channel_information"] < 0.05 * survey["information"]


def test_an_indefinite_nuisance_block_is_refused():
    F = random_bin(np.random.default_rng(9))
    i, j = NAMES.index("aperp"), NAMES.index("apar")
    F[i, j] = F[j, i] = 10 * np.sqrt(F[i, i] * F[j, j])  # the dilation block is no longer positive definite
    with pytest.raises(ValueError, match="not positive definite"):
        damping.marginal_information(F, NAMES)
    with pytest.raises(ValueError, match="shape"):
        damping.marginal_information(F[:-1, :-1], NAMES)
    with pytest.raises(ValueError, match="real"):
        damping.marginal_information(F + 1j, NAMES)


@pytest.mark.parametrize("information", [np.inf, np.nan, 0.0, -1.0])
def test_a_survey_without_finite_positive_information_is_refused(information):
    with pytest.raises(ValueError, match="survey's information"):
        damping.channel_prior(1.0, {"information": information})


@pytest.mark.parametrize("edges", [(0.8, np.nan, 1.0), (0.8, np.inf), (-0.5, 0.8), (0.8,)])
def test_bad_survey_edges_are_refused(edges):
    with pytest.raises(ValueError, match="edges"):
        damping.survey_bands(edges)


def test_a_band_outside_the_survey_takes_no_survey_prior():
    from rfisher.bands import Band

    survey = {"information": 1.0, "z_edges": list(chime.SURVEY_Z_EDGES)}
    damping.check_contains(survey, channels()[0])
    for band in (Band(1, 790.0, 796.0), Band(2, 400.0, 406.0), Band(3, 786.0, 792.0)):  # above, below, partly
        with pytest.raises(ValueError, match="not inside the survey"):
            damping.check_contains(survey, band)


def test_the_cached_survey_cannot_be_changed_by_a_caller(monkeypatch):
    calls = []

    def computed(telescope="chime", backend=None, edges=None):
        calls.append(telescope)
        return {"information": 2.0, "z_edges": [0.8, 2.51], "bins": [{"information": 2.0}]}

    monkeypatch.setattr(damping, "survey_information", computed)
    damping._default_survey_information.cache_clear()
    try:
        first = damping.default_survey_information()
        first["information"] = -1.0
        first["bins"][0]["information"] = -1.0
        second = damping.default_survey_information()
        assert second["information"] == 2.0 and second["bins"][0]["information"] == 2.0 and calls == ["chime"]
    finally:
        damping._default_survey_information.cache_clear()
