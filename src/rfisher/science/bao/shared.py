"""The shared tolerance: the one-error tolerance of a survey redshift bin split among the channels in it.

A channel's tolerance (tolerance.py) and searched limit (limits.py) hold
for the channel alone. The survey measures the distance in redshift bins,
and the shifts of the channels in one bin add. The one-error criterion of
Amara and Refregier (2008) applies to the distance of each bin, and it is
split equally among the M_b counted channels whose band overlaps bin b:

    a_share,c = min over the bins b that channel c overlaps of  zeta / (M_b |R_cb|)

R_cb is the first-order shift of the distance of bin b, in units of its
joint error, per unit residual power (mK^2) in channel c. target= puts any
target of tolerance.target_tolerance on the per-bin parameters (A, b sigma_8,
f sigma_8 and the dilations) in place of the distance. With every channel
of bin b at most at its shared tolerance, the channels that overlap the bin
shift it by at most zeta to first order, by the triangle inequality,
whichever of them are kept. The power limit of a channel is the smaller of
its searched limit and a_share.

The split covers only the channels that overlap a bin. Through the shared
s_NL a channel also shifts every bin it does not overlap, and R holds those
responses too, so each limit is a limit on one channel and the limits do
not by themselves bound the shift when many channels hold a residual at once.
joint_shift gives the shift of every bin for any set of powers: a set is
within the criterion when no bin exceeds zeta. On CHIME with all 23
television channels at their power limits, six of the 15 bins exceed one
error, the largest by a shift of 1.97 errors, in a bin that holds no
television channel (z = 2.04 to 2.2).

The joint forecast fits the survey bins together (by default CHIME's
Overview bins, telescopes.survey_z_edges), with A, b sigma_8, f sigma_8 and
the dilations per bin and one s_NL shared across them, as the published
forecast does. A channel's residual enters each bin it overlaps, weighted by
the fraction of the bin's band it covers and spread over the supported mode
volume of the bin (residual.normalization): unit power in channel c puts
overlap(c, b) M_c / M_b in bin b. A template that depends on the channel
(a coherent spectrum, residual.CoherentSpectrum) keeps the channel's shape
there: the bin is forecast once for each channel in it, with the spectrum of
the channel's part inside the bin (its piece) and unit mean over the bin's
modes. A channel that crosses a bin edge is split between the two bins by
bandwidth, whatever its spectrum: each piece keeps its own shape and takes
overlap(c, b) M_c / M_b of the channel's power. That is exact for a level
spectrum (flat, and the dtv template). A level that differs between the two
parts does not move power from one bin to the other, and a part with no
level at all has no unit mean and is refused. With one s_NL per bin ("own" damping) the joint fit falls apart into
the bins alone; that response is recorded beside the shared one as a check.

Counted channels are the bands of role "dtv" (``counted`` names another
role, such as an interferer file's name); another role (the control,
channel 37) gets its responses but no count and no shared tolerance.

``telescope`` and ``cosmology`` take a name, a file or an object, as
table.build_table does; a telescope without survey bins needs ``edges``.
"""

import itertools
import os
from concurrent.futures import ProcessPoolExecutor
from functools import partial

import numpy as np

from ... import bands as _bands
from ... import residual, telescopes
from ...bands import Band
from . import forecast
from .damping import survey_bands
from .tolerance import RESIDUAL, target_weights, tolerance

PER_BIN = ("A", "bs8", "fs8", "aperp", "apar")
COUNTED = "dtv"  # the role of the bands that share a bin's tolerance
DAMPINGS = ("shared", "own")


def bin_forecast(band: Band, **options) -> dict:
    """The forecast of one survey bin with the unit residual: its Fisher matrix, names, supported mode volume,
    frequency edges, and the bin's own sigma_dv and response_dv. ``options`` (cosmo, expt) go to forecast.prepare.
    """
    F, names, p = forecast.channel_fisher(band, **options)
    alone = tolerance(F, names)
    return {
        "F": F,
        "names": list(names),
        "mode_volume": residual.normalization(p["cosmo"], p["expt"])["mode_volume"],
        "sigma_dv": alone["sigma_dv"],
        "response_dv": alone["response_dv"],
        "low_mhz": band.low_mhz,
        "high_mhz": band.high_mhz,
    }


def mode_volume(band: Band, **options) -> float:
    """The supported mode volume of a band (residual.normalization)."""
    p = forecast.prepare(band, **options)
    return residual.normalization(p["cosmo"], p["expt"])["mode_volume"]


def _map(function, items, workers):
    items = list(items)
    workers = min(len(items), workers or os.cpu_count() or 1)
    if workers == 1:
        return [function(item) for item in items]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        return list(pool.map(function, items))


def bin_target(target=None) -> dict:
    """The weights of a target of the survey bins over the per-bin parameters PER_BIN (default: D_V, "dv")."""
    weights = target_weights("dv" if target is None else target)
    if not weights:
        raise ValueError("the target needs at least one weighted parameter")
    if unknown := sorted(set(weights) - set(PER_BIN)):
        raise ValueError(f"a target of the survey bins weighs the per-bin parameters {PER_BIN}, not {unknown}")
    return weights


def _joint_fit(bins: list, shared: bool, weights: dict):
    """The joint fit of the bins without a residual: sigma, the error of each bin's target; the rows that turn a
    projection on the joint parameters into each bin's shift and into the shift of s_NL; and, per bin, where its
    parameters sit (their indices among the bin's names and among the joint parameters)."""
    n, per = len(bins), PER_BIN + (() if shared else ("s_NL",))
    size = n * len(per) + (1 if shared else 0)
    F = np.zeros((size, size))
    layout = []
    for i, b in enumerate(bins):
        index = [b["names"].index(q) for q in per + (("s_NL",) if shared else ())]
        rows = list(range(i * len(per), (i + 1) * len(per))) + ([size - 1] if shared else [])
        F[np.ix_(rows, rows)] += b["F"][np.ix_(index, index)]
        layout.append((index, rows))
    cov = np.linalg.inv(F)
    w = np.zeros((n, size))
    for i in range(n):
        for parameter, weight in weights.items():
            w[i, i * len(per) + per.index(parameter)] = weight
    sigma = np.sqrt(np.einsum("ij,jk,ik->i", w, cov, w))
    damping = [size - 1] if shared else [i * len(per) + per.index("s_NL") for i in range(n)]
    return sigma, w @ cov, cov[damping], layout


def joint_response(bins: list, shared: bool = True, target=None):
    """The joint fit of the bins (bin_forecast results).

    Returns sigma, the error of each bin's ln D_V; R, with R[j, i] the shift of bin j's distance, in units of
    sigma[j], per unit power in bin i; and the shift of s_NL (one row, or one per bin with shared=False) per
    unit power in bin i. With a target (bin_target), sigma and R are the target's in each bin.
    """
    sigma, to_target, to_damping, layout = _joint_fit(bins, shared, bin_target(target))
    B = np.zeros((len(bins), to_target.shape[1]))  # row i: the parameter projection of unit power in bin i
    for i, (b, (index, rows)) in enumerate(zip(bins, layout, strict=True)):
        B[i, rows] = b["F"][index, b["names"].index(RESIDUAL)]
    return sigma, (to_target @ B.T) / sigma[:, None], to_damping @ B.T


def placed_response(bins: list, projections: dict, shared: bool = True, target=None) -> np.ndarray:
    """The shift of every bin's distance, in units of its joint error, for a residual whose projection on the
    parameters of bin i is projections[i] (a vector over the bin's names; a bin left out holds none of it). It is
    joint_response for a residual whose shape differs from one channel to the next: there the projection of a
    channel in a bin is the residual column of the bin's matrix with the channel's template, times its power."""
    sigma, to_target, _, layout = _joint_fit(bins, shared, bin_target(target))
    B = np.zeros(to_target.shape[1])
    for i, vector in projections.items():
        index, rows = layout[i]
        B[rows] += np.asarray(vector)[index]
    return (to_target @ B) / sigma


def _piece_projection(pair, options: dict) -> np.ndarray:
    """The projection of unit power of a channel's piece in a survey bin on the bin's parameters: the residual
    column of the bin's matrix, with the channel's template on the part of the channel inside the bin. A template
    with no power across that part has no shape there, and the refusal names the channel and the part."""
    channel, survey_bin = pair
    center = (channel.low_mhz + channel.high_mhz) / 2
    low, high = max(channel.low_mhz, survey_bin.low_mhz), min(channel.high_mhz, survey_bin.high_mhz)
    try:
        template = options["template"].piece(low - center, high - center)
        F, names, _ = forecast.channel_fisher(survey_bin, **dict(options, template=template))
    except ValueError as error:
        raise ValueError(
            f"channel {channel.channel}, its part from {low:g} to {high:g} MHz in a survey bin: {error} (a channel "
            "across a bin edge is split by bandwidth, and each part takes the template's shape over it)"
        ) from None
    return F[:, list(names).index(RESIDUAL)]


def overlap(band: Band, b: dict) -> float:
    """The fraction of bin b's band (low_mhz to high_mhz) that the band covers."""
    return max(0.0, min(band.high_mhz, b["high_mhz"]) - max(band.low_mhz, b["low_mhz"])) / (
        b["high_mhz"] - b["low_mhz"]
    )


def share(response, bin_power, counts, zeta: float = 1.0) -> dict:
    """The shared tolerance of one channel: min over its bins b of zeta / (M_b |R_cb|).

    response is R_c, the shift of each bin per unit power in the channel (in units of the bin's joint error),
    bin_power the power the channel puts in each bin (its bins are those it puts power in) and counts M_b.
    Returns the tolerance (mK^2), the bin that sets it and the value of each of its bins.
    """
    own = [b for b in range(len(bin_power)) if bin_power[b] > 0]
    values = [zeta / (counts[b] * abs(response[b])) for b in own]
    i = int(np.argmin(values))
    return {"tolerance_mK2": values[i], "bin": own[i], "per_bin_mK2": dict(zip(map(str, own), values, strict=True))}


def joint_shift(rows, powers, damping: str = "shared") -> dict:
    """The first-order shift of every survey bin with a residual in several channels at once.

    rows are the channels of shared_tolerances and powers maps a channel number to its residual power (mK^2); a
    channel left out has none. The sum runs over every channel, also over those that do not overlap a bin, which
    shift it through the shared damping. Returns, per bin and in units of its joint error:

        shift    sum over the channels c of R_cb a_c, every channel at its power
        worst    the largest magnitude over 0 <= a_c <= powers[c]: only the channels of one sign hold a residual

    A set of powers is within a criterion zeta when no |shift| exceeds it, and a set of limits holds whichever
    channels are kept when no worst value does.
    """
    if damping not in DAMPINGS:
        raise ValueError(f"unknown damping {damping!r}; choose one of {DAMPINGS}")
    by_channel = {r["channel"]: r for r in rows}
    if unknown := sorted(set(powers) - set(by_channel)):
        raise ValueError(f"no channels {unknown} among the rows")
    if any(not np.isfinite(a) or a < 0 for a in powers.values()):
        raise ValueError("a residual power is finite and not negative")
    bins = len(next(iter(by_channel.values()))["response_per_mK2"][damping])
    terms = np.zeros((len(powers), bins))
    for i, (c, a) in enumerate(powers.items()):
        terms[i] = np.asarray(by_channel[c]["response_per_mK2"][damping]) * a
    positive, negative = np.clip(terms, 0, None).sum(axis=0), np.clip(terms, None, 0).sum(axis=0)
    return {"shift": terms.sum(axis=0).tolist(), "worst": np.maximum(positive, -negative).tolist()}


def shared_tolerances(
    channels=None,
    *,
    zeta: float = 1.0,
    edges=None,
    workers: int | None = None,
    counted: str = COUNTED,
    telescope=None,
    cosmology=None,
    target=None,
    **options,
) -> dict:
    """The shared tolerance of every counted channel (by default the DTV channels 14 to 36, with the control 37).

    edges are the survey's redshift edges (default: the telescope's survey bins). counted is the role of the
    channels that share a bin's tolerance. telescope (a name, a telescope file or a telescopes.Telescope) and
    cosmology (a name, a cosmology file or a cosmologies.Cosmology) set the forecast's expt and cosmo, as
    forecast.prepare_named; ``options`` (cosmo, expt) go to forecast.prepare for the bins and the channels in
    their place. target (bin_target) replaces the distance of each bin. Returns

        zeta
        target    the target's weights, when one is given
        bins      per survey bin: z, mhz, the joint error sigma_joint, the counted channels that overlap it and
                  their number M_b
        channels  per channel: its bins, the power per unit power it puts in each survey bin, its response
                  per mK^2 in every bin under both dampings, and for a counted channel inside a bin the shared
                  tolerance under both dampings ("shared", "own": tolerance_mK2, bin, per_bin_mK2)
    """
    channels = _bands.channels() if channels is None else list(channels)
    weights = bin_target(target)
    if workers is not None and workers < 1:
        raise ValueError("workers must be positive")
    if not any(c.role == counted for c in channels):
        raise ValueError(f"no channel has the counted role {counted!r}; give counted= the role of the channels")
    options = forecast.chosen(dict(options, telescope=telescope, cosmology=cosmology))
    template = options.get("template", residual.unit_power)
    by_channel = hasattr(template, "bind")  # the template's shape in a bin depends on the channel
    if by_channel and not hasattr(template, "piece"):
        raise ValueError(
            "this template is bound to its channel (bind) and a survey bin is not a channel: give it "
            "piece(low, high), the template of the channel's part between two offsets [MHz] from its center "
            "(residual.CoherentSpectrum has one)"
        )
    if edges is None:
        edges = telescopes.survey_z_edges(telescopes.DEFAULT_TELESCOPE if telescope is None else telescope)
    survey = survey_bands(edges)
    # the bins of a template that depends on the channel are forecast flat here: only their clean block is used
    bins = _map(
        partial(bin_forecast, **(dict(options, template=residual.unit_power) if by_channel else options)),
        survey,
        workers,
    )
    sigma, shared_response, _ = joint_response(bins, shared=True, target=weights)
    responses = {"shared": shared_response, "own": joint_response(bins, shared=False, target=weights)[1]}
    volumes = _map(partial(mode_volume, **options), channels, workers)
    power = {
        c.channel: np.array([overlap(c, b) * m / b["mode_volume"] for b in bins])
        for c, m in zip(channels, volumes, strict=True)
    }
    holders = [[c.channel for c in channels if c.role == counted and overlap(c, b) > 0] for b in bins]
    counts = [len(h) for h in holders]
    projections = {}
    if by_channel:
        pairs = [(c, i) for c in channels for i in range(len(bins)) if power[c.channel][i] > 0]
        columns = _map(partial(_piece_projection, options=options), [(c, survey[i]) for c, i in pairs], workers)
        for (c, i), column in zip(pairs, columns, strict=True):
            projections.setdefault(c.channel, {})[i] = power[c.channel][i] * column
    rows = []
    for c in channels:
        if by_channel:
            placed = projections.get(c.channel, {})
            R = {k: placed_response(bins, placed, shared=k == "shared", target=weights) for k in DAMPINGS}
        else:
            R = {k: responses[k] @ power[c.channel] for k in DAMPINGS}
        row = {
            "channel": c.channel,
            "role": c.role,
            "bins": [b for b in range(len(bins)) if power[c.channel][b] > 0],
            "bin_power_per_unit_power": power[c.channel].tolist(),
            "response_per_mK2": {k: R[k].tolist() for k in DAMPINGS},
        }
        if c.role == counted and row["bins"]:
            row.update({k: share(R[k], power[c.channel], counts, zeta) for k in DAMPINGS})
        rows.append(row)
    return {
        "zeta": zeta,
        **({} if target is None else {"target": weights}),
        "bins": [
            {
                "bin": i,
                "z": list(z),
                "mhz": [b["low_mhz"], b["high_mhz"]],
                "sigma_joint": float(sigma[i]),
                "channels": holders[i],
                "M_b": counts[i],
            }
            for i, (z, b) in enumerate(zip(itertools.pairwise(edges), bins, strict=True))
        ],
        "channels": rows,
    }
