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
of bin b at most at its shared tolerance, the first-order shift of the bin is
at most zeta by the triangle inequality, whichever of its channels are kept.
The power limit of a channel is the smaller of its searched limit and a_share.

The joint forecast fits the survey bins together (by default CHIME's
Overview bins, telescopes.survey_z_edges), with A, b sigma_8, f sigma_8 and
the dilations per bin and one s_NL shared across them, as the published
forecast does. A channel's residual enters each bin it overlaps, weighted by
the fraction of the bin's band it covers and spread over the supported mode
volume of the bin (residual.normalization): unit power in channel c puts
overlap(c, b) M_c / M_b in bin b. With one s_NL per bin ("own" damping) the
joint fit falls apart into the bins alone; that response is recorded beside
the shared one as a check.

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


def joint_response(bins: list, shared: bool = True, target=None):
    """The joint fit of the bins (bin_forecast results).

    Returns sigma, the error of each bin's ln D_V; R, with R[j, i] the shift of bin j's distance, in units of
    sigma[j], per unit power in bin i; and the shift of s_NL (one row, or one per bin with shared=False) per
    unit power in bin i. With a target (bin_target), sigma and R are the target's in each bin.
    """
    weights = bin_target(target)
    n, per = len(bins), PER_BIN + (() if shared else ("s_NL",))
    size = n * len(per) + (1 if shared else 0)
    F = np.zeros((size, size))
    B = np.zeros((n, size))  # row i: the parameter projection of unit power in bin i
    for i, b in enumerate(bins):
        index = [b["names"].index(q) for q in per + (("s_NL",) if shared else ())]
        rows = list(range(i * len(per), (i + 1) * len(per))) + ([size - 1] if shared else [])
        F[np.ix_(rows, rows)] += b["F"][np.ix_(index, index)]
        B[i, rows] = b["F"][index, b["names"].index(RESIDUAL)]
    cov = np.linalg.inv(F)
    w = np.zeros((n, size))
    for i in range(n):
        for parameter, weight in weights.items():
            w[i, i * len(per) + per.index(parameter)] = weight
    sigma = np.sqrt(np.einsum("ij,jk,ik->i", w, cov, w))
    damping = [size - 1] if shared else [i * len(per) + per.index("s_NL") for i in range(n)]
    return sigma, (w @ cov @ B.T) / sigma[:, None], cov[damping] @ B.T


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
    if not any(c.role == counted for c in channels):
        raise ValueError(f"no channel has the counted role {counted!r}; give counted= the role of the channels")
    options = forecast.chosen(dict(options, telescope=telescope, cosmology=cosmology))
    if edges is None:
        edges = telescopes.survey_z_edges(telescopes.DEFAULT_TELESCOPE if telescope is None else telescope)
    survey = survey_bands(edges)
    bins = _map(partial(bin_forecast, **options), survey, workers)
    sigma, shared_response, _ = joint_response(bins, shared=True, target=weights)
    responses = {"shared": shared_response, "own": joint_response(bins, shared=False, target=weights)[1]}
    volumes = _map(partial(mode_volume, **options), channels, workers)
    power = {
        c.channel: np.array([overlap(c, b) * m / b["mode_volume"] for b in bins])
        for c, m in zip(channels, volumes, strict=True)
    }
    holders = [[c.channel for c in channels if c.role == counted and overlap(c, b) > 0] for b in bins]
    counts = [len(h) for h in holders]
    rows = []
    for c in channels:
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
