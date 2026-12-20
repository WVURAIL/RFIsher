"""The power limit of a channel from finite-amplitude fits: the searched limit.

The first-order tolerance a_tol (tolerance.py) holds only as far as the
linear response holds. The search here adds a finite residual of power a to
the covariance and fits it with the model that omits the residual
(nonlinear.FiniteBAOModel), with s_NL shared with the survey through the
channel's damping prior. The searched limit is the largest sampled power at
which the fit shifts the distance by less than zeta clean errors sigma_dv.

The search steps through the fractions GRID of the reference tolerance
zeta a_tol at quadrature orders COARSE. Each power is fitted from three
starts (the fiducial, the first-order shift and the last accepted fit) and the
fit of lowest objective is kept. A power is rejected at the first of

    a distance shift of zeta errors or more (|Delta ln D_V| >= zeta sigma_dv)
    a parameter at a bound of the fit (nonlinear.FiniteBAOModel.domain)
    a Hessian that is not positive definite
    a fit not converged: the Newton step -H^-1 g at the kept fit moves ln D_V by STEP sigma_dv or more

(MINUIT's convergence test, by the estimated distance to the minimum). The
spread of the three starts on the distance is recorded and does not reject.
The search stops at the first rejected fraction and bisects between it and
the last accepted one until the bracket spans at most BRACKET of the power or
the shifts at its two ends differ by at most END_SHIFTS sigma_dv (at most
MAX_BISECTIONS steps). The last accepted power, or zeta a_tol when no
fraction is rejected, is refit at orders (4, 8) and at doubled orders while
two refits differ by ORDER_CHANGE sigma_dv or more; after (16, 32) the radial
order alone is doubled, to LAST_ORDERS. A power that a refit rejects becomes
the rejected end, and the last accepted power below it is bisected and refit
in the same way.

sigma_dv and a_tol are those of the channel's table row (table.row, the
quadrature orders of the table), and so is the damping prior. The fits use
their own coarser orders; the criterion is in the table's error.

fit_ladder fits one given power (such as a shared tolerance, shared.py) at
the coarse orders and refits it in the same way. The bias at a limit that the
dissertation takes (b_c) is the smallest magnitude over the refits at orders
(4, 8) and (8, 16): fit_ladder(..., through=(8, 16)).

The fits are slow: a channel's search takes ten to forty minutes on one CPU,
most of it in the refits at orders (8, 16) and above.
"""

import math
import time

import numpy as np

from ... import residual
from ...bands import Band
from . import forecast
from . import radiofisher as rf
from .nonlinear import PARAMETERS, FiniteBAOModel, check_conventions
from .table import read_table

# fmt: off
GRID = (0.01, 0.025, 0.05, 0.1, 0.25, 0.5, 1.0)  # fractions of the reference tolerance zeta a_tol
COARSE = (2, 4)            # quadrature orders (radial, angular) of the search
BRACKET = 0.01             # bisect until the bracket is within 1% in power ...
END_SHIFTS = 0.01          # ... or the shifts at its two ends differ by at most 0.01 sigma_dv
MAX_BISECTIONS = 12
STEP = 0.01                # converged: the Newton step moves ln D_V by less than 0.01 sigma_dv
SPREAD = 0.01              # the starts should agree on the distance to 0.01 sigma_dv (recorded, not a stop)
ORDER_CHANGE = 0.005       # refit at doubled orders while two refits differ by this many sigma_dv
REFINED = (4, 8)           # the first refit
MAX_ORDER = 32
LAST_ORDERS = (32, 16)     # after (16, 32): the radial order doubled alone, as (32, 64) does not fit in memory
# fmt: on


def finite_model(
    band: Band, orders=COARSE, *, damping_information: float = 0.0, template=residual.unit_power, **options
) -> FiniteBAOModel:
    """The finite model of one band on the segmented quadrature at ``orders`` (radial, angular).

    The modes are those of the forecast (forecast.quadrature_segments) where the noise is finite. ``options``
    (cosmo, expt) go to forecast.prepare, or telescope and cosmology (forecast.chosen) set them. damping_information
    is the Gaussian prior on s_NL (Mpc^-4), the damping_prior_information of the band's table row.
    """
    p = forecast.prepare(band, template=template, **forecast.chosen(options))
    c, e = p["cosmo"], p["expt"]
    blocks = []
    for k, mu, w in forecast.quadrature_segments(p, *orders):
        ds, names = rf.fisher_integrands(k, mu, c, e, paired=True)
        q, y = c["r"] * k * np.sqrt(1 - mu**2), c["rnu"] * k * mu
        cs, cn = rf.signal_power(q, y, c, e), rf.noise_power(q, y, c, e)
        keep = cn < rf.INF_NOISE
        if keep.any():
            blocks.append(
                np.column_stack(
                    (
                        k[keep],
                        mu[keep],
                        w[keep] * p["Vfac"],
                        (cs / (cs + cn))[keep],
                        np.asarray(ds[names.index("_Pres")])[keep],
                        np.stack([ds[names.index(n)][keep] for n in PARAMETERS], axis=1),
                    )
                )
            )
    a = np.concatenate(blocks)
    return FiniteBAOModel(
        a[:, 0],
        a[:, 1],
        a[:, 2],
        a[:, 3],
        a[:, 4],
        a[:, 5:],
        check_conventions(p),
        c["fbao"].x,
        c["fbao"].y,
        damping_information=damping_information,
        orders=orders,
    )


def fit_power(model: FiniteBAOModel, fraction: float, reference: float, sigma: float, continuation=None) -> dict:
    """Fit the power fraction * reference from the fiducial, first-order and continuation starts.

    Returns the record of the power: the fit of lowest objective ("selected"), every start ("starts"), the
    smallest eigenvalue of the Hessian in units of the clean errors, the first-order shift, and in
    "convergence" the Newton step of ln D_V over ``sigma`` (the table's sigma_dv), EDM = g^T H^-1 g / 2 and the
    spread of the starts. ``continuation`` defaults to the fiducial.
    """
    power = fraction * reference
    continuation = model.theta0 if continuation is None else continuation
    starts = []
    for label, seed in (
        ("fiducial", model.theta0),
        ("linear", model.theta0 + power * model.linear_shift),
        ("continuation", continuation),
    ):
        fit = model.fit(power, start=np.asarray(seed))
        fit["start"] = label
        starts.append(fit)
    best = min(starts, key=lambda f: f["objective"])
    linear = -(2 * model.linear_shift[2] + model.linear_shift[3]) * power / 3
    record = {
        "fraction_of_reference_tolerance": fraction,
        "power_mK2": power,
        "linear_log_distance_shift": linear,
        "finite_bias_over_sigma": best["log_dv_shift"] / sigma,
        "minimum_scaled_curvature_eigenvalue": best["minimum_scaled_curvature_eigenvalue"],
        "selected": best,
        "starts": starts,
    }
    shifts = [f["log_dv_shift"] for f in starts]
    convergence = {"start_spread_over_sigma": (max(shifts) - min(shifts)) / sigma}
    convergence["starts_agree"] = convergence["start_spread_over_sigma"] < SPREAD
    if best["newton_step"] is not None:
        theta, delta = np.array(best["theta"]), np.array(best["newton_step"])
        step = -(2 * delta[2] / theta[2] + delta[3] / theta[3]) / 3
        convergence.update(
            edm=best["edm"],
            newton_step_dv_over_sigma=float(abs(step) / sigma),
            max_newton_step_over_parameter_sigma=float(np.max(np.abs(delta) / model.scale)),
        )
    record["convergence"] = convergence
    return record


def _positive_definite(record: dict) -> bool:
    eigenvalue = record["minimum_scaled_curvature_eigenvalue"]
    return eigenvalue is not None and eigenvalue > 0


def stop_reason(record: dict, sigma: float, zeta: float = 1.0) -> str | None:
    """Why the power of a fit_power record is rejected, or None when it is accepted (see the module text)."""
    fit = record["selected"]
    if fit["active_bounds"]:
        return "parameter_boundary"
    if abs(fit["log_dv_shift"] / sigma) >= zeta:
        return "finite_bias_crossing"
    if not _positive_definite(record):
        return "curvature_not_positive"
    if record["convergence"]["newton_step_dv_over_sigma"] >= STEP:
        return "not_converged"
    return None


def accepted(record: dict, sigma: float, zeta: float = 1.0) -> bool:
    """Whether the search accepts the power of a fit_power record."""
    return stop_reason(record, sigma, zeta) is None


def _shift(record):
    return record["selected"]["log_dv_shift"]


def _refits(band, fraction, reference, sigma, seed, below, zeta, damping_information, through, options):
    """Refits at orders (4, 8) and up, each seeded from the one below, while they change by ORDER_CHANGE sigma or
    more (and at least through ``through``). Returns the refits and the change between the last two in sigma."""
    refits, orders = [], REFINED
    while True:
        model = finite_model(band, orders, damping_information=damping_information, **options)
        record = dict(fit_power(model, fraction, reference, sigma, seed), orders=list(orders))
        refits.append(record)
        change = abs(_shift(record) - below) / sigma
        reached = through is None or orders[0] >= through[0]
        if not accepted(record, sigma, zeta) or (change < ORDER_CHANGE and reached) or orders == LAST_ORDERS:
            return refits, change
        below, seed = _shift(record), np.array(record["selected"]["theta"])
        orders = tuple(2 * o for o in orders) if orders[1] < MAX_ORDER else LAST_ORDERS


def _limit_summary(refits, sigma):
    final = refits[-1]
    return {
        "bias_over_sigma": _shift(final) / sigma,
        "orders": final["orders"],
        "bias_at_limit_over_sigma": min(abs(_shift(r) / sigma) for r in refits),
    }


def search_limit(
    band: Band,
    a_tol: float,
    sigma_dv: float,
    *,
    damping_information: float = 0.0,
    zeta: float = 1.0,
    **options,
) -> dict:
    """The searched power limit of one band (the module text gives the search).

    a_tol, sigma_dv and damping_information are those of the band's table row; ``options`` (cosmo, expt,
    template) go to forecast.prepare. telescope and cosmology (a name, a file or an object, as
    forecast.prepare_named takes them) set expt and cosmo: give the table's own. Returns:

        power_limit_mK2        the searched limit: fraction * reference_tolerance
        fraction               its fraction of the reference tolerance zeta a_tol (1 when the search reaches it)
        boundary_reason        "reaches_a_tol", or why the first power above the limit is rejected
                               ("finite_bias_crossing", "parameter_boundary", "curvature_not_positive",
                               "not_converged")
        bias_over_sigma        the finite shift Delta ln D_V / sigma_dv at the limit, at the last refit orders
        orders                 those orders
        order_change_over_sigma  the change of that shift from the refit below, in sigma_dv
        bias_at_limit_over_sigma the smallest magnitude of the shift over the refits made
        bracket, bisections, bracket_width_over_power, bracket_end_shift_difference_over_sigma
        refused_by_refits      the powers a refit rejected (fraction, orders, shift over sigma)
        scan                   every fit_power record of the search at COARSE, in order
        refits                 the refits at the limit (fit_power records with their orders)
        seconds
    """
    start = time.monotonic()
    options = forecast.chosen(options)
    reference = zeta * a_tol
    model = finite_model(band, COARSE, damping_information=damping_information, **options)
    scan = []
    previous, lo, hi, stop = model.theta0, 0.0, None, None
    for fraction in GRID:
        record = fit_power(model, fraction, reference, sigma_dv, previous)
        scan.append(record)
        if not accepted(record, sigma_dv, zeta):
            hi, stop = fraction, record
            break
        lo, previous = fraction, np.array(record["selected"]["theta"])
    if lo == 0:
        raise ValueError(f"{band.label}: the first fraction of the grid, {GRID[0]} of zeta a_tol, is rejected")
    lo_record = next(r for r in scan if math.isclose(r["fraction_of_reference_tolerance"], lo))
    bisections = 0

    def ends_differ():
        return abs(_shift(stop) - _shift(lo_record)) / sigma_dv

    def bisect():
        nonlocal lo, hi, lo_record, stop, previous, bisections
        while (
            hi is not None and (hi - lo) / lo > BRACKET and ends_differ() > END_SHIFTS and bisections < MAX_BISECTIONS
        ):
            mid = 0.5 * (lo + hi)
            record = fit_power(model, mid, reference, sigma_dv, previous)
            scan.append(record)
            bisections += 1
            if accepted(record, sigma_dv, zeta):
                lo, previous, lo_record = mid, np.array(record["selected"]["theta"]), record
            else:
                hi, stop = mid, record

    bisect()
    refused = []
    while True:
        refits, change = _refits(
            band, lo, reference, sigma_dv, previous, _shift(lo_record), zeta, damping_information, None, options
        )
        final = refits[-1]
        if accepted(final, sigma_dv, zeta):
            break
        refused.append(
            {"fraction": lo, "orders": final["orders"], "finite_bias_over_sigma": final["finite_bias_over_sigma"]}
        )
        hi, stop = lo, final
        lo_record = max(
            (r for r in scan if r["fraction_of_reference_tolerance"] < hi and accepted(r, sigma_dv, zeta)),
            key=lambda r: r["fraction_of_reference_tolerance"],
        )
        lo, previous = lo_record["fraction_of_reference_tolerance"], np.array(lo_record["selected"]["theta"])
        bisect()
    return {
        "channel": band.channel,
        "zeta": zeta,
        "a_tol": a_tol,
        "reference_tolerance": reference,
        "sigma_dv": sigma_dv,
        "damping_information": damping_information,
        "power_limit_mK2": lo * reference,
        "fraction": lo,
        "boundary_reason": "reaches_a_tol" if stop is None else stop_reason(stop, sigma_dv, zeta),
        **_limit_summary(refits, sigma_dv),
        "order_change_over_sigma": change,
        "bracket": [lo, hi],
        "bisections": bisections,
        "bracket_width_over_power": None if hi is None else (hi - lo) / lo,
        "bracket_end_shift_difference_over_sigma": None if hi is None else ends_differ(),
        "refused_by_refits": refused,
        "scan": scan,
        "refits": refits,
        "seconds": time.monotonic() - start,
    }


def _row(channel: int, table=None) -> dict:
    """The row of a channel in a table (table.read_table), by default the shipped table."""
    table = read_table() if table is None else table
    for row in table["channels"]:
        if row["channel"] == channel:
            return row
    raise KeyError(f"no channel {channel} in the table")


def _band(row: dict) -> Band:
    """The band of a table row."""
    return Band(row["channel"], row["low_mhz"], row["high_mhz"], row.get("role", "dtv"))


def channel_limit(channel: int, table=None, *, zeta: float = 1.0, **options) -> dict:
    """search_limit for a channel of a table (by default the shipped table), with the row's a_tol, sigma_dv and
    damping prior. ``options`` are search_limit's: a table of another telescope or cosmology takes them again as
    telescope= and cosmology=."""
    row = _row(channel, table)
    return search_limit(
        _band(row),
        row["a_tol"],
        row["sigma_dv"],
        damping_information=row["damping_prior_information"],
        zeta=zeta,
        **options,
    )


def fit_ladder(
    band: Band,
    power: float,
    a_tol: float,
    sigma_dv: float,
    seed,
    *,
    damping_information: float = 0.0,
    zeta: float = 1.0,
    through=None,
    **options,
) -> dict:
    """The finite fit of one given power, as the search fits its limit: at the coarse orders from the fiducial,
    first-order and ``seed`` starts, then refit at orders (4, 8) and doubled orders while two refits differ by
    ORDER_CHANGE sigma_dv or more, and at least through the orders ``through`` (such as (8, 16)).

    The power is taken as a fraction of the reference tolerance zeta a_tol, as in the search. Returns the
    coarse record, the refits, "accepted" (every fit accepted), the shift at the last orders and the smallest
    magnitude of the shift over the refits, "bias_at_limit_over_sigma", and the change between the last two
    fits, "order_change_over_sigma".
    """
    options = forecast.chosen(options)
    reference = zeta * a_tol
    fraction = power / reference
    model = finite_model(band, COARSE, damping_information=damping_information, **options)
    coarse = fit_power(model, fraction, reference, sigma_dv, np.asarray(seed))
    if not accepted(coarse, sigma_dv, zeta):
        return {"power_mK2": power, "coarse": coarse, "refits": [], "accepted": False}
    refits, change = _refits(
        band,
        fraction,
        reference,
        sigma_dv,
        np.array(coarse["selected"]["theta"]),
        _shift(coarse),
        zeta,
        damping_information,
        through,
        options,
    )
    return {
        "power_mK2": power,
        "coarse": coarse,
        "refits": refits,
        "accepted": all(accepted(r, sigma_dv, zeta) for r in refits),
        **_limit_summary(refits, sigma_dv),
        "order_change_over_sigma": change,
    }
