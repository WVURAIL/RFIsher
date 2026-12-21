"""The power limit of a channel from finite-amplitude fits: the searched limit.

The first-order tolerance a_tol (tolerance.py) holds only as far as the
linear response holds. The search here adds a finite residual of power a to
the covariance and fits it with the model that omits the residual
(nonlinear.FiniteBAOModel), with s_NL shared with the survey through the
channel's damping prior. The searched limit is the largest sampled power at
which the fit shifts the distance by less than zeta clean errors sigma_dv.
The search samples a grid and takes the first rejected fraction as the
boundary: it does not show that every smaller power is accepted, nor that a
fit is the global minimum of its objective.

The search steps through the fractions GRID of the reference tolerance
zeta a_tol at quadrature orders COARSE. Each power is fitted from three
starts (the fiducial, the first-order shift and the last accepted fit) and the
fit of lowest objective is kept. A power is rejected at the first of

    a parameter at a bound of the fit (nonlinear.FiniteBAOModel.domain)
    a distance shift of zeta errors or more (|Delta ln D_V| >= zeta sigma_dv)
    a Hessian that is not positive definite
    a fit not converged: the Newton step -H^-1 g at the kept fit moves ln D_V by STEP sigma_dv or more

(MINUIT's convergence test, by the estimated distance to the minimum). The
spread of the three starts on the distance is recorded
(start_spread_over_sigma) and does not reject.
The search stops at the first rejected fraction and bisects between it and
the last accepted one until the bracket spans at most BRACKET of the power or
the shifts at its two ends differ by at most END_SHIFTS sigma_dv (at most
MAX_BISECTIONS steps). The last accepted power, or zeta a_tol when no
fraction is rejected, is refit at orders (4, 8) and at doubled orders while
two refits differ by ORDER_CHANGE sigma_dv or more; after (16, 32) the radial
order is doubled and the angular order halved, to LAST_ORDERS, and the refits
end there whether or not they still change (orders_converged says which).
That last refit shows the net change of the two orders, not that of the
radial order alone. A power that a refit
rejects becomes the rejected end, and the last accepted power below it is
bisected and refit in the same way. A limit below the first fraction of the
grid is not searched for: the search ends with an error.

sigma_dv and a_tol are those of the channel's table row (table.row, the
quadrature orders of the table), and so is the damping prior. The fits use
their own coarser orders; the criterion is in the table's error.

The criterion is on the distance D_V by default. target= takes any target
of tolerance.target_tolerance (a name in tolerance.TARGETS, or a mapping of
fitted parameter to weight): the search then holds the shift of the
weighted sum of the fitted parameters to zeta of its clean error, with the
dilations as Delta ln alpha and the other parameters as their change, and
its reference tolerance and error are the target's (channel_limit takes
them from the table row's target, or forecasts them at the table's orders).
The target "dv" is D_V itself, its shift Delta ln D_V. Every result also
gives, per fitted parameter at the limit, its clean error and its
first-order and fitted shifts ("parameters").

fit_ladder fits one given power (such as a shared tolerance, shared.py) at
the coarse orders and refits it in the same way. The bias at a limit that the
dissertation takes (b_c) is the smallest magnitude over the refits at orders
(4, 8) and (8, 16): fit_ladder(..., through=(8, 16)).

The fits are slow: a channel's search takes ten to forty minutes on one CPU
where the refits end at orders (4, 8) or (8, 16), and hours where they reach
(16, 32) or (32, 16), which hold about 30 GB (power_limit.py).
"""

import math
import time

import numpy as np

from ... import residual
from ...bands import Band
from . import forecast
from . import radiofisher as rf
from .nonlinear import PARAMETERS, FiniteBAOModel, check_conventions
from .table import read_table, table_zeta
from .tolerance import DILATIONS, target_tolerance, target_weights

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
LAST_ORDERS = (32, 16)     # after (16, 32): radial doubled and angular halved, as (32, 64) does not fit in memory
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
                        (cs / rf.total_power(q, y, cs, cn, c, e))[keep],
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


_DILATIONS = [PARAMETERS.index(p) for p in DILATIONS]


def target_vector(target=None) -> np.ndarray | None:
    """The weights of a target over the fitted parameters (PARAMETERS), or None for the distance D_V (None or
    "dv")."""
    if target is None or (isinstance(target, str) and target == "dv"):
        return None
    weights = target_weights(target)
    if unknown := sorted(set(weights) - set(PARAMETERS)):
        raise ValueError(f"target parameters {unknown} are not fitted")
    vector = np.array([float(weights.get(p, 0.0)) for p in PARAMETERS])
    if not np.isfinite(vector).all() or not vector.any():
        raise ValueError("the target needs finite weights, at least one of them nonzero")
    return vector


def target_shift(theta, theta0, vector) -> float:
    """The shift of a target from theta0 to theta: sum_p w_p Delta_p, the dilations as Delta ln alpha and the other
    parameters as theta - theta0."""
    theta, theta0 = np.asarray(theta, float), np.asarray(theta0, float)
    delta = theta - theta0
    delta[_DILATIONS] = np.log(theta[_DILATIONS] / theta0[_DILATIONS])
    return float(vector @ delta)


def _target_step(theta, step, vector) -> float:
    """The move of a target along a parameter step at theta, to first order."""
    step = np.array(step, float)
    step[_DILATIONS] = step[_DILATIONS] / np.asarray(theta, float)[_DILATIONS]
    return float(vector @ step)


def _fit_shift(fit) -> float:
    """The criterion's shift of one fit: its target's, or Delta ln D_V."""
    return fit["target_shift"] if "target_shift" in fit else fit["log_dv_shift"]


def fit_power(
    model: FiniteBAOModel, fraction: float, reference: float, sigma: float, continuation=None, target=None
) -> dict:
    """Fit the power fraction * reference from the fiducial, first-order and continuation starts.

    Returns the record of the power: the fit of lowest objective ("selected"), every start ("starts"), the
    smallest eigenvalue of the Hessian in units of the clean errors, the first-order shift, and in
    "convergence" the Newton step of ln D_V over ``sigma`` (the table's sigma_dv), EDM = g^T H^-1 g / 2 and the
    spread of the starts. ``continuation`` defaults to the fiducial.

    With a target other than D_V (target_vector), ``sigma`` is the target's clean error: each fit also gives
    "target_shift", finite_bias_over_sigma and the spread are the target's, the record gives the first-order
    "linear_target_shift", and the convergence gives "newton_step_target_over_sigma" in place of the Newton step
    of ln D_V.
    """
    vector = target_vector(target)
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
        if vector is not None:
            fit["target_shift"] = target_shift(fit["theta"], model.theta0, vector)
        starts.append(fit)
    best = min(starts, key=lambda f: f["objective"])
    linear = -(2 * model.linear_shift[2] + model.linear_shift[3]) * power / 3
    record = {
        "fraction_of_reference_tolerance": fraction,
        "power_mK2": power,
        "linear_log_distance_shift": linear,
        "finite_bias_over_sigma": _fit_shift(best) / sigma,
        "minimum_scaled_curvature_eigenvalue": best["minimum_scaled_curvature_eigenvalue"],
        "selected": best,
        "starts": starts,
    }
    if vector is not None:
        record["linear_target_shift"] = float(vector @ model.linear_shift) * power
    shifts = [_fit_shift(f) for f in starts]
    convergence = {"start_spread_over_sigma": (max(shifts) - min(shifts)) / sigma}
    convergence["starts_agree"] = convergence["start_spread_over_sigma"] < SPREAD
    if best["newton_step"] is not None:
        theta, delta = np.array(best["theta"]), np.array(best["newton_step"])
        if vector is None:
            step = -(2 * delta[2] / theta[2] + delta[3] / theta[3]) / 3
            convergence.update(edm=best["edm"], newton_step_dv_over_sigma=float(abs(step) / sigma))
        else:
            step = _target_step(theta, delta, vector)
            convergence.update(edm=best["edm"], newton_step_target_over_sigma=float(abs(step) / sigma))
        convergence["max_newton_step_over_parameter_sigma"] = float(np.max(np.abs(delta) / model.scale))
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
    if abs(_fit_shift(fit) / sigma) >= zeta:
        return "finite_bias_crossing"
    if not _positive_definite(record):
        return "curvature_not_positive"
    convergence = record["convergence"]
    step = convergence.get("newton_step_target_over_sigma")
    if (convergence["newton_step_dv_over_sigma"] if step is None else step) >= STEP:
        return "not_converged"
    return None


def accepted(record: dict, sigma: float, zeta: float = 1.0) -> bool:
    """Whether the search accepts the power of a fit_power record."""
    return stop_reason(record, sigma, zeta) is None


def _shift(record):
    return _fit_shift(record["selected"])


def _refits(band, fraction, reference, sigma, seed, below, zeta, damping_information, through, options, target=None):
    """Refits at orders (4, 8) and up, each seeded from the one below, while they change by ORDER_CHANGE sigma or
    more (and at least through ``through``). Returns the refits, the change between the last two in sigma and the
    model of the last."""
    refits, orders = [], REFINED
    while True:
        model = finite_model(band, orders, damping_information=damping_information, **options)
        record = dict(fit_power(model, fraction, reference, sigma, seed, target), orders=list(orders))
        refits.append(record)
        change = abs(_shift(record) - below) / sigma
        reached = through is None or orders[0] >= through[0]
        if not accepted(record, sigma, zeta) or (change < ORDER_CHANGE and reached) or orders == LAST_ORDERS:
            return refits, change, model
        below, seed = _shift(record), np.array(record["selected"]["theta"])
        orders = tuple(2 * o for o in orders) if orders[1] < MAX_ORDER else LAST_ORDERS


def parameter_shifts(model: FiniteBAOModel, record: dict) -> dict:
    """Per fitted parameter, at the power of a fit_power record on ``model``: its clean error ("sigma"), its
    first-order shift per unit power ("shift_per_mK2"), and its first-order and fitted shifts at that power in its
    clean errors ("first_order_over_sigma", "finite_over_sigma")."""
    power = record["power_mK2"]
    shift = np.asarray(record["selected"]["theta"], float) - model.theta0
    return {
        p: {
            "sigma": float(model.scale[i]),
            "shift_per_mK2": float(model.linear_shift[i]),
            "first_order_over_sigma": float(power * model.linear_shift[i] / model.scale[i]),
            "finite_over_sigma": float(shift[i] / model.scale[i]),
        }
        for i, p in enumerate(PARAMETERS)
    }


def _limit_summary(refits, sigma, model):
    final = refits[-1]
    return {
        "bias_over_sigma": _shift(final) / sigma,
        "orders": final["orders"],
        "bias_at_limit_over_sigma": min(abs(_shift(r) / sigma) for r in refits),
        "start_spread_over_sigma": final["convergence"]["start_spread_over_sigma"],
        "parameters": parameter_shifts(model, final),
    }


def search_limit(
    band: Band,
    a_tol: float,
    sigma_dv: float,
    *,
    damping_information: float = 0.0,
    zeta: float = 1.0,
    target=None,
    **options,
) -> dict:
    """The searched power limit of one band (the module text gives the search).

    a_tol, sigma_dv and damping_information are those of the band's table row; ``options`` (cosmo, expt,
    template) go to forecast.prepare. telescope and cosmology (a name, a file or an object, as
    forecast.prepare_named takes them) set expt and cosmo: give the table's own. With a target other than D_V
    (target_vector), a_tol and sigma_dv are the target's one-error tolerance and clean error, and the shifts are
    the target's. Returns:

        power_limit_mK2        the searched limit: fraction * reference_tolerance
        fraction               its fraction of the reference tolerance zeta a_tol (1 when the search reaches it)
        boundary_reason        "reaches_a_tol", or why the first power above the limit is rejected
                               ("finite_bias_crossing", "parameter_boundary", "curvature_not_positive",
                               "not_converged")
        bias_over_sigma        the finite shift Delta ln D_V / sigma_dv at the limit, at the last refit orders
        orders                 those orders
        order_change_over_sigma  the change of that shift from the refit below, in sigma_dv
        orders_converged       whether that change is below ORDER_CHANGE (false only where the refits end at
                               LAST_ORDERS still changing: the limit then needs a decision of its own)
        bias_at_limit_over_sigma the smallest magnitude of the shift over the refits made
        start_spread_over_sigma  the spread of the shift over the three starts of the last refit, in sigma_dv:
                               where it is large the starts end in different minima, and the fit kept is the one
                               of lowest objective among the three, not a global minimum
        parameters             per fitted parameter at the limit, at the last refit orders (parameter_shifts)
        target                 the target's weights, when it is not D_V
        bracket, bisections, bracket_width_over_power, bracket_end_shift_difference_over_sigma
        refused_by_refits      the powers a refit rejected (fraction, orders, shift over sigma)
        scan                   every fit_power record of the search at COARSE, in order
        refits                 the refits at the limit (fit_power records with their orders)
        seconds
    """
    start = time.monotonic()
    vector = target_vector(target)
    options = forecast.chosen(options)
    reference = zeta * a_tol
    model = finite_model(band, COARSE, damping_information=damping_information, **options)
    scan = []
    previous, lo, hi, stop = model.theta0, 0.0, None, None
    for fraction in GRID:
        record = fit_power(model, fraction, reference, sigma_dv, previous, target)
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
            record = fit_power(model, mid, reference, sigma_dv, previous, target)
            scan.append(record)
            bisections += 1
            if accepted(record, sigma_dv, zeta):
                lo, previous, lo_record = mid, np.array(record["selected"]["theta"]), record
            else:
                hi, stop = mid, record

    bisect()
    refused = []
    while True:
        refits, change, refit_model = _refits(
            band, lo, reference, sigma_dv, previous, _shift(lo_record), zeta, damping_information, None, options, target
        )
        final = refits[-1]
        if accepted(final, sigma_dv, zeta):
            break
        refused.append(
            {"fraction": lo, "orders": final["orders"], "finite_bias_over_sigma": final["finite_bias_over_sigma"]}
        )
        hi, stop = lo, final
        below = [r for r in scan if r["fraction_of_reference_tolerance"] < hi and accepted(r, sigma_dv, zeta)]
        if not below:
            raise ValueError(
                f"{band.label}: the refit at orders {tuple(final['orders'])} rejects {hi} of zeta a_tol and no "
                f"sampled fraction below it is accepted: the limit lies below the grid, which starts at {GRID[0]}"
            )
        lo_record = max(below, key=lambda r: r["fraction_of_reference_tolerance"])
        lo, previous = lo_record["fraction_of_reference_tolerance"], np.array(lo_record["selected"]["theta"])
        bisect()
    return {
        "channel": band.channel,
        **({} if vector is None else {"target": dict(zip(PARAMETERS, vector.tolist(), strict=True))}),
        "zeta": zeta,
        "a_tol": a_tol,
        "reference_tolerance": reference,
        "sigma_dv": sigma_dv,
        "damping_information": damping_information,
        "power_limit_mK2": lo * reference,
        "fraction": lo,
        "boundary_reason": "reaches_a_tol" if stop is None else stop_reason(stop, sigma_dv, zeta),
        **_limit_summary(refits, sigma_dv, refit_model),
        "order_change_over_sigma": change,
        "orders_converged": bool(change < ORDER_CHANGE),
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


def reference_tolerance(row: dict, target=None, **options) -> tuple[float, float]:
    """The one-error tolerance and the clean error of a target on a table row: D_V's (1/|response_dv|, sigma_dv)
    by default, the row's target where it is that target, and otherwise the target of the channel's forecast at
    the table's orders with the row's damping prior (``options``: telescope, cosmology, template, cosmo, expt)."""
    if target_vector(target) is None:
        response, sigma = row["response_dv"], row["sigma_dv"]
    elif "target" in row and row["target"]["weights"] == target_weights(target):
        response, sigma = row["target"]["response"], row["target"]["sigma"]
    else:
        p = forecast.prepare(_band(row), **forecast.chosen(options))
        F, names = forecast.integrate(p)
        t = target_tolerance(F, names, target, damping_information=row["damping_prior_information"])
        response, sigma = t["response"], t["sigma"]
    if not response:
        raise ValueError(f"channel {row['channel']}: a zero response has no first-order tolerance to search from")
    return 1 / abs(response), sigma


def channel_limit(channel: int, table=None, *, zeta: float | None = None, target=None, **options) -> dict:
    """search_limit for a channel of a table (by default the shipped table), with the row's tolerance, error and
    damping prior (reference_tolerance gives them for a target). zeta defaults to the table's (1 unless the table
    was made with another). ``options`` are search_limit's: a table of another telescope or cosmology takes them
    again as telescope= and cosmology=. The table and the options are taken on trust: nothing here checks that
    these inputs give the row. power_limit.power_limits checks both first (check_table, check_row)."""
    table = read_table() if table is None else table
    row = _row(channel, table)
    a_tol, sigma = reference_tolerance(row, target, **options)
    return search_limit(
        _band(row),
        a_tol,
        sigma,
        damping_information=row["damping_prior_information"],
        zeta=table_zeta(table) if zeta is None else zeta,
        target=target,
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
    target=None,
    **options,
) -> dict:
    """The finite fit of one given power, as the search fits its limit: at the coarse orders from the fiducial,
    first-order and ``seed`` starts (None: the fiducial), then refit at orders (4, 8) and doubled orders while two
    refits differ by ORDER_CHANGE sigma_dv or more, and at least through the orders ``through`` (such as (8, 16)).

    The power is taken as a fraction of the reference tolerance zeta a_tol, as in the search. Returns the
    coarse record, the refits, "accepted" (every fit accepted), the shift at the last orders and the smallest
    magnitude of the shift over the refits, "bias_at_limit_over_sigma", the change between the last two
    fits, "order_change_over_sigma", whether it is below ORDER_CHANGE, "orders_converged", and the fitted
    parameters at the power ("parameters", parameter_shifts). target is search_limit's.
    """
    options = forecast.chosen(options)
    reference = zeta * a_tol
    fraction = power / reference
    model = finite_model(band, COARSE, damping_information=damping_information, **options)
    coarse = fit_power(model, fraction, reference, sigma_dv, None if seed is None else np.asarray(seed), target)
    if not accepted(coarse, sigma_dv, zeta):
        return {"power_mK2": power, "coarse": coarse, "refits": [], "accepted": False}
    refits, change, refit_model = _refits(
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
        target,
    )
    return {
        "power_mK2": power,
        "coarse": coarse,
        "refits": refits,
        "accepted": all(accepted(r, sigma_dv, zeta) for r in refits),
        **_limit_summary(refits, sigma_dv, refit_model),
        "order_change_over_sigma": change,
        "orders_converged": bool(change < ORDER_CHANGE),
    }
