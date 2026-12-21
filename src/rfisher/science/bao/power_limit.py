"""The power limit of each channel and its shelf limit: the headline numbers of the method.

The power limit of a channel is the smaller of its searched limit (limits.py)
and its shared tolerance (shared.py), where the telescope has survey bins or
the survey's redshift edges are given:

    a_lim,c = min(a_search,c, a_share,c)

A channel outside every bin count (the control, channel 37) keeps its
searched limit, and so does every channel when there are no survey bins.

The search ends with a fit at the searched limit. Where the shared tolerance
is the smaller, the power limit is a power the search did not fit, so the
channel is fitted there as well (limits.fit_ladder, started from the search's
fit at the nearest power below): "at_limit" gives the finite shift at the
power limit of every channel and which fit it is from.

A power limit is a limit on one channel. The shared tolerance splits a bin's
criterion among the channels that overlap it, and through the shared damping
a channel also shifts the bins it does not overlap (shared.py), so the limits
of many channels need not hold together. The result gives the first-order
shift of every survey bin with the counted channels of the run at their
limits ("joint"), and shared.joint_shift gives it for any set of powers.
The shelf limit is the interferer's level, as a fraction x of the system
temperature, at which its power reaches the power limit at full coupling,
and x_tol the level at a coupling f_c (residual.shelf_level):

    x_lim,c = sqrt(a_lim,c / beta_c),   beta_c = T_sys^2 / M_c,   x_tol,c = x_lim,c / sqrt(f_c)

beta_c is the power_scale of the row's normalization (residual.normalization),
M_c the mode volume of the channel. A level in dB is 10 log10 x.

The searches read their tolerance, error and damping prior from the table
(limits.channel_limit) and run one channel per worker process; a search takes
ten to forty minutes on one CPU, and hours on the channels that refit up to
orders (16, 32) or (32, 16) (CHIME's channels 16 to 18), which hold about 30 GB
each at those orders: give as many workers as memory allows. Searches and
fits already made are reused (searched=, on_search=, fitted=, on_fit=;
rfisher limits --resume). The shared tolerance forecasts every band of the
table, since every counted channel of a bin shares its tolerance, whichever
channels are searched.
"""

import csv
import json
import os
import pickle
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import partial
from pathlib import Path

from ... import cosmologies, residual, telescopes
from . import forecast, limits, shared
from .table import provenance, read_table, table_zeta
from .tolerance import tolerance


class TableMismatch(ValueError):
    """The telescope, cosmology, retained time or template given is not the table's."""


SCHEMA = "rfisher-power-limits-v1"
SAME_FORECAST = 1e-4  # a row forecast again with the table's inputs returns its error and response to this
LIMITS = "power_limits.json"
SEARCHES = "searches"  # the folder of the searches in full, one file per channel
FITS = "fits_at_limit"  # the folder of the fits at a power limit set by the shared tolerance, one file per channel
CSV_COLUMNS = [
    "channel",
    "role",
    "low_mhz",
    "high_mhz",
    "searched_limit_mK2",
    "shared_tolerance_mK2",
    "power_limit_mK2",
    "set_by",
    "shift_at_limit_over_sigma",
    "power_scale",
    "x_lim",
    "x_lim_db",
    "x_tol",
    "x_tol_db",
]
SUMMARY = (  # the keys of a search kept in power_limits.json; the searches folder keeps each in full
    "fraction",
    "boundary_reason",
    "bias_over_sigma",
    "bias_at_limit_over_sigma",
    "orders",
    "order_change_over_sigma",
    "orders_converged",
    "start_spread_over_sigma",
    "bracket",
    "bisections",
    "refused_by_refits",
    "parameters",
    "seconds",
)


def counted_role(rows) -> str:
    """The role of the channels that share a bin's tolerance: "dtv" where the table has it, else the one role
    other than "control"."""
    roles = {r.get("role", shared.COUNTED) for r in rows}
    if shared.COUNTED in roles:
        return shared.COUNTED
    others = roles - {"control"}
    if len(others) != 1:
        raise ValueError(f"the table's roles {sorted(roles)} do not name the counted channels; give counted=")
    return others.pop()


def _search(channel, table, zeta, target, options):
    return limits.channel_limit(channel, table, zeta=zeta, target=target, **options)


def _seed(search: dict, power: float):
    """Where the fit at a power below a searched limit starts: the fitted parameters of the search's coarse fit
    at the largest sampled power not above it (None, the fiducial, where the search has none)."""
    below = [r for r in search.get("scan", ()) if r["power_mK2"] <= power]
    return max(below, key=lambda r: r["power_mK2"])["selected"]["theta"] if below else None


def _fit(job, zeta, target, options):
    """limits.fit_ladder at the power limit of a table row, with what identifies it for reuse (reusable)."""
    row, power, seed = job
    start = time.monotonic()
    a_tol, sigma = limits.reference_tolerance(row, target, **options)
    vector = limits.target_vector(target)
    fit = limits.fit_ladder(
        limits._band(row),
        power,
        a_tol,
        sigma,
        seed,
        damping_information=row["damping_prior_information"],
        zeta=zeta,
        target=target,
        **options,
    )
    return {
        "channel": row["channel"],
        **({} if vector is None else {"target": dict(zip(limits.PARAMETERS, vector.tolist(), strict=True))}),
        "zeta": zeta,
        "a_tol": a_tol,
        "sigma_dv": sigma,
        "damping_information": row["damping_prior_information"],
        **fit,
        "seconds": time.monotonic() - start,
    }


def _at_limit(power: float, fit: dict | None, source: str | None) -> dict:
    """What "at_limit" keeps of the fit at a power limit: the search's fit at its limit ("search"), a fit made
    at the shared tolerance ("fit"), or no fit at that power (None)."""
    kept = ("accepted", "bias_over_sigma", "orders", "order_change_over_sigma", "orders_converged")
    kept += ("start_spread_over_sigma",)
    return {"power_mK2": power, "fit": source, **({} if fit is None else {k: fit[k] for k in kept if k in fit})}


def _check_workers(options) -> None:
    try:
        pickle.dumps(options)
    except (pickle.PicklingError, AttributeError, TypeError) as error:
        raise ValueError(
            "with more than one worker the telescope, cosmology and template must be plain data or module-level "
            f"functions that worker processes can receive ({error}); or give workers=1"
        ) from None


def reusable(search: dict, row: dict, zeta: float, target=None, **options) -> bool:
    """Whether a search already made is the one this run would make of a table row: the same channel, reference
    tolerance, error, damping prior, zeta and target."""
    a_tol, sigma = limits.reference_tolerance(row, target, **options)
    vector = limits.target_vector(target)
    weights = None if vector is None else dict(zip(limits.PARAMETERS, vector.tolist(), strict=True))
    return (
        search.get("channel") == row["channel"]
        and search.get("a_tol") == a_tol
        and search.get("sigma_dv") == sigma
        and search.get("damping_information") == row["damping_prior_information"]
        and search.get("zeta") == zeta
        and search.get("target") == weights
    )


def check_table(table: dict, telescope=None, cosmology=None, template=None) -> None:
    """Refuse (TableMismatch) a telescope, cosmology, retained time or template other than the table's, which the
    searches would mix with the table's tolerances. A table records a telescope by its label, a cosmology by its
    name and the residual by its model; a table of another backend records no telescope or cosmology and is
    refused."""
    given = table.get("inputs", {})
    if "experiment" not in given:
        raise ValueError("the power limit takes a table of the RadioFisher backend")
    telescope = telescopes.DEFAULT_TELESCOPE if telescope is None else telescope
    cosmology = cosmologies.DEFAULT_COSMOLOGY if cosmology is None else cosmology
    for what, chosen, recorded in (
        ("retained hours", telescopes.retained_hours(telescope), given.get("retained_hours")),
        ("telescope", telescopes.label(telescope), given.get("telescope", telescopes.DEFAULT_TELESCOPE)),
        ("cosmology", cosmologies.label(cosmology), given.get("cosmology")),
    ):
        if chosen != recorded:
            raise TableMismatch(f"the table's {what} is {recorded!r}, not {chosen!r}: give the table's own")
    model = residual.template_name(residual.unit_power if template is None else template)
    if given.get("residual") != model:
        raise TableMismatch(f"the table's residual is {given.get('residual')!r}, not {model!r}: give its template")


def check_row(row: dict, **options) -> None:
    """Refuse (TableMismatch) inputs that do not give a table row. The row is forecast again with them (telescope,
    cosmology, template, cosmo, expt) and its damping prior, and must return the row's error and response to
    SAME_FORECAST (builds of NumPy and SciPy differ by far less). check_table compares names, and a telescope or
    cosmology file edited under the same name gives another forecast that its name does not show."""
    F, names, _ = forecast.channel_fisher(limits._band(row), **forecast.chosen(options))
    fresh = tolerance(F, names, row["damping_prior_information"])
    scale = max(map(abs, row.get("dilations", {}).get("response", [row["response_dv"]])))
    if (
        abs(fresh["sigma_dv"] / row["sigma_dv"] - 1) > SAME_FORECAST
        or abs(fresh["response_dv"] - row["response_dv"]) > SAME_FORECAST * scale
    ):
        raise TableMismatch(
            f"channel {row['channel']} of the table has sigma_dv = {row['sigma_dv']:.6g} and response "
            f"{row['response_dv']:.6g}, and these inputs give {fresh['sigma_dv']:.6g} and {fresh['response_dv']:.6g}: "
            "the table was made with another telescope, cosmology or template; build it again with these inputs"
        )


def power_limits(
    channels=None,
    table=None,
    *,
    zeta: float | None = None,
    coupling: float = 1.0,
    target=None,
    edges=None,
    counted: str | None = None,
    workers: int | None = None,
    progress=None,
    searched=None,
    on_search=None,
    fit_at_limit: bool = True,
    fitted=None,
    on_fit=None,
    telescope=None,
    cosmology=None,
    **options,
) -> dict:
    """The power limit and the shelf limit of each channel of a table (by default the shipped table).

    channels are the channel numbers to search (default: every row). zeta defaults to the table's. target is
    limits.search_limit's and shared.shared_tolerances' (default: D_V). edges are the survey's redshift edges for
    the shared tolerance (default: the telescope's survey bins; a telescope without them has none), and counted the
    role of the channels that share a bin (counted_role). telescope and cosmology (a name, a file or an object) and
    ``options`` (template) must be the table's own (check_table by name, and check_row by forecasting the first
    channel again, which takes a few seconds). progress, if given, is called with one line of
    text as each step ends, and on_search with (channel, search) as each search ends. searched maps channels to
    searches already made (limits.search_limit results, such as those on_search saved), which are used in place of
    a search where they are this run's (reusable). fit_at_limit=False leaves out the fit at a power limit that the
    shared tolerance sets, and fitted and on_fit are searched and on_search for those fits. Returns

        inputs      zeta, coupling, target, edges, counted, telescope, cosmology, retained hours
        shared      the survey bins of the shared tolerance (shared.shared_tolerances) and the response of
                    every bin to each channel per mK^2 ("response_per_mK2", by channel), or None
        joint       the first-order shift of every survey bin, in its joint error, with the counted channels of
                    this run at their power limits (shared.joint_shift: "shift" and "worst", with the
                    "channels" summed and the bin of the "largest" shift), or None without survey bins
        channels    per channel: its band, the searched limit, the shared tolerance and its bin (None where it
                    has none), the power limit and which of the two set it ("searched_limit", "shared_tolerance"),
                    power_scale (beta_c), x_lim and x_tol with their dB, the search's summary (SUMMARY, at the
                    searched limit) and "at_limit", the fit at the power limit: its power, which fit it is
                    ("search": the search's own, at a searched limit; "fit": one made at the shared tolerance;
                    None: not fitted), whether it is accepted, the signed finite shift bias_over_sigma at the
                    last orders, those orders, and their change and convergence (shift_at_limit_over_sigma is
                    that shift, for the CSV)
        searches    every search in full (limits.search_limit), by channel
        fits        every fit at a shared tolerance in full (limits.fit_ladder), by channel
    """
    table = read_table() if table is None else table
    rows = {r["channel"]: r for r in table["channels"]}
    picked = list(rows) if channels is None else list(channels)
    if unknown := sorted(set(picked) - set(rows)):
        raise ValueError(f"no channels {unknown} in the table")
    if not picked:
        raise ValueError("at least one channel is required")
    zeta = table_zeta(table) if zeta is None else zeta
    residual.check_coupling(coupling)
    check_table(table, telescope, cosmology, options.get("template"))
    say = progress or (lambda line: None)
    choice = {k: v for k, v in (("telescope", telescope), ("cosmology", cosmology)) if v is not None}
    options = dict(options, **choice)
    check_row(rows[picked[0]], **options)
    observed = telescopes.entry(telescopes.DEFAULT_TELESCOPE if telescope is None else telescope)
    edges = observed.survey_z_edges if edges is None else edges
    bins = None
    if edges is not None:
        counted = counted_role(rows.values()) if counted is None else counted
        start = time.monotonic()
        bands = [limits._band(r) for r in rows.values()]
        bins = shared.shared_tolerances(
            bands, zeta=zeta, edges=edges, workers=workers, counted=counted, target=target, **options
        )
        say(f"shared tolerance: {len(bins['bins'])} survey bins, {time.monotonic() - start:.0f} s")
    shares = {r["channel"]: r.get("shared") for r in bins["channels"]} if bins else {}

    searches = {}
    for channel, result in (searched or {}).items():
        if channel in picked and reusable(result, rows[channel], zeta, target, **options):
            searches[channel] = result
    left = [c for c in picked if c not in searches]
    workers = min(len(left), workers or os.cpu_count() or 1)
    search = partial(_search, table=table, zeta=zeta, target=target, options=options)
    reused = f" ({len(searches)} reused)" if searches else ""
    say(f"searching {len(left)} channel{'s' * (len(left) != 1)}{reused}, {max(workers, 1)} at a time")

    def done(channel, result):
        searches[channel] = result
        if on_search is not None:
            on_search(channel, result)
        changing = "" if result.get("orders_converged", True) else ", refits still changing at the last orders"
        say(
            f"channel {channel}: searched limit {result['power_limit_mK2']:.6g} mK^2 (fraction {result['fraction']!r}, "
            f"{result['boundary_reason']}{changing}), {result['seconds']:.0f} s [{len(searches)}/{len(picked)}]"
        )

    if workers == 1:
        for channel in left:
            done(channel, search(channel))
    elif left:
        _check_workers((table, options))
        with ProcessPoolExecutor(max_workers=workers) as pool:
            running = {pool.submit(search, channel): channel for channel in left}
            for future in as_completed(running):
                done(running[future], future.result())

    out = []
    for channel in picked:
        row, found = rows[channel], searches[channel]
        own, share = found["power_limit_mK2"], shares.get(channel)
        tolerance = None if share is None else float(share["tolerance_mK2"])
        by_share = tolerance is not None and tolerance < own
        limit = tolerance if by_share else own
        entry = {
            "channel": channel,
            "role": row.get("role"),
            "low_mhz": row["low_mhz"],
            "high_mhz": row["high_mhz"],
            "z_center": row["z_center"],
            "searched_limit_mK2": own,
            "shared_tolerance_mK2": tolerance,
            "shared_bin": None if share is None else share["bin"],
            "power_limit_mK2": limit,
            "set_by": "shared_tolerance" if by_share else "searched_limit",
        }
        normalization = row.get("normalization")
        if normalization is not None:
            x_lim = residual.shelf_level(limit, normalization["power_scale"])
            x_tol = residual.shelf_level(limit, normalization["power_scale"], coupling)
            entry.update(
                power_scale=normalization["power_scale"],
                x_lim=x_lim,
                x_lim_db=residual.decibels(x_lim),
                x_tol=x_tol,
                x_tol_db=residual.decibels(x_tol),
            )
        entry["search"] = {k: found[k] for k in SUMMARY if k in found}
        out.append(entry)

    fits = {}
    wanted = [e["channel"] for e in out if e["set_by"] == "shared_tolerance"] if fit_at_limit else []
    for channel in wanted:
        limit, earlier = next(e["power_limit_mK2"] for e in out if e["channel"] == channel), (fitted or {}).get(channel)
        if earlier and earlier.get("power_mK2") == limit and reusable(earlier, rows[channel], zeta, target, **options):
            fits[channel] = earlier
    jobs = {
        e["channel"]: (rows[e["channel"]], e["power_limit_mK2"], _seed(searches[e["channel"]], e["power_limit_mK2"]))
        for e in out
        if e["channel"] in wanted and e["channel"] not in fits
    }
    if wanted:
        reused = f" ({len(fits)} reused)" if fits else ""
        say(f"fitting {len(jobs)} channel{'s' * (len(jobs) != 1)} at the shared tolerance{reused}")

    def fitted_one(channel, fit):
        fits[channel] = fit
        if on_fit is not None:
            on_fit(channel, fit)
        shift = f"shift {fit['bias_over_sigma']:+.4f} errors at orders {tuple(fit['orders'])}" if fit["refits"] else ""
        say(
            f"channel {channel}: fit at the shared tolerance "
            + (shift if fit["accepted"] else f"rejected{', ' * bool(shift)}{shift}")
            + f", {fit['seconds']:.0f} s [{len(fits)}/{len(wanted)}]"
        )

    fit = partial(_fit, zeta=zeta, target=target, options=options)
    fit_workers = min(len(jobs), workers or os.cpu_count() or 1)
    if fit_workers == 1:
        for channel, job in jobs.items():
            fitted_one(channel, fit(job))
    elif jobs:
        _check_workers((table, options))
        with ProcessPoolExecutor(max_workers=fit_workers) as pool:
            running = {pool.submit(fit, job): channel for channel, job in jobs.items()}
            for future in as_completed(running):
                fitted_one(running[future], future.result())
    for entry in out:
        channel, limit = entry["channel"], entry["power_limit_mK2"]
        if entry["set_by"] == "searched_limit":
            entry["at_limit"] = _at_limit(limit, dict(searches[channel], accepted=True), "search")
        else:
            entry["at_limit"] = _at_limit(limit, fits.get(channel), "fit" if channel in fits else None)
        entry["shift_at_limit_over_sigma"] = entry["at_limit"].get("bias_over_sigma")
    joint = None
    if bins is not None:
        powers = {e["channel"]: e["power_limit_mK2"] for e in out if e["role"] == counted}
        if powers:
            joint = dict(channels=sorted(powers), **shared.joint_shift(bins["channels"], powers))
            worst = max(range(len(joint["shift"])), key=lambda i: abs(joint["shift"][i]))
            joint["largest"] = {"bin": worst, "z": bins["bins"][worst]["z"], "shift": joint["shift"][worst]}
            low, high = joint["largest"]["z"]
            over = sum(abs(v) > zeta for v in joint["shift"])
            say(
                f"joint first-order shift with {len(powers)} channel{'s' * (len(powers) != 1)} at the limits: "
                f"largest {joint['largest']['shift']:+.3f} errors, in z = {low:g} to {high:g}"
                + (f"; {over} of {len(joint['shift'])} bins exceed zeta = {zeta:g}" if over else "")
            )
    given = table.get("inputs", {})
    return {
        "schema": SCHEMA,
        "inputs": {
            "zeta": zeta,
            "coupling": coupling,
            "target": "dv" if target is None else target,
            "edges": None if edges is None else list(edges),
            "counted": counted if edges is not None else None,
            "telescope": given.get("telescope", telescopes.DEFAULT_TELESCOPE),
            "cosmology": given.get("cosmology"),
            "retained_hours": given.get("retained_hours"),
            "residual": given.get("residual"),
        },
        "provenance": {
            **provenance(observed, cosmology=cosmologies.DEFAULT_COSMOLOGY if cosmology is None else cosmology),
            "table": table.get("provenance"),
        },
        "shared": None
        if bins is None
        else {
            **{k: v for k, v in bins.items() if k != "channels"},
            "response_per_mK2": {str(r["channel"]): r["response_per_mK2"]["shared"] for r in bins["channels"]},
        },
        "joint": joint,
        "channels": out,
        "searches": {str(c): searches[c] for c in picked},
        "fits": {str(c): fits[c] for c in picked if c in fits},
    }


def write_search(out, channel: int, search: dict, folder: str = SEARCHES) -> Path:
    """Write one search in full to <out>/searches/channel_<channel>.json (or, with folder=FITS, one fit at a
    shared tolerance to <out>/fits_at_limit)."""
    folder = Path(out) / folder
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / f"channel_{channel}.json"
    path.write_text(json.dumps(search, allow_nan=False) + "\n")
    return path


def read_searches(out, folder: str = SEARCHES) -> dict:
    """The searches written to <out>/searches, by channel (empty where there are none); with folder=FITS, the
    fits written to <out>/fits_at_limit."""
    folder = Path(out) / folder
    files = sorted(folder.glob("channel_*.json")) if folder.is_dir() else []
    return {int(f.stem.removeprefix("channel_")): json.loads(f.read_text()) for f in files}


def write_limits(result: dict, out) -> list[Path]:
    """Write <out>/power_limits.json (strict JSON, without the full searches and fits), <out>/power_limits.csv
    (CSV_COLUMNS), every search in full to <out>/searches and every fit at a shared tolerance to
    <out>/fits_at_limit (write_search)."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    js, cs = out / LIMITS, out / "power_limits.csv"
    summary = {k: v for k, v in result.items() if k not in ("searches", "fits")}
    js.write_text(json.dumps(summary, indent=1, allow_nan=False) + "\n")
    for channel, search in result["searches"].items():
        write_search(out, int(channel), search)
    for channel, fit in result.get("fits", {}).items():
        write_search(out, int(channel), fit, FITS)
    with cs.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=CSV_COLUMNS, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in result["channels"]:
            w.writerow({k: (repr(v) if isinstance(v, float) else v) for k, v in r.items()})
    return [js, cs, out / SEARCHES] + ([out / FITS] if result.get("fits") else [])


def read_limits(path) -> dict:
    """A written power_limits.json."""
    result = json.loads(Path(path).read_text())
    if result.get("schema") != SCHEMA:
        raise ValueError(f"{path}: not a {SCHEMA} file")
    return result
