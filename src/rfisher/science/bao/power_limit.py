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
(limits.channel_limit), and the shelf limits read its power scale. Every
selected row is therefore forecast again with the inputs given and must
return them (check_row), and a telescope or cosmology file must be the one
the table was made with (check_table). The searches run one channel per
worker process; a search takes ten to forty minutes on one CPU, and hours on
the channels that refit up to orders (16, 32) or (32, 16) (CHIME's channels
16 to 18), which hold about 30 GB each at those orders: give as many workers
as memory allows. Searches and fits already made are reused (searched=,
on_search=, fitted=, on_fit=; rfisher limits --resume). The shared tolerance
forecasts every band of the table, since every counted channel of a bin
shares its tolerance, whichever channels are searched.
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
from .table import forecast_files, given_inputs, provenance, read_table, table_zeta
from .tolerance import target_tolerance, tolerance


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
    "fit_at_limit",
    "accepted_at_limit",
    "orders_converged_at_limit",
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


# the files a table records by SHA-256 (table.given_inputs and table.forecast_files), as check_table names them
FILES = {
    "telescope": "telescope file",
    "cosmology": "cosmology file",
    "baseline_density": "baseline density table",
    "pk_table": "P(k) table",
}


def check_table(table: dict, telescope=None, cosmology=None, template=None) -> None:
    """Refuse (TableMismatch) a telescope, cosmology, retained time or template other than the table's, which the
    searches would mix with the table's tolerances. A table records a telescope by its label, a cosmology by its
    name and the residual by its model, and four files by their SHA-256: a telescope file, a cosmology file, and
    the baseline density and P(k) tables the forecast read through them (FILES). A file changed since the table
    was made is refused, whatever the change: a baseline or P(k) table can change the survey's damping prior
    and leave the selected rows as they were, which check_row would pass. A table that records no hash for a
    file is left to check_row. A table of another backend records no telescope or cosmology and is refused."""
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
    recorded = table.get("provenance") or {}
    current = {**forecast_files(telescope, cosmology), **given_inputs(telescope, cosmology)}
    for key, what in FILES.items():
        if key not in recorded or key not in current:
            continue
        now, then = current[key], recorded[key]
        if (now is None) != (then is None):  # the baseline density: single-dish mode reads none
            raise TableMismatch(
                f"the table was made {'without' if then is None else 'with'} a {what} and the telescope now reads "
                f"{'one' if then is None else 'none'}: build the table again"
            )
        if now and then and "sha256" in now and "sha256" in then and now["sha256"] != then["sha256"]:
            raise TableMismatch(
                f"the {what} {now.get('file') or now['name']} has changed since the table was made "
                f"(SHA-256 {now['sha256'][:12]}, the table's {then['sha256'][:12]}): build the table again with "
                "this file"
            )


def check_row(row: dict, **options) -> None:
    """Refuse (TableMismatch) inputs that do not give a table row. The row is forecast again with them (telescope,
    cosmology, template, cosmo, expt) and its damping prior, and must return what the limits take from it, to
    SAME_FORECAST (builds of NumPy and SciPy differ by far less): its error and response, those of its target
    where it has one, and its power scale (or none, where the row has none). check_table compares names and the
    hash of a file. A telescope or cosmology changed under the same name gives another forecast that its name does
    not show, and a change that leaves the forecast alone can still move the power scale: the noise goes as
    T_sys^2 / N_beam and the power scale as T_sys^2 / M_c. The survey's information behind a shared damping prior
    is the table's and is not forecast again."""
    template = options.get("template", residual.unit_power)
    F, names, p = forecast.channel_fisher(limits._band(row), **forecast.chosen(options))
    prior = row["damping_prior_information"]
    again = "the table was made with another telescope, cosmology or template; build it again with these inputs"
    fresh = tolerance(F, names, prior)
    scale = max(map(abs, row.get("dilations", {}).get("response", [row["response_dv"]])))
    if (
        abs(fresh["sigma_dv"] / row["sigma_dv"] - 1) > SAME_FORECAST
        or abs(fresh["response_dv"] - row["response_dv"]) > SAME_FORECAST * scale
    ):
        raise TableMismatch(
            f"channel {row['channel']} of the table has sigma_dv = {row['sigma_dv']:.6g} and response "
            f"{row['response_dv']:.6g}, and these inputs give {fresh['sigma_dv']:.6g} and {fresh['response_dv']:.6g}: "
            + again
        )
    if "target" in row:
        then = row["target"]
        now = target_tolerance(F, names, then["weights"], damping_information=prior)
        if abs(now["sigma"] / then["sigma"] - 1) > SAME_FORECAST or abs(
            now["response"] - then["response"]
        ) > SAME_FORECAST * max(scale, abs(then["response"])):
            raise TableMismatch(
                f"channel {row['channel']} of the table has the target's sigma = {then['sigma']:.6g} and response "
                f"{then['response']:.6g}, and these inputs give {now['sigma']:.6g} and {now['response']:.6g}: " + again
            )
    then, now = row.get("normalization"), forecast.normalization(p, template)
    then, now = (None if n is None else n["power_scale"] for n in (then, now))
    if (then is None) != (now is None) or (now is not None and abs(now / then - 1) > SAME_FORECAST):
        raise TableMismatch(
            f"channel {row['channel']} of the table has the power scale {_shown(then)} (T_sys^2 / M_c), and these "
            f"inputs give {_shown(now)}: the shelf limits would be converted with another telescope's; " + again
        )


def _shown(power_scale) -> str:
    return "none" if power_scale is None else f"{power_scale:.6g}"


def _checked(row, options) -> None:
    check_row(row, **options)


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
    ``options`` (template) must be the table's own: check_table compares names and the hash of every file, and
    check_row forecasts every selected channel again (seconds each, on the workers), so that a search or a fit
    made earlier is reused only for a row these inputs give. workers is the most worker processes at a time, for
    the checks, the searches and the fits (default: one per CPU; zero or less is refused). progress, if given, is
    called with one line of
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
                    last orders, those orders, and their change and convergence (shift_at_limit_over_sigma,
                    fit_at_limit, accepted_at_limit and orders_converged_at_limit repeat four of them for the
                    CSV)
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
    if workers is not None and workers < 1:
        raise ValueError("workers must be positive")
    zeta = table_zeta(table) if zeta is None else zeta
    residual.check_coupling(coupling)
    check_table(table, telescope, cosmology, options.get("template"))
    say = progress or (lambda line: None)
    choice = {k: v for k, v in (("telescope", telescope), ("cosmology", cosmology)) if v is not None}
    options = dict(options, **choice)
    cap = workers or os.cpu_count() or 1  # the most worker processes at a time: checks, searches and fits
    start = time.monotonic()
    if min(len(picked), cap) == 1:
        for channel in picked:
            check_row(rows[channel], **options)
    else:
        _check_workers(options)
        with ProcessPoolExecutor(max_workers=min(len(picked), cap)) as pool:
            list(pool.map(partial(_checked, options=options), [rows[c] for c in picked]))
    say(f"table: {len(picked)} row{'s' * (len(picked) != 1)} forecast again, {time.monotonic() - start:.0f} s")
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
    search_workers = min(len(left), cap)
    search = partial(_search, table=table, zeta=zeta, target=target, options=options)
    reused = f" ({len(searches)} reused)" if searches else ""
    say(f"searching {len(left)} channel{'s' * (len(left) != 1)}{reused}, {max(search_workers, 1)} at a time")

    def done(channel, result):
        searches[channel] = result
        if on_search is not None:
            on_search(channel, result)
        changing = "" if result.get("orders_converged", True) else ", refits still changing at the last orders"
        say(
            f"channel {channel}: searched limit {result['power_limit_mK2']:.6g} mK^2 (fraction {result['fraction']!r}, "
            f"{result['boundary_reason']}{changing}), {result['seconds']:.0f} s [{len(searches)}/{len(picked)}]"
        )

    if search_workers == 1:
        for channel in left:
            done(channel, search(channel))
    elif left:
        _check_workers((table, options))
        with ProcessPoolExecutor(max_workers=search_workers) as pool:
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
        changing = "" if fit.get("orders_converged", True) else ", refits still changing at the last orders"
        say(
            f"channel {channel}: fit at the shared tolerance "
            + (shift if fit["accepted"] else f"rejected{', ' * bool(shift)}{shift}")
            + f"{changing}, {fit['seconds']:.0f} s [{len(fits)}/{len(wanted)}]"
        )

    fit = partial(_fit, zeta=zeta, target=target, options=options)
    fit_workers = min(len(jobs), cap)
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
        entry.update({f"{k}_at_limit": entry["at_limit"].get(k) for k in ("fit", "accepted", "orders_converged")})
    for what, state in (  # also of the searches and fits reused, which print no line of their own
        ("not fitted", lambda at: at["fit"] is None),
        ("fit rejected", lambda at: at.get("accepted") is False),
        ("refits still changing at the last orders", lambda at: at.get("orders_converged") is False),
    ):
        if found := [str(e["channel"]) for e in out if state(e["at_limit"])]:
            say(f"at the power limit, {what}: channel{'s' * (len(found) != 1)} {', '.join(found)}")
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
