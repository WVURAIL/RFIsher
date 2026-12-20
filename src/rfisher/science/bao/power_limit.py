"""The power limit of each channel and its shelf limit: the headline numbers of the method.

The power limit of a channel is the smaller of its searched limit (limits.py)
and its shared tolerance (shared.py), where the telescope has survey bins or
the survey's redshift edges are given:

    a_lim,c = min(a_search,c, a_share,c)

A channel outside every bin count (the control, channel 37) keeps its
searched limit, and so does every channel when there are no survey bins.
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
each at those orders: give as many workers as memory allows. Searches already
made are reused (searched=, on_search=; rfisher limits --resume). The
shared tolerance forecasts every band of the table, since every counted
channel of a bin shares its tolerance, whichever channels are searched.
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
from . import limits, shared
from .table import provenance, read_table, table_zeta

SCHEMA = "rfisher-power-limits-v1"
LIMITS = "power_limits.json"
SEARCHES = "searches"  # the folder of the searches in full, one file per channel
CSV_COLUMNS = [
    "channel",
    "role",
    "low_mhz",
    "high_mhz",
    "searched_limit_mK2",
    "shared_tolerance_mK2",
    "power_limit_mK2",
    "set_by",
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
    """Refuse a telescope, cosmology, retained time or template other than the table's, which the searches would
    mix with the table's tolerances. A table records a telescope by its label, a cosmology by its name and the
    residual by its model; a table of another backend records no telescope or cosmology and is refused."""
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
            raise ValueError(f"the table's {what} is {recorded!r}, not {chosen!r}: give the table's own")
    model = residual.template_name(residual.unit_power if template is None else template)
    if given.get("residual") != model:
        raise ValueError(f"the table's residual is {given.get('residual')!r}, not {model!r}: give its template")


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
    telescope=None,
    cosmology=None,
    **options,
) -> dict:
    """The power limit and the shelf limit of each channel of a table (by default the shipped table).

    channels are the channel numbers to search (default: every row). zeta defaults to the table's. target is
    limits.search_limit's and shared.shared_tolerances' (default: D_V). edges are the survey's redshift edges for
    the shared tolerance (default: the telescope's survey bins; a telescope without them has none), and counted the
    role of the channels that share a bin (counted_role). telescope and cosmology (a name, a file or an object) and
    ``options`` (template) must be the table's own (check_table). progress, if given, is called with one line of
    text as each step ends, and on_search with (channel, search) as each search ends. searched maps channels to
    searches already made (limits.search_limit results, such as those on_search saved), which are used in place of
    a search where they are this run's (reusable). Returns

        inputs      zeta, coupling, target, edges, counted, telescope, cosmology, retained hours
        shared      the survey bins of the shared tolerance (shared.shared_tolerances), or None
        channels    per channel: its band, the searched limit, the shared tolerance and its bin (None where it
                    has none), the power limit and which of the two set it ("searched_limit", "shared_tolerance"),
                    power_scale (beta_c), x_lim and x_tol with their dB, and the search's summary (SUMMARY)
        searches    every search in full (limits.search_limit), by channel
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
        say(
            f"channel {channel}: searched limit {result['power_limit_mK2']:.6g} mK^2 (fraction {result['fraction']!r}, "
            f"{result['boundary_reason']}), {result['seconds']:.0f} s [{len(searches)}/{len(picked)}]"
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
        "shared": None if bins is None else {k: v for k, v in bins.items() if k != "channels"},
        "channels": out,
        "searches": {str(c): searches[c] for c in picked},
    }


def write_search(out, channel: int, search: dict) -> Path:
    """Write one search in full to <out>/searches/channel_<channel>.json."""
    folder = Path(out) / SEARCHES
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / f"channel_{channel}.json"
    path.write_text(json.dumps(search, allow_nan=False) + "\n")
    return path


def read_searches(out) -> dict:
    """The searches written to <out>/searches, by channel (empty where there are none)."""
    folder = Path(out) / SEARCHES
    files = sorted(folder.glob("channel_*.json")) if folder.is_dir() else []
    return {int(f.stem.removeprefix("channel_")): json.loads(f.read_text()) for f in files}


def write_limits(result: dict, out) -> list[Path]:
    """Write <out>/power_limits.json (strict JSON, without the full searches), <out>/power_limits.csv (CSV_COLUMNS)
    and every search in full to <out>/searches (write_search)."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    js, cs = out / LIMITS, out / "power_limits.csv"
    js.write_text(json.dumps({k: v for k, v in result.items() if k != "searches"}, indent=1, allow_nan=False) + "\n")
    for channel, search in result["searches"].items():
        write_search(out, int(channel), search)
    with cs.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=CSV_COLUMNS, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in result["channels"]:
            w.writerow({k: (repr(v) if isinstance(v, float) else v) for k, v in r.items()})
    return [js, cs, out / SEARCHES]


def read_limits(path) -> dict:
    """A written power_limits.json."""
    result = json.loads(Path(path).read_text())
    if result.get("schema") != SCHEMA:
        raise ValueError(f"{path}: not a {SCHEMA} file")
    return result
