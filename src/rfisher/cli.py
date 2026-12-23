"""rfisher table    -- forecast every channel and write the table
rfisher limits   -- the power limit and the shelf limit of every channel of a table
rfisher figures  -- draw the per-channel plates and the summary from a table
rfisher overview -- reproduce the CHIME Overview forecast, then run it in 6 MHz channels (--telescope, --cosmology)

--telescope, --cosmology and --rfi take a shipped name or the path of one's own JSON file (README: "Your own
telescope"). --zeta is the error budget (a tolerance shifts the distance by zeta errors), --hours the retained time
and --coupling the fraction f_c of the interferer's power that reaches the map, which sets the shelf levels: they
rise by 1 / sqrt(f_c).
"""

import argparse
from pathlib import Path


def add_choices(parser) -> None:
    """The options of the criterion, the exposure and the coupling."""
    parser.add_argument(
        "--zeta", type=float, default=1.0, help="error budget: a limit shifts the distance by zeta errors (default: 1)"
    )
    parser.add_argument(
        "--hours", type=float, help="retained hours of data (default: the telescope's, one Julian year, 8766 h)"
    )
    parser.add_argument(
        "--coupling",
        type=float,
        default=1.0,
        help="fraction 0 < f_c <= 1 of the interferer's power that reaches the map; levels rise by 1/sqrt(f_c) "
        "(default: 1, full coupling)",
    )


def check_choices(ap, args) -> None:
    """Refuse a zeta, hours or coupling out of range as a usage error."""
    import math

    zeta, hours, coupling = (getattr(args, key, None) for key in ("zeta", "hours", "coupling"))
    if zeta is not None and not (math.isfinite(zeta) and zeta > 0):
        ap.error(f"--zeta must be finite and positive, not {zeta}")
    if hours is not None and not (math.isfinite(hours) and hours > 0):
        ap.error(f"--hours must be finite and positive, not {hours}")
    if coupling is not None and not 0 < coupling <= 1:
        ap.error(f"--coupling must satisfy 0 < f_c <= 1, not {coupling}")


def main(argv=None):
    ap = argparse.ArgumentParser(
        prog="rfisher", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    sub = ap.add_subparsers(dest="command", required=True)
    t = sub.add_parser("table", help="forecast every channel and write the table")
    t.add_argument("--out", type=Path, required=True)
    t.add_argument("--channels", help="comma-separated channel numbers (default: all)")
    where = t.add_mutually_exclusive_group()
    where.add_argument(
        "--rfi", default="dtv", help="interferer whose bands are forecast: a name or an interferer file (default: dtv)"
    )
    where.add_argument("--bands", type=Path, help="band CSV with channel, low_mhz, high_mhz, in place of --rfi")
    t.add_argument(
        "--template",
        help="residual template: flat, an interferer's name or file, or package.module:function (default: flat)",
    )
    t.add_argument("--target", help="also give the tolerance on dv, aperp, apar or fs8")
    t.add_argument(
        "--telescope", default="chime", help="telescope: chime, chord, hirax or a telescope file (default: chime)"
    )
    t.add_argument(
        "--cosmology",
        default="cmbspa2026",
        help="cosmology: cmbspa2026, planck2018 or a cosmology file (default: cmbspa2026)",
    )
    t.add_argument("--backend", default="radiofisher", help="Fisher backend (default: radiofisher)")
    t.add_argument(
        "--damping",
        choices=("survey", "local"),
        default="survey",
        help="s_NL shared with the survey's Overview bins (default), or fitted on each channel alone",
    )
    add_choices(t)
    t.add_argument("--workers", type=int)
    li = sub.add_parser("limits", help="the power limit and the shelf limit of every channel of a table")
    li.add_argument("--out", type=Path, required=True)
    li.add_argument("--table", type=Path, help="table JSON (default: the shipped table)")
    li.add_argument("--channels", help="comma-separated channel numbers to search (default: all)")
    li.add_argument("--target", help="hold dv (default), aperp, apar or fs8 to zeta errors")
    li.add_argument(
        "--telescope", default="chime", help="the table's telescope: a name or a telescope file (default: chime)"
    )
    li.add_argument("--cosmology", default="cmbspa2026", help="the table's cosmology (default: cmbspa2026)")
    li.add_argument("--template", help="the table's residual template (default: flat)")
    li.add_argument("--edges", help="comma-separated survey redshift edges (default: the telescope's survey bins)")
    li.add_argument("--counted", help="role of the channels that share a bin's tolerance (default: dtv)")
    li.add_argument(
        "--zeta", type=float, help="error budget: a limit shifts the distance by zeta errors (default: the table's)"
    )
    li.add_argument(
        "--hours", type=float, help="the table's retained hours (default: the telescope's, one Julian year, 8766 h)"
    )
    li.add_argument(
        "--coupling",
        type=float,
        default=1.0,
        help="fraction 0 < f_c <= 1 of the interferer's power that reaches the map; x_tol = x_lim / sqrt(f_c) "
        "(default: 1)",
    )
    li.add_argument(
        "--workers",
        type=int,
        help="searches run at once, one channel each (default: every CPU); a search refitting at orders (16, 32) "
        "holds about 30 GB",
    )
    li.add_argument(
        "--resume",
        action="store_true",
        help="reuse the searches and the fits already written to --out/searches and --out/fits_at_limit",
    )
    li.add_argument(
        "--no-fit-at-limit",
        action="store_true",
        help="leave out the finite fit at a power limit that the shared tolerance sets",
    )
    f = sub.add_parser("figures", help="draw the per-channel plates and the summary")
    f.add_argument("--table", type=Path, help="table JSON (default: the shipped table)")
    f.add_argument("--out", type=Path, required=True)
    f.add_argument("--channels", help="comma-separated channel numbers (default: all)")
    o = sub.add_parser("overview", help="reproduce the CHIME Overview forecast and run it in 6 MHz channels")
    o.add_argument("--out", type=Path, required=True)
    o.add_argument("--workers", type=int)
    o.add_argument(
        "--telescope",
        default="chime",
        help="telescope with survey bins and 'all' baselines: a name or a telescope file (default: chime)",
    )
    o.add_argument(
        "--cosmology",
        default="planck2018",
        help="cosmology: a name or a cosmology file (default: planck2018, the Overview's)",
    )
    args = ap.parse_args(argv)
    pick = None
    if getattr(args, "channels", None) is not None:
        tokens = args.channels.split(",")
        if not all(t.strip().lstrip("-").isdigit() for t in tokens):
            ap.error(f"--channels takes comma-separated channel numbers, not {args.channels!r}")
        pick = {int(t) for t in tokens}
    band_file = getattr(args, "bands", None)
    if getattr(args, "target", None) is not None:
        from .science.bao.tolerance import TARGETS

        if args.target not in TARGETS:
            ap.error(f"unknown target {args.target!r}; choose one of {', '.join(TARGETS)}")
    # a requested channel must be in what the command reads: the table for figures, the band file otherwise
    known = None
    if args.command in ("figures", "limits"):
        from .science.bao.table import read_table

        try:
            drawn = read_table(args.table)
        except (OSError, ValueError) as error:  # json.JSONDecodeError is a ValueError
            ap.error(str(error))
        known = {r["channel"] for r in drawn["channels"]}
    elif args.command == "table":
        from . import rfi
        from .bands import channels

        try:
            interferer = rfi.resolve(args.rfi) if band_file is None else args.rfi
            bands = rfi.bands(interferer) if band_file is None else channels(band_file)
        except (OSError, ValueError) as error:
            ap.error(str(error))
        known = {b.channel for b in bands}
    unknown = set() if known is None else (pick or set()) - known
    if unknown:
        ap.error(f"unknown channels: {', '.join(map(str, sorted(unknown)))}")
    if getattr(args, "workers", None) is not None and args.workers < 1:
        ap.error("workers must be positive")
    check_choices(ap, args)
    telescope = cosmology = None
    if args.command in ("table", "overview", "limits"):  # a name stays a name; a file is read here, once
        from . import cosmologies, telescopes

        try:
            telescope = telescopes.resolve(args.telescope)
            cosmology = cosmologies.resolve(args.cosmology)
            if getattr(args, "hours", None) is not None:
                telescope = telescopes.observing(telescope, args.hours)
        except ValueError as error:
            ap.error(str(error))
    if args.command == "overview":
        from .science.bao.overview import OVERVIEW_BASELINES

        try:
            telescopes.survey_z_edges(telescope)
            telescopes.baselines_used(telescope, OVERVIEW_BASELINES)
        except ValueError as error:
            ap.error(str(error))
    if getattr(args, "backend", "radiofisher") != "radiofisher":
        from .science.bao.forecast import BACKENDS

        if args.backend not in BACKENDS:
            ap.error(f"unknown backend {args.backend!r}; choose one of {', '.join(sorted(BACKENDS))}")
    template = None
    if getattr(args, "template", None) is not None:
        from . import residual, rfi

        try:
            template = rfi.load_template(args.template)
        except (ImportError, AttributeError, TypeError, ValueError) as error:
            ap.error(f"cannot load template: {error}")
        try:  # a template that a table cannot name is a usage error too, found before any forecast runs
            residual.template_name(template)
        except ValueError as error:
            ap.error(str(error))

    if args.command == "table":
        from . import residual
        from .science.bao.table import build_table, check_request, write_table

        bands = [b for b in bands if pick is None or b.channel in pick]
        template = residual.unit_power if template is None else template
        try:  # a band or option the forecast cannot take is a usage error, found before any forecast runs
            survey = check_request(bands, telescope, args.backend, args.damping, cosmology=cosmology)
        except ValueError as error:
            ap.error(f"{error}" + (" (--damping local)" if "damping='local'" in str(error) else ""))
        table = build_table(
            bands,
            args.workers,
            rfi=interferer,
            template=template,
            target=args.target,
            telescope=telescope,
            cosmology=cosmology,
            backend=args.backend,
            damping="local" if survey is None else survey,
            zeta=args.zeta,
            coupling=args.coupling,
        )
        for path in write_table(table, args.out):
            print(path)
    elif args.command == "overview":
        import json

        from .science.bao.figures import overview_figure
        from .science.bao.overview import reference

        args.out.mkdir(parents=True, exist_ok=True)
        result = reference(args.workers, cosmology, telescope)
        path = args.out / f"overview_{Path(cosmologies.label(cosmology)).stem}.json"
        path.write_text(json.dumps(result, indent=1) + "\n")
        print(path)
        print(overview_figure(result, args.out))

    elif args.command == "limits":
        import sys

        from .science.bao import power_limit

        edges = None
        if args.edges is not None:
            try:
                edges = [float(z) for z in args.edges.split(",")]
            except ValueError:
                ap.error(f"--edges takes comma-separated redshifts, not {args.edges!r}")
        try:
            power_limit.check_table(drawn, telescope, cosmology, template)
            result = power_limit.power_limits(
                None if pick is None else sorted(pick),
                drawn,
                zeta=args.zeta,
                coupling=args.coupling,
                target=args.target,
                edges=edges,
                counted=args.counted,
                workers=args.workers,
                progress=lambda line: print(line, file=sys.stderr, flush=True),
                searched=power_limit.read_searches(args.out) if args.resume else None,
                on_search=lambda channel, search: power_limit.write_search(args.out, channel, search),
                fit_at_limit=not args.no_fit_at_limit,
                fitted=power_limit.read_searches(args.out, power_limit.FITS) if args.resume else None,
                on_fit=lambda channel, fit: power_limit.write_search(args.out, channel, fit, power_limit.FITS),
                telescope=telescope,
                cosmology=cosmology,
                **({} if template is None else {"template": template}),
            )
        except power_limit.TableMismatch as error:
            ap.error(str(error))
        for path in power_limit.write_limits(result, args.out):
            print(path)
    else:
        from .science.bao.figures import draw_all

        for path in draw_all(drawn, args.out, pick):
            print(path)


if __name__ == "__main__":  # pragma: no cover
    main()
