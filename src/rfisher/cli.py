"""rfisher table    -- forecast every channel and write the table
rfisher figures  -- draw the per-channel plates and the summary from a table
rfisher overview -- reproduce the CHIME Overview forecast, then run it in 6 MHz channels (--telescope, --cosmology)

--telescope, --cosmology and --rfi take a shipped name or the path of one's own JSON file (README: "Your own
telescope, cosmology or interferer").
"""

import argparse
from pathlib import Path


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
    t.add_argument("--workers", type=int)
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
    if args.command == "figures":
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
    telescope = cosmology = None
    if args.command in ("table", "overview"):  # a name stays a name; a file is read here, once
        from . import cosmologies, telescopes

        try:
            telescope = telescopes.resolve(args.telescope)
            cosmology = cosmologies.resolve(args.cosmology)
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
        from . import rfi

        try:
            template = rfi.load_template(args.template)
        except (ImportError, AttributeError, TypeError, ValueError) as error:
            ap.error(f"cannot load template: {error}")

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

    else:
        from .science.bao.figures import draw_all

        for path in draw_all(drawn, args.out, pick):
            print(path)


if __name__ == "__main__":  # pragma: no cover
    main()
