"""Unit-power response and tolerance figures from the saved channel table."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from ... import residual, rfi, telescopes
from ... import wvu_palette as wvu
from ...bands import NU21_MHZ

INK, MUTED, GRID, SURF = wvu.INK, wvu.MUTED, wvu.tint(wvu.SENECA_GRAY, 0.3), wvu.WHITE
LINE = wvu.BLUE
GRID_DARK = wvu.SENECA_GRAY
COSMOLOGY_LABELS = {"planck2018": "Planck 2018"}
STYLE = {
    **wvu.plot_rcparams(),
    "font.size": 10.5,
    "axes.edgecolor": MUTED,
    "xtick.color": MUTED,
    "ytick.color": MUTED,
    "axes.labelcolor": INK,
    "figure.facecolor": SURF,
    "axes.facecolor": SURF,
    "text.color": INK,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.titlelocation": "left",
}


def _tidy(ax):
    ax.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def _units(row) -> str:
    """The amplitude units a row records (the backend's), for an axis label."""
    return row.get("residual", {}).get("power_units", residual.UNITS).replace("^2", "²")


def _exposure(hours) -> str:
    """The retained time a table states, for a label ('' when its backend states none)."""
    if hours is None:
        return ""
    return "one year" if hours == telescopes.RETAINED_HOURS else f"{hours:,.0f} retained hours"


def bias_line(ax, row, hours=telescopes.RETAINED_HOURS):
    """|bias| / sigma of D_V = a |response_dv|, against strength a: the local first-order screen.

    The legend gives the sign of the physical distance shift, -a response_dv. The criterion is the row's own:
    a_tol |response_dv| is the zeta its table was made at, so the marked crossing lies on the line at any zeta.
    A row with zero response has no first-order tolerance (a_tol is null): the panel says so and draws no line.
    """
    exposure = _exposure(hours)
    ax.text(
        0.97,
        0.04,
        f"σ(D_V)/D_V = {100 * row['sigma_dv']:.2f}%, {exposure + ', ' if exposure else ''}clean",
        transform=ax.transAxes,
        ha="right",
        fontsize=9,
        color=MUTED,
    )
    ax.set(
        xlabel=f"additive residual power ({_units(row)})",
        ylabel="|bias| ÷ σ of D_V",
        title="Local first-order screen: the bias grows in proportion to the power",
    )
    if row["a_tol"] is None:
        ax.text(0.5, 0.5, "zero first-order response: no tolerance", transform=ax.transAxes, ha="center")
        return
    a = row["a_tol"] * np.logspace(-3, 1, 200)
    q = row["response_dv"]
    zeta = round(row["a_tol"] * abs(q), 9)  # the criterion of the row's table: a_tol = zeta / |response_dv|
    ax.plot(a, a * abs(q), color=LINE, lw=2.2, label=f"D_V: bias {'−' if q > 0 else '+'}{abs(q):,.0f} σ per unit a")
    ax.axhline(zeta, color=INK, ls="--", lw=1.1)
    ax.axvline(row["a_tol"], color=MUTED, lw=1)
    ax.plot(row["a_tol"], zeta, "o", color=INK, ms=6)
    ax.annotate(
        f"a_tol = {row['a_tol']:.2g}", (row["a_tol"], zeta), xytext=(8, -22), textcoords="offset points", fontsize=9.5
    )
    ax.text(a[0] * 1.6, 1.35 * zeta, "bias = σ" if zeta == 1 else f"bias = {zeta:g} σ", fontsize=9)
    ax.set(xscale="log", yscale="log", xlim=(a[0], a[-1]), ylim=(1e-5, 1e3))
    ax.legend(frameon=False, fontsize=9, loc="upper left")


def plate(row, out: Path, hours) -> Path:
    with plt.rc_context(STYLE):
        fig, ax = plt.subplots(figsize=(8, 5), constrained_layout=True)
        bias_line(ax, row, hours)
        _tidy(ax)
        fig.suptitle(f"Channel {row['channel']}: {row['low_mhz']:g}–{row['high_mhz']:g} MHz")
        path = out / f"channel_{row['channel']:02d}.png"
        fig.savefig(path, dpi=110)
        plt.close(fig)
    return path


def summary_title(table) -> str:
    """The title of the shipped table's summary, with whatever a table's inputs change from it named."""
    given = table["inputs"]
    widths = {r["high_mhz"] - r["low_mhz"] for r in table["channels"]}
    channel = f"{widths.pop():g} MHz channel" if len(widths) == 1 else "channel"
    model = given.get("residual", residual.MODEL)
    label = given["rfi"]["label"] if "rfi" in given else rfi.entry().label
    power = f"flat additive {label} power" if model == residual.MODEL else f"residual {model}"
    experiment = f"{given['experiment']}, " if "telescope" in given and "experiment" in given else ""
    hours = f"{given['retained_hours']:,.0f} retained hours, " if given.get("retained_hours") is not None else ""
    cosmology = f" ({given['cosmology']})" if "cosmology" in given else ""
    return (
        f"RFIsher channel table: one {given.get('backend', 'RadioFisher')} forecast per {channel}, {power}, "
        f"{experiment}{hours}D_V{cosmology}"
    )


def summary(table, out: Path) -> Path:
    exposure = _exposure(table["inputs"].get("retained_hours"))
    rows = sorted(table["channels"], key=lambda r: r["channel"])
    ch = np.array([r["channel"] for r in rows])
    z = np.array([r["z_center"] for r in rows])
    with plt.rc_context(STYLE):
        fig, axes = plt.subplots(1, 3, figsize=(17, 5), constrained_layout=True)
        ax = axes[0]
        bounded = [r for r in rows if r["a_tol"] is not None]  # a zero response has no tolerance to draw
        ax.plot([r["channel"] for r in bounded], [r["a_tol"] for r in bounded], "o", color=LINE, ms=8)
        ax.set(
            yscale="log",
            xlabel="channel",
            ylabel=f"power tolerance ({_units(rows[0])})",
            xticks=ch[::2],
            title="(a) Tolerated residual strength per channel",
        )
        if len(bounded) < len(rows):
            ax.text(
                0.02,
                0.96,
                "unbounded (zero response): " + ", ".join(str(r["channel"]) for r in rows if r["a_tol"] is None),
                transform=ax.transAxes,
                fontsize=9,
            )
        ax = axes[1]
        # the physical distance shift per unit power: delta ln D_V / sigma = -a response_dv
        ax.plot(z, [-r["response_dv"] for r in rows], "o-", color=LINE, lw=1.6, ms=5)
        ax.axhline(0, color=MUTED, lw=1)
        ax.set(
            xlabel="redshift z", ylabel=f"shift of D_V ÷ σ per {_units(rows[0])}", title="(b) Response of D_V (signed)"
        )
        ax = axes[2]
        ax.plot(z, [100 * r["sigma_dv"] for r in rows], "o-", color=LINE, lw=1.6, ms=5)
        ax.set(
            xlabel="redshift z",
            ylabel=f"clean σ(D_V)/D_V{', ' + exposure if exposure else ''} (%)",
            title="(c) Clean uncertainty of D_V",
        )
        for ax in axes:
            _tidy(ax)
        fig.suptitle(summary_title(table), x=0.01, ha="left", fontsize=13, fontweight="bold")
        path = out / "summary.png"
        fig.savefig(path, dpi=110)
        plt.close(fig)
    return path


def draw_all(table, out, channels=None) -> list[Path]:
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    paths = [summary(table, out)]
    for row in table["channels"]:
        if channels is None or row["channel"] in channels:
            paths.append(plate(row, out, table["inputs"].get("retained_hours")))
    return paths


def overview_figure(ref: dict, out) -> Path:
    """The CHIME Overview forecast as published (15 bins) and with 6 MHz bins over the DTV range."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    panels = (
        ("(a) As in the Overview: 15 bins", ref["overview_bins"], (0.75, 2.55)),
        ("(b) 6 MHz bins over the DTV range (channels 14 to 37)", ref["channels"], (1.30, 2.03)),
    )
    with plt.rc_context(STYLE):
        fig, axes = plt.subplots(1, 2, figsize=(15, 5.4), sharey=True, constrained_layout=True)
        for ax, (title, fc, xlim) in zip(axes, panels, strict=True):
            zc = [b["z_center"] for b in fc["bins"]]
            ax.errorbar(zc, np.ones(len(zc)), yerr=fc["sigma_dv"], fmt="none", capsize=3, color=LINE, lw=1.6)
            ax.set(xlim=xlim, ylim=(0.982, 1.018), xlabel="redshift z", title=title)
            top = ax.secondary_xaxis(
                "top",
                functions=(
                    lambda z: NU21_MHZ / np.maximum(1 + np.asarray(z, float), 1e-9),
                    lambda nu: NU21_MHZ / np.maximum(np.asarray(nu, float), 1e-9) - 1,
                ),
            )
            top.set_xlabel("frequency (MHz)")
            top.tick_params(colors=MUTED)
            _tidy(ax)
        axes[0].set_ylabel("D_V / D_V(fiducial)")
        label = COSMOLOGY_LABELS.get(ref["cosmology"], ref["cosmology"])
        fig.suptitle(
            f"CHIME Overview forecast, one clean year ({label}, CHIME, {telescopes.RETAINED_HOURS:,.0f} h)",
            x=0.01,
            ha="left",
            fontsize=13,
            fontweight="bold",
        )
        path = out / "overview_reference.png"
        fig.savefig(path, dpi=110)
        plt.close(fig)
    return path
