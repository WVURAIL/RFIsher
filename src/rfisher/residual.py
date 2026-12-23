"""Additive residual power in the same covariance units (mK^2) as C_S: how an interferer enters the forecast.

An interferer is described in frequency, by its spectrum across the band and by
whether it is coherent or noise-like across frequency (not in time); spectrum()
transforms it to k_par along the line of sight. The named interferers are the
files of rfi/. The default template, flat (unit_power), belongs to none of them:
it is one at every forecast mode, the ideal example, and also what any spectrum
gives when it is noise-like across frequency. Flat and the templates of
spectrum() have unit mean over the supported modes (normalization below), so
a = power_scale * x**2 converts a shelf ratio x to the amplitude for each and
their tolerances compare directly.

A template's amplitude is a power, not a voltage, a power-to-noise ratio, or an
integrated total over grid nodes. Quadrature weights supply the integration
measure; refining the grid must not renormalize the residual. The modeled
first-order bias scales linearly with the supplied power.

A template is a function f(k, mu, cn, cs). One that depends on the channel
carries a function ``bind(cosmo, expt, k_range)`` that returns the template of
that prepared channel; forecast.prepare calls it.
"""

import numpy as np
import scipy.interpolate

MODEL = "flat-additive-power-v1"
UNITS = "mK^2"


def unit_power(k, mu, cn, cs):
    """Unit additive covariance, independent of noise and quadrature density."""
    return np.ones(np.broadcast_shapes(np.shape(k), np.shape(mu), np.shape(cn), np.shape(cs)))


def _support(cosmo, expt, k_range=None):
    """The supported modes: the foreground cut kfg, the nonlinear scale knl (capped at k_range's kmax) and the
    transverse segments [lo, hi] of k_perp that a baseline samples, below sqrt(knl^2 - kfg^2). A dish's
    autocorrelation samples every k_perp (radiofisher.AUTOCORRELATION_MODES), so there the one segment is
    [0, sqrt(knl^2 - kfg^2)]."""
    from .science.bao import radiofisher as rf

    autocorrelation = expt.get("mode") in rf.AUTOCORRELATION_MODES
    if not autocorrelation:
        density = expt["n(x)"]
        knots, values = np.asarray(density.x), np.asarray(density.y)
        if np.any(values < 0) or not np.isfinite(values).all():
            raise ValueError("baseline density must be finite and nonnegative")
    kfg, knl = rf.mode_limits(cosmo, expt)
    if k_range is not None:
        kmin, kmax = k_range
        if kmin > kfg:
            raise ValueError("normalization needs the integration range to start below the foreground cut")
        knl = min(knl, kmax)
    if not 0 <= kfg < knl:
        raise ValueError("normalization requires positive supported mode volume")
    if autocorrelation:
        return kfg, knl, np.array([0.0]), np.array([np.sqrt(knl**2 - kfg**2)])
    nu = expt["nu_line"] / (1 + cosmo["z"])
    # The baseline table is piecewise linear and has no physical support
    # outside its knots. Its tiny extrapolation sentinel is not a baseline.
    transverse = np.minimum(2 * np.pi * nu * knots / cosmo["r"], np.sqrt(knl**2 - kfg**2))
    left, right = transverse[:-1], transverse[1:]
    supported = ((values[:-1] > 0) | (values[1:] > 0)) & (right > left)
    return kfg, knl, left[supported], right[supported]


AMPLITUDE_ORDER = 32  # Gauss-Legendre nodes per piece of the k_par integrals of unit_mean_amplitude
SPECTRUM_ORDER = 8  # Gauss-Legendre nodes per piece of the frequency integral of a coherent spectrum
SPECTRUM_PHASE = np.pi / 8  # the largest phase k_par * (comoving length) across one piece of that integral
FUNCTION_TOLERANCE = 1e-6  # of the power at k_par = 0, between the two node sets of a function
TABLE_POINTS = 256  # points of the k_par table per period 2 pi / depth (cubic interpolation between them)


def _transverse_measure(k_par, knl, lo, hi):
    """The integral of k_perp dk_perp over the supported segments below sqrt(knl^2 - k_par^2), at each k_par."""
    top = np.sqrt(np.maximum(knl**2 - np.asarray(k_par)[:, None] ** 2, 0.0))
    upper = np.clip(top, lo, hi)
    return ((upper**2 - lo**2) / 2).sum(axis=1)


def unit_mean_amplitude(cosmo, expt, power, depth: float, k_range=None) -> float:
    """A such that A * power(k_par) has unit mean over the supported modes of ``normalization``.

    The mean is over the volume of (k_par, k_perp) with kfg <= k_par, k <= knl and k_perp on a sampled baseline
    segment (on a dish, from the cut at one diameter); the template does not depend on k_perp. Both integrals
    are taken in k_par of the shape times the transverse measure, piecewise Gauss-Legendre between the measure's
    kinks, in pieces no longer than a quarter of the period 2 pi / ``depth``.
    """
    kfg, knl, lo, hi = _support(cosmo, expt, k_range)
    kinks = np.sqrt(np.clip(knl**2 - np.r_[lo, hi] ** 2, 0.0, None))
    edges = np.unique(np.r_[kfg, knl, kinks[(kinks > kfg) & (kinks < knl)]])
    pieces = np.maximum(np.ceil(np.diff(edges) * depth / (np.pi / 2)), 1).astype(int)
    edges = np.concatenate(
        [np.linspace(a, b, n + 1)[:-1] for a, b, n in zip(edges[:-1], edges[1:], pieces, strict=True)] + [[knl]]
    )
    x, w = np.polynomial.legendre.leggauss(AMPLITUDE_ORDER)
    half = np.diff(edges)[:, None] / 2
    k_par = ((edges[:-1, None] + edges[1:, None]) / 2 + half * x).ravel()
    weights = (half * w).ravel() * _transverse_measure(k_par, knl, lo, hi)
    total, shaped = weights.sum(), (weights * power(k_par)).sum()
    if not total > 0 or not shaped > 0:
        raise ValueError("the template needs positive supported mode volume and power")
    return float(total / shaped)


def _check_table(nu, level) -> tuple[np.ndarray, np.ndarray]:
    nu, level = (np.asarray(a, dtype=float) for a in (nu, level))
    if nu.ndim != 1 or nu.shape != level.shape or nu.size < 2:
        raise ValueError("a spectrum table has two columns, offset [MHz] and level, and two rows or more")
    if not (np.isfinite(nu).all() and np.isfinite(level).all()) or np.any(np.diff(nu) <= 0) or np.any(level < 0):
        raise ValueError("a spectrum table needs strictly increasing finite offsets and finite nonnegative levels")
    return nu, level


def read_spectrum(path) -> tuple[np.ndarray, np.ndarray]:
    """A spectrum file: two columns, the frequency offset from the band center [MHz] and the relative level."""
    table = np.loadtxt(path, ndmin=2)
    if table.shape[1] != 2:
        raise ValueError(f"{path}: a spectrum file has two columns, offset [MHz] and level")
    return _check_table(table[:, 0], table[:, 1])


def _spectrum_nodes(spectrum, span, scale: float, k_max: float, refine: int = 1):
    """Gauss-Legendre nodes of the band, the offsets span = (low, high) [MHz], in comoving distance [Mpc], and
    their weights times S.

    A table (offsets, levels) is interpolated linearly between its rows, whose offsets are piece edges, so the
    integral of each linear piece is kept. ``refine`` splits every piece into that many.
    """
    low, high = span
    if callable(spectrum):
        knots = np.array([low, high])
    else:
        nu, level = spectrum
        slack = 1e-9 * (high - low)
        if nu[0] > low + slack or nu[-1] < high - slack:
            raise ValueError(f"the spectrum covers {nu[0]:g} to {nu[-1]:g} MHz, not the band, {low:g} to {high:g}")
        knots = np.r_[low, nu[(nu > low) & (nu < high)], high]
        # the sampled spectrum resolves k_par up to pi over its comoving spacing
        if np.diff(knots).max() * scale * k_max > np.pi:
            raise ValueError(
                f"the spectrum's spacing, up to {np.diff(knots).max():g} MHz, is too coarse for k_par up to "
                f"{k_max:g} Mpc^-1 (it must be below {np.pi / (scale * k_max):.3g} MHz)"
            )
    pieces = refine * np.maximum(np.ceil(np.diff(knots) * scale * k_max / SPECTRUM_PHASE), 1).astype(int)
    edges = np.concatenate(
        [np.linspace(a, b, n + 1)[:-1] for a, b, n in zip(knots[:-1], knots[1:], pieces, strict=True)] + [[high]]
    )
    x, w = np.polynomial.legendre.leggauss(SPECTRUM_ORDER)
    h = np.diff(edges)[:, None] / 2
    offsets = ((edges[:-1, None] + edges[1:, None]) / 2 + h * x).ravel()
    levels = spectrum(offsets) if callable(spectrum) else np.interp(offsets, nu, level)
    levels = np.broadcast_to(np.asarray(levels, dtype=float), offsets.shape)
    if not np.isfinite(levels).all() or np.any(levels < 0):
        raise ValueError("the spectrum must be finite and nonnegative across the band")
    return scale * offsets, (h * w).ravel() * levels


def _transform_power(spectrum, span, scale, k_table, refine=1):
    chi, weighted = _spectrum_nodes(spectrum, span, scale, k_table[-1], refine)
    return np.abs(np.exp(1j * np.outer(k_table, chi)) @ weighted) ** 2


def coherent_power(spectrum, width: float, scale: float, k_max: float, span=None):
    """|integral of S(nu) exp(i k_par chi(nu)) dnu|^2 over the band relative to its value at k_par = 0, as a cubic
    interpolant in k_par on [0, k_max].

    chi = scale * nu is the comoving distance along the line of sight [Mpc] at the frequency offset nu [MHz] from
    the band center, with scale = r_nu / nu_line constant across the band. The band is the offsets -width/2 to
    width/2, or ``span`` = (low, high) where only that part of the spectrum is transformed (the piece of a
    channel inside a survey bin; where the piece lies only turns the phase, which the power does not keep). The
    transform is a quadrature over the band evaluated at any k_par (not a DFT, which would repeat in k_par),
    tabulated at TABLE_POINTS per period 2 pi / depth, depth = scale * (high - low). A spectrum given as a
    function is also transformed on pieces half as long, and refused if the two differ by more than
    FUNCTION_TOLERANCE of the power at k_par = 0: a function must be smooth on the scale of the nodes
    (SPECTRUM_PHASE / (scale * k_max) per piece, 0.047 MHz on CHIME's channel 29), and a narrower feature, such as
    a line, goes in as a table.
    """
    span = (-width / 2, width / 2) if span is None else tuple(map(float, span))
    if not span[0] < span[1]:
        raise ValueError("the band of a spectrum runs from a lower to a higher offset")
    depth = scale * (span[1] - span[0])
    n = max(int(np.ceil(k_max * depth / (2 * np.pi) * TABLE_POINTS)) + 1, 2 * TABLE_POINTS)
    k_table = np.linspace(0.0, k_max, n)
    power = _transform_power(spectrum, span, scale, k_table)
    if not power[0] > 0:
        raise ValueError("the spectrum has no power across the band")
    if callable(spectrum):
        change = np.abs(_transform_power(spectrum, span, scale, k_table, refine=2) - power).max() / power[0]
        if change > FUNCTION_TOLERANCE:
            raise ValueError(
                f"the spectrum function is not resolved by the quadrature (halving its pieces moves the power by "
                f"{change:.1e} of its value at k_par = 0): give a narrow feature, such as a line, as a table"
            )
    # relative to k_par = 0, so that a constant spectrum gives sinc^2 itself
    return scipy.interpolate.CubicSpline(k_table, power / power[0], extrapolate=False)


def spectrum(spec, *, coherent: bool, model: str | None = None):
    """The template of a residual described in frequency across the band.

    ``spec`` is the residual's brightness against frequency, a function of the offset from the band center [MHz],
    a two-column file (offset [MHz], relative level) or a tuple (offsets, levels) of the same. Only its shape
    counts, as the template is normalized to unit mean over the supported modes. A table is interpolated linearly
    between its rows; a function must be smooth on the scale of the quadrature nodes (coherent_power), and a narrow
    feature goes in as a table.

    The forecast needs the shape in k_par, and the spectrum alone does not fix it: ``coherent`` says how the
    residual behaves across frequency. This is not about time. How steady the residual is in time decides how much
    of it survives averaging, which is its amplitude; the shape in k_par comes from the frequency axis alone. The
    general rule transforms the frequency-frequency covariance C(nu, nu') on both sides,
    P(k_par) = integral of C(nu, nu') exp(i k_par (chi - chi')) dnu dnu', with two limits:

        coherent across frequency    one smooth complex amplitude that follows S (C = s(nu) s(nu')*): a
                                     visibility is linear in the interferer's power, so P is |transform of S|^2
                                     along k_par (no square root of S anywhere)
        noise-like across frequency  independent from one frequency to the next (C diagonal): P is flat in k_par
                                     for any S, the flat template

    The spectrum says nothing about k_perp: the template is uniform there.
    """
    if isinstance(spec, tuple):
        name, spec = "table", _check_table(*spec)
    elif not callable(spec):
        name, spec = str(spec), read_spectrum(spec)
    else:
        name = f"{getattr(spec, '__module__', '')}:{getattr(spec, '__qualname__', '')}"
    if not coherent:
        return unit_power
    label = model or f"coherent-spectrum-v1:{name}"
    return CoherentSpectrum(spec, label)


class CoherentSpectrum:
    """A coherent spectrum before it is bound to a channel: its model name, unit_mean, bind() and piece(). A class
    rather than a closure so that a table with several workers can send it to them."""

    unit_mean = True

    def __init__(self, spec, model: str, span=None):
        self.spec, self.model, self.span = spec, model, span

    def __call__(self, k, mu, cn, cs):
        raise TypeError("a coherent spectrum depends on the channel: use it through forecast.prepare (its bind)")

    def bind(self, cosmo, expt, k_range=None):
        return _bind_coherent(self.spec, self.model, cosmo, expt, k_range, self.span)

    def piece(self, low: float, high: float):
        """The spectrum between the offsets low and high [MHz] from its channel's center, for a band that is not
        the channel: bound to a survey bin, it is the channel's part inside the bin, with unit mean over the
        bin's modes (shared.py). The piece gives the bin its shape only: its share of the channel's power goes by
        its bandwidth, not by the spectrum's level across it. Bound without it, a spectrum takes the width of
        whatever band it is bound to."""
        return CoherentSpectrum(self.spec, self.model, (float(low), float(high)))


def _bind_coherent(spec, label, cosmo, expt, k_range=None, span=None):
    """The template of a coherent spectrum on one prepared channel, or on the part ``span`` of its channel
    (CoherentSpectrum.piece)."""
    k_max = 1.0 if k_range is None else float(k_range[1])
    scale = cosmo["rnu"] / expt["nu_line"]
    width = float(expt["dnutot"]) if span is None else float(span[1] - span[0])
    power = coherent_power(spec, width, scale, k_max, span)
    amplitude = unit_mean_amplitude(cosmo, expt, power, scale * width, k_range)

    def channel_template(k, mu, cn, cs):
        shape = np.broadcast_shapes(np.shape(k), np.shape(mu), np.shape(cn), np.shape(cs))
        return np.broadcast_to(amplitude * power(np.asarray(k) * np.asarray(mu)), shape)

    channel_template.model = label
    channel_template.depth_mpc, channel_template.amplitude = scale * width, amplitude
    return channel_template


def level(nu):
    """The same level at every frequency. Coherent, it is a top-hat of depth r_nu * width / nu_line along the line of
    sight, whose power is sinc^2(k_par * depth / 2)."""
    return np.ones_like(np.asarray(nu, dtype=float))


def unit_mean(template) -> bool:
    """True for flat and the templates of spectrum(), which have unit mean over the supported modes."""
    return template is unit_power or getattr(template, "unit_mean", False) is True


def template_name(template) -> str:
    """The model name a table records for this template.

    A template that carries parameters names itself and them in a string attribute ``model``. Otherwise
    the name is "module:function", which names one template only for a module-level function: a lambda,
    a nested function or a functools.partial without ``model`` is refused. The flat template's name, MODEL, is its
    alone: another template that carries it is refused, or a table would record that template as flat.
    """
    if template is unit_power:
        return MODEL
    model = getattr(template, "model", None)
    if model == MODEL:
        raise ValueError(f"{MODEL!r} names the flat template (residual.unit_power) alone: give this template another")
    if isinstance(model, str) and model:
        return model
    module, name = getattr(template, "__module__", None), getattr(template, "__qualname__", None)
    if not module or not name or "<" in name:
        raise ValueError(
            f"cannot name the template {template!r}: give it a string attribute 'model' or use a module-level function"
        )
    return f"{module}:{name}"


NORMALIZATION = "flat-temperature-variance-v1"


def normalization(cosmo, expt, k_range=None):
    """Set a=(Tsys*x)^2/M using the analytic volume of supported modes.

    x is the retained shelf-to-background power ratio. Assigning Tsys*x to
    temperature and its squared amplitude to the supported modes defines
    the simple model; it is not an empirical sky calibration.

    The supported modes have k_par above the foreground cut kfg and k below
    the nonlinear scale knl. k_range, the forecast's integration range
    (kmin, kmax), caps knl at kmax; kmin must not exceed kfg.
    """
    from .science.bao import radiofisher as rf

    kfg, knl, lo, hi = _support(cosmo, expt, k_range)
    integral = np.sum(((knl**2 - lo**2) ** 1.5 - (knl**2 - hi**2) ** 1.5) / 3 - kfg * (hi**2 - lo**2) / 2)
    volume = cosmo["r"] ** 2 * cosmo["rnu"] * integral / (2 * np.pi**2)
    temperature = float(rf.system_temperature(cosmo["z"], expt))
    if not np.isfinite(volume) or volume <= 0:
        raise ValueError("normalization requires positive supported mode volume")
    if not np.isfinite(temperature) or temperature <= 0:
        raise ValueError("normalization requires positive system temperature")
    return {
        "model": NORMALIZATION,
        "mode_volume": float(volume),
        "temperature_mK": temperature,
        "power_scale": float(temperature**2 / volume),
        "relation": "a = power_scale * x**2",
    }


def check_coupling(coupling) -> float:
    """The coupling f_c, refused unless 0 < f_c <= 1."""
    if isinstance(coupling, bool) or not isinstance(coupling, (int, float)) or not 0 < coupling <= 1:
        raise ValueError(f"the coupling must be a number with 0 < f_c <= 1, not {coupling!r}")
    return coupling


def shelf_level(power: float, power_scale: float, coupling: float = 1.0) -> float:
    """The shelf level x of a residual power (mK^2): a = coupling * power_scale * x**2, so x = sqrt(a / power_scale)
    / sqrt(coupling).

    power_scale is beta_c = T_sys^2 / M_c (normalization). The coupling f_c is the fraction of the interferer's power
    T_int^2 = (T_sys x)^2 that reaches the map; at full coupling (1) x is the shelf limit of the power, and at a
    smaller coupling every level rises by 1 / sqrt(f_c).
    """
    check_coupling(coupling)
    if not np.isfinite(power) or power < 0 or not np.isfinite(power_scale) or power_scale <= 0:
        raise ValueError("a shelf level needs a finite, nonnegative power and a finite, positive power_scale")
    return float(np.sqrt(power / power_scale) / np.sqrt(coupling))


def decibels(x: float) -> float:
    """A level ratio x in dB, 10 log10(x): x is a ratio of power spectral densities."""
    return float(10 * np.log10(x))
