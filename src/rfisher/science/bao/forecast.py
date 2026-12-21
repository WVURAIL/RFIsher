"""The science side of the study: a backend turns a channel and a residual into a Fisher matrix.

BACKENDS registers the backends; results.py describes what a backend takes
and returns (the seam), and tolerance.tolerance(F, names, prior) turns the
matrix into the residual limit of the channel (a_tol: one clean sigma of D_V).

The BAO Fisher forecast of RadioFisher (rfisher.science.bao.radiofisher, under its own
licence) is the one backend, radiofisher() below. RadioFisher owns the BAO
derivative and the covariance integrands; this module selects the study
inputs, attaches the residual template, by default a flat unit power, and
integrates with a segmented Gauss-Legendre rule. A template is a function
f(k, mu, cn, cs) that returns the residual power in mK^2 at each mode.

The quadrature splits k at every edge of the integrand (the BAO template's
knots and the shifted knots of its central difference, the power spectrum's
knots, the baseline-density knots, the foreground and nonlinear cuts) and mu
at the baseline and foreground crossings, and applies a Gauss-Legendre rule
of RADIAL_ORDER x ANGULAR_ORDER nodes inside each segment. Positive-mu
intervals are reflected with a factor of two, which requires an integrand
even in mu.

The template is evaluated at 0 <= mu <= 1 only, and the quadrature doubles
that half domain: a template stands for f(k, |mu|), even in mu. A term odd
in mu cannot be expressed.

A template with a sharp edge in k or mu declares it, as the attributes
k_breaks (Mpc^-1) and mu_breaks (0 to 1) of the function. The quadrature
then puts a segment boundary there; without one, a feature narrower than
the node spacing can fall between every node and get no weight at all.
"""

import inspect
import itertools
import os
from collections.abc import Callable, Iterable, Iterator

import numpy as np
from numpy.polynomial.legendre import leggauss
from numpy.typing import ArrayLike

from ... import cosmologies, residual, telescopes
from ...bands import Band, RedshiftBin
from . import radiofisher as rf
from .results import Backend, BackendResult

RADIAL_ORDER = 8
ANGULAR_ORDER = 16
# fmt: off
STEP = 1e-7             # central-difference step for the BAO template [Mpc^-1]
K_RANGE = (1e-7, 1.0)   # integration range in k [Mpc^-1]
# fmt: on


def check_band(band: Band | RedshiftBin, expt: dict) -> None:
    """Refuse a band outside the telescope's frequency range (survey_numax - survey_dnutot to survey_numax)."""
    if "survey_numax" not in expt or "survey_dnutot" not in expt:
        return
    high = float(expt["survey_numax"])
    low = high - float(expt["survey_dnutot"])
    slack = 1e-9 * high
    if band.low_mhz < low - slack or band.high_mhz > high + slack:
        raise ValueError(
            f"{band.label} ({band.low_mhz:g} to {band.high_mhz:g} MHz) is outside the "
            f"telescope's band, {low:g} to {high:g} MHz"
        )


def _breaks(template, name: str, upper: float) -> np.ndarray:
    """The template's declared breakpoints, sorted, inside (0, upper)."""
    values = np.asarray(getattr(template, name, ()), dtype=float).ravel()
    if not np.isfinite(values).all() or np.any(values < 0) or np.any(values > upper):
        raise ValueError(f"the template's {name} must be finite and within [0, {upper:g}]")
    return np.unique(values[(values > 0) & (values < upper)])


def prepare(band: Band | RedshiftBin, cosmo=None, expt=None, fns=None, template=residual.unit_power) -> dict:
    """Prepare this band with the direct BAO derivative and a residual template.

    ``cosmo`` and ``expt`` default to the default cosmology and telescope. ``template=None`` prepares the clean
    forecast: no residual, so no '_Pres' row or column.
    """
    if template is not None and not callable(template):
        raise TypeError("the residual template must be a function f(k, mu, cn, cs), or None for no residual")
    cosmo = cosmologies.cosmology() if cosmo is None else cosmo
    expt = telescopes.experiment() if expt is None else expt
    check_band(band, expt)
    fns = cosmologies.background(cosmo) if fns is None else fns
    c, e, Vfac = rf.prepare_bin(band.z_min, band.z_max, cosmo, expt, fns, K_RANGE[1], bao_step=STEP)
    if template is not None:
        # a template that depends on the channel is bound to it here (residual.CoherentSpectrum)
        template = template.bind(c, e, K_RANGE) if hasattr(template, "bind") else template
        e["P_res"] = template
    return {
        "cosmo": c,
        "expt": e,
        "Vfac": Vfac,
        "band": band,
        "knots": np.asarray(e["n(x)"].x) if "n(x)" in e else np.empty(0),  # none in single-dish mode
        "k_breaks": _breaks(template, "k_breaks", K_RANGE[1]),
        "mu_breaks": _breaks(template, "mu_breaks", 1.0),
    }


def radial_edges(p: dict, *, kmin: float = K_RANGE[0], kmax: float = K_RANGE[1], bao_step: float = STEP) -> np.ndarray:
    """Breakpoints in k [Mpc^-1] of a prepared channel ``p``: BAO, power-spectrum, baseline and mode-cut edges,
    and the template's k_breaks.

    These edges match the directly evaluated BAO derivative of step ``bao_step``, including its shifted knots and
    0.03 Mpc^-1 cutoff.
    """
    if not np.isfinite([kmin, kmax, bao_step]).all() or not 0 <= kmin < kmax or bao_step <= 0:
        raise ValueError("invalid quadrature range or BAO derivative step")
    cosmo, expt = p["cosmo"], p["expt"]
    kfg, knl = rf.mode_limits(cosmo, expt)
    nu = expt["nu_line"] / (1 + cosmo["z"])
    template = np.asarray(cosmo["fbao"].x)
    pk = np.asarray(cosmo["pk_nobao"].x)
    h = bao_step / 2
    active = template[(template + h >= 0.03) & (template - h <= kmax)]
    baseline = 2 * np.pi * nu * np.asarray(p["knots"]) / cosmo["r"]
    parts = [
        np.array([kmin, 0.03, kmax, knl, kfg]),
        template,
        pk,
        active - h,
        active + h,
        baseline,
        np.sqrt(baseline**2 + kfg**2),
    ]
    edges = np.unique(np.concatenate(parts))
    edges = edges[(edges >= kmin) & (edges <= kmax)]
    extra = p.get("k_breaks", ())
    return np.unique(np.r_[edges, extra[(extra > kmin) & (extra <= kmax)]]) if len(extra) else edges


def angular_edges(k: float, p: dict) -> np.ndarray:
    """Positive-mu breakpoints at wavenumber k of a prepared channel ``p``: baseline-interpolation and foreground
    crossings, and the template's mu_breaks."""
    if not np.isfinite(k) or k <= 0:
        raise ValueError("k must be finite and positive")
    cosmo, expt = p["cosmo"], p["expt"]
    kfg, _ = rf.mode_limits(cosmo, expt)
    nu = expt["nu_line"] / (1 + cosmo["z"])
    xratio = 2 * np.pi * nu * np.asarray(p["knots"]) / (cosmo["r"] * k)
    xratio = xratio[(xratio > 0) & (xratio < 1)]
    mu = np.sqrt(np.maximum(0, 1 - xratio * xratio))
    edge = kfg / k
    edges = np.unique(np.r_[0.0, 1.0, mu, edge if 0 < edge < 1 else []])
    extra = p.get("mu_breaks", ())
    return np.unique(np.r_[edges, extra]) if len(extra) else edges


def _edges(values, name, *, angular=False):
    values = np.asarray(values, dtype=float)
    if (
        values.ndim != 1
        or values.size < 2
        or not np.isfinite(values).all()
        or np.any(np.diff(values) <= 0)
        or values[0] < 0
        or (angular and values[-1] > 1)
    ):
        raise ValueError(
            f"{name} must be finite, nonnegative, strictly increasing edges" + (" within [0, 1]" if angular else "")
        )
    return values


def _order(value, name):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)) or value < 1:
        raise ValueError(f"{name} must be a positive integer")
    return int(value)


def segments(
    radial_edges: ArrayLike, angular_edges: Callable[[float], ArrayLike], radial_order: int = 8, angular_order: int = 16
) -> Iterator[tuple[np.ndarray, np.ndarray, np.ndarray]]:
    """Yield paired k, mu and weights 2 k² dk dmu, one radial segment at a time.

    angular_edges(k) supplies the positive-mu boundaries at each k. Partial
    intervals within [0, 1] are allowed. The factor two assumes an equal
    contribution from their negative-mu reflections.
    """
    edges = _edges(radial_edges, "radial_edges")
    qk, wk = leggauss(_order(radial_order, "radial_order"))
    qu, wu = leggauss(_order(angular_order, "angular_order"))
    for left, right in itertools.pairwise(edges):
        nodes, angles, weights = [], [], []
        for k, kw in zip((left + right) / 2 + (right - left) * 0.5 * qk, (right - left) * 0.5 * wk, strict=True):
            angular = _edges(angular_edges(k), "angular_edges", angular=True)
            width = np.diff(angular)
            midpoint = (angular[:-1] + angular[1:]) / 2
            mu = (midpoint[:, None] + width[:, None] * 0.5 * qu).ravel()
            angular_weight = (width[:, None] * 0.5 * wu).ravel()
            nodes.append(np.full(mu.size, k))
            angles.append(mu)
            weights.append(2 * k * k * kw * angular_weight)
        yield np.concatenate(nodes), np.concatenate(angles), np.concatenate(weights)


def quadrature_segments(p: dict, radial_order: int, angular_order: int, *, edges=None):
    """The quadrature nodes and weights of a prepared channel (segments), on radial_edges(p) unless ``edges``."""
    return segments(
        radial_edges(p) if edges is None else edges, lambda k: angular_edges(k, p), radial_order, angular_order
    )


def integrate_segments(
    segments: Iterable[tuple[ArrayLike, ArrayLike, ArrayLike]], cosmo: dict, expt: dict, volume_factor: float
) -> tuple[np.ndarray, list[str]]:
    """Integrate shared parameter and residual rows over paired node batches.

    Weights contain the k-space measure and any symmetry factor. Apply the
    volume factor once after summing segments in their supplied order.
    Nodes need real, finite k > 0 and |mu| <= 1, and nonnegative weights; the
    integrands and the summed matrix must be real and finite.
    """
    if not np.isfinite(volume_factor) or volume_factor <= 0:
        raise ValueError("volume_factor must be finite and positive")
    total, names = None, None
    for k, mu, weight in segments:
        k, mu, weight = (np.asarray(v) for v in (k, mu, weight))
        if (
            k.ndim != 1
            or mu.shape != k.shape
            or weight.shape != k.shape
            or k.size == 0
            or any(np.iscomplexobj(v) for v in (k, mu, weight))
            or not all(np.isfinite(v).all() for v in (k, mu, weight))
            or np.any(k <= 0)
            or np.any(np.abs(mu) > 1)
            or np.any(weight < 0)
        ):
            raise ValueError("segments require finite paired k > 0, mu and nonnegative weights")
        deriv, current_names = rf.fisher_integrands(k, mu, cosmo, expt, paired=True)
        current_names = list(current_names)
        if names is not None and current_names != names:
            raise ValueError("parameter names changed between quadrature segments")
        names = current_names
        derivatives = np.asarray(deriv)
        if derivatives.shape != (len(names), k.size) or np.iscomplexobj(derivatives):
            raise ValueError("each integrand row must be real and match the quadrature nodes")
        segment = (derivatives * weight) @ derivatives.T
        total = segment if total is None else total + segment
    if total is None:
        raise ValueError("at least one quadrature segment is required")
    if not np.isfinite(total).all():
        raise ValueError("the integrated matrix is not finite")
    return volume_factor * total, names


def integrate(p: dict, radial_order: int = RADIAL_ORDER, angular_order: int = ANGULAR_ORDER):
    """The Fisher matrix and names of a prepared channel on the segmented quadrature."""
    return integrate_segments(quadrature_segments(p, radial_order, angular_order), p["cosmo"], p["expt"], p["Vfac"])


def channel_fisher(band: Band | RedshiftBin, **kwargs):
    """Fisher matrix (with the '_Pres' bias row unless template=None) and parameter names for one band, and the
    prepared band; the keywords are those of prepare and integrate."""
    orders = {key: kwargs.pop(key) for key in ("radial_order", "angular_order") if key in kwargs}
    p = prepare(band, **kwargs)
    F, names = integrate(p, **orders)
    return F, names, p


def prepare_named(
    band: Band | RedshiftBin,
    *,
    telescope: str | os.PathLike | telescopes.Telescope = telescopes.DEFAULT_TELESCOPE,
    cosmology: str | os.PathLike | cosmologies.Cosmology = cosmologies.DEFAULT_COSMOLOGY,
    baselines: str | None = None,
    template=residual.unit_power,
) -> dict:
    """Prepare one band with three choices: the telescope (and its baselines), the cosmology and the interferer, a
    residual template or None for the clean forecast.

    The telescope is a name in telescopes.TELESCOPES, the path of a telescope file or a telescopes.Telescope; the
    cosmology a name in cosmologies.COSMOLOGIES, the path of a cosmology file or a cosmologies.Cosmology.
    """
    return prepare(
        band,
        cosmo=cosmologies.cosmology(cosmology),
        expt=telescopes.experiment(baselines=baselines, telescope=telescope),
        template=template,
    )


def chosen(options: dict) -> dict:
    """forecast.prepare's keywords from a study's options: ``telescope`` (with ``baselines``) becomes expt and
    ``cosmology`` becomes cosmo, as prepare_named takes them; None is the default, and the other options are kept.

    A telescope and an expt, or a cosmology and a cosmo, are refused together.
    """
    options = dict(options)
    telescope, baselines, cosmology = (options.pop(key, None) for key in ("telescope", "baselines", "cosmology"))
    if telescope is not None or baselines is not None:
        if "expt" in options:
            raise ValueError("give a telescope or an expt, not both")
        telescope = telescopes.DEFAULT_TELESCOPE if telescope is None else telescope
        options["expt"] = telescopes.experiment(baselines=baselines, telescope=telescope)
    if cosmology is not None:
        if "cosmo" in options:
            raise ValueError("give a cosmology or a cosmo, not both")
        options["cosmo"] = cosmologies.cosmology(cosmology)
    return options


def band_fisher(
    band: Band | RedshiftBin, *, radial_order: int = RADIAL_ORDER, angular_order: int = ANGULAR_ORDER, **choices
):
    """The forecast of one band with the choices of prepare_named: (F, names, prepared band) as channel_fisher.

    The channel table (radiofisher() below) and the CHIME Overview reproduction (overview.py) both call it.
    """
    p = prepare_named(band, **choices)
    F, names = integrate(p, radial_order, angular_order)
    return F, names, p


def declaration(
    template=residual.unit_power, telescope: str | os.PathLike | telescopes.Telescope = telescopes.DEFAULT_TELESCOPE
) -> dict:
    """What a row of the RadioFisher backend is: its model, amplitude units, support and quadrature."""
    expt = telescopes.experiment(telescope=telescope)
    high = float(expt["survey_numax"])
    return {
        "model": "RadioFisher BAO Fisher forecast (radiofisher.prepare_bin, direct BAO derivative)",
        "power_units": residual.UNITS,
        "support": {
            "frequency_mhz": [high - float(expt["survey_dnutot"]), high],
            "k_mpc": list(K_RANGE),
            "mu": [0.0, 1.0],
            "template_symmetry": "even in mu: evaluated at |mu|, half domain doubled",
            "k_breaks": _breaks(template, "k_breaks", K_RANGE[1]).tolist(),
            "mu_breaks": _breaks(template, "mu_breaks", 1.0).tolist(),
        },
        "quadrature": {"radial_order": RADIAL_ORDER, "angular_order": ANGULAR_ORDER, "bao_derivative_step": STEP},
    }


def normalization(p: dict, template=residual.unit_power) -> dict | None:
    """The temperature normalization of a prepared band (residual.normalization), or None for a template without
    unit mean over the supported modes."""
    return residual.normalization(p["cosmo"], p["expt"], K_RANGE) if residual.unit_mean(template) else None


def radiofisher(
    band: Band,
    template=residual.unit_power,
    telescope: str | telescopes.Telescope = telescopes.DEFAULT_TELESCOPE,
    cosmology: str | cosmologies.Cosmology = cosmologies.DEFAULT_COSMOLOGY,
) -> BackendResult:
    """The RadioFisher backend: F, its names and the bin details a table row records (results.BackendResult).

    Another backend is a module-level function with the same signature and return (results.py).
    """
    F, names, p = band_fisher(band, telescope=telescope, cosmology=cosmology, template=template)
    return {
        "F": F,
        "names": names,
        "z_center": float(p["cosmo"]["z"]),
        "normalization": normalization(p, template),
        "declaration": declaration(template, telescope),
    }


BACKENDS: dict[str, Backend] = {"radiofisher": radiofisher}
DEFAULT_BACKEND = "radiofisher"


def is_default_cosmology(cosmology) -> bool:
    """Whether ``cosmology`` is the default's name, which a backend is not passed (results.py)."""
    return isinstance(cosmology, str) and cosmology == cosmologies.DEFAULT_COSMOLOGY


def call(backend, band, template, telescope, cosmology=cosmologies.DEFAULT_COSMOLOGY) -> BackendResult:
    """The result of a backend (a name in BACKENDS or a function) for one band; a cosmology other than the default
    goes to it as cosmology= (results.py)."""
    fisher = BACKENDS[backend] if isinstance(backend, str) else backend
    if is_default_cosmology(cosmology):
        return fisher(band, template, telescope)
    return fisher(band, template, telescope, cosmology=cosmology)


def check_backend_cosmology(backend, cosmology) -> None:
    """Refuse a cosmology other than the default for a backend that takes no cosmology keyword."""
    if is_default_cosmology(cosmology):
        return
    fisher = BACKENDS.get(backend) if isinstance(backend, str) else backend
    try:
        inspect.signature(fisher).bind(None, None, None, cosmology=None)
    except TypeError:
        raise ValueError(
            "the backend takes no cosmology keyword, so it forecasts in its own cosmology only (results.py)"
        ) from None
    except ValueError:  # a callable without a signature: it is left to the call
        pass
