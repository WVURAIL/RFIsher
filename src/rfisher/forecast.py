"""The science side of the study: a backend turns a channel and a residual into a Fisher matrix.

The seam is plain functions and plain data, with no framework:

    backend(band, template, telescope) -> {"F", "names", "z_center", "normalization", "declaration"}
        band       a bands.Band, the channel's frequency range
        template   the interferer: f(k, mu, cn, cs) -> residual power at each mode (residual.py)
        telescope  a name in inputs.TELESCOPES; inputs.experiment() gives its plain description (a dict)
        F, names   the Fisher matrix with a '_Pres' row and column, the residual's projection
    tolerance.tolerance(F, names, prior) -> the residual limit of the channel (a_tol: one clean sigma of D_V)

The BAO Fisher forecast of RadioFisher (the subpackage rfisher.radiofisher,
under its own licence) is the one backend, radiofisher() below. It owns the BAO
derivative, quadrature and covariance integrands; this module selects the
study inputs and attaches the residual template, by default a flat unit power.
A template is a function f(k, mu, cn, cs) that returns the residual power in
mK^2 at each mode.

The template is evaluated at 0 <= mu <= 1 only, and the quadrature doubles
that half domain: a template stands for f(k, |mu|), even in mu. A term odd
in mu cannot be expressed.

A template with a sharp edge in k or mu declares it, as the attributes
k_breaks (Mpc^-1) and mu_breaks (0 to 1) of the function. The quadrature
then puts a segment boundary there; without one, a feature narrower than
the node spacing can fall between every node and get no weight at all.
"""
import numpy as np

from . import inputs, residual
from .bands import Band
from .radiofisher import baofisher, quadrature

RADIAL_ORDER = 8
ANGULAR_ORDER = 16
STEP = 1e-7             # central-difference step for the BAO template [Mpc^-1]
K_RANGE = (1e-7, 1.0)   # integration range in k [Mpc^-1]


def check_band(band: Band, expt: dict) -> None:
    """Refuse a band outside the telescope's frequency range (survey_numax - survey_dnutot to survey_numax)."""
    if "survey_numax" not in expt or "survey_dnutot" not in expt:
        return
    high = float(expt["survey_numax"])
    low = high - float(expt["survey_dnutot"])
    slack = 1e-9 * high
    if band.low_mhz < low - slack or band.high_mhz > high + slack:
        raise ValueError(f"channel {band.channel} ({band.low_mhz:g} to {band.high_mhz:g} MHz) is outside the "
                         f"telescope's band, {low:g} to {high:g} MHz")


def _breaks(template, name: str, upper: float) -> np.ndarray:
    """The template's declared breakpoints, sorted, inside (0, upper)."""
    values = np.asarray(getattr(template, name, ()), dtype=float).ravel()
    if not np.isfinite(values).all() or np.any(values < 0) or np.any(values > upper):
        raise ValueError(f"the template's {name} must be finite and within [0, {upper:g}]")
    return np.unique(values[(values > 0) & (values < upper)])


def prepare(band: Band, cosmo=None, expt=None, fns=None, template=residual.unit_power) -> dict:
    """Prepare this channel with the direct BAO derivative and a residual template."""
    if not callable(template):
        raise TypeError("the residual template must be a function f(k, mu, cn, cs)")
    cosmo = inputs.cosmology() if cosmo is None else cosmo
    expt = inputs.experiment() if expt is None else expt
    check_band(band, expt)
    fns = inputs.background(cosmo) if fns is None else fns
    c, e, Vfac = baofisher.prepare_bin(band.z_min, band.z_max, cosmo, expt, fns, K_RANGE[1], bao_step=STEP)
    e["P_res"] = template
    return {"cosmo": c, "expt": e, "Vfac": Vfac, "band": band,
            "knots": np.genfromtxt(e["n(x)_file"])[:, 0],
            "k_breaks": _breaks(template, "k_breaks", K_RANGE[1]),
            "mu_breaks": _breaks(template, "mu_breaks", 1.0)}


def radial_edges(p: dict) -> np.ndarray:
    """RadioFisher's spectral, instrumental, and mode-cut breakpoints, and the template's k_breaks."""
    edges = quadrature.radial_edges(
        p["cosmo"], p["expt"], p["knots"],
        kmin=K_RANGE[0], kmax=K_RANGE[1], bao_step=STEP,
    )
    extra = p.get("k_breaks", ())
    return np.unique(np.r_[edges, extra[extra > K_RANGE[0]]]) if len(extra) else edges


def angular_edges(k: float, p: dict) -> np.ndarray:
    """Instrument and foreground breakpoints of the clean forecast, and the template's mu_breaks."""
    edges = quadrature.angular_edges(k, p["cosmo"], p["expt"], p["knots"])
    extra = p.get("mu_breaks", ())
    return np.unique(np.r_[edges, extra]) if len(extra) else edges


def quadrature_segments(p: dict, radial_order: int, angular_order: int, *, edges=None):
    """Shared RadioFisher quadrature nodes and integration weights."""
    return quadrature.quadrature_segments(
        radial_edges(p) if edges is None else edges,
        lambda k: angular_edges(k, p), radial_order, angular_order,
    )


def integrate(p: dict, radial_order: int = RADIAL_ORDER, angular_order: int = ANGULAR_ORDER):
    """Integrate this channel using RadioFisher's shared weighted reduction."""
    return quadrature.integrate_segments(
        quadrature_segments(p, radial_order, angular_order),
        p["cosmo"], p["expt"], p["Vfac"],
    )


def channel_fisher(band: Band, **kwargs):
    """Fisher matrix (with the '_Pres' bias row) and parameter names for one channel."""
    orders = {key: kwargs.pop(key) for key in ("radial_order", "angular_order") if key in kwargs}
    p = prepare(band, **kwargs)
    F, names = integrate(p, **orders)
    return F, names, p


DECLARED = ("model", "power_units", "support", "quadrature")


def declaration(template=residual.unit_power, telescope: str = inputs.DEFAULT_TELESCOPE) -> dict:
    """What a row of the RadioFisher backend is: its model, amplitude units, support and quadrature."""
    expt = inputs.experiment(telescope=telescope)
    high = float(expt["survey_numax"])
    return {"model": "RadioFisher BAO Fisher forecast (radiofisher.prepare_bin, direct BAO derivative)",
            "power_units": residual.UNITS,
            "support": {"frequency_mhz": [high - float(expt["survey_dnutot"]), high], "k_mpc": list(K_RANGE),
                        "mu": [0.0, 1.0], "template_symmetry": "even in mu: evaluated at |mu|, half domain doubled",
                        "k_breaks": _breaks(template, "k_breaks", K_RANGE[1]).tolist(),
                        "mu_breaks": _breaks(template, "mu_breaks", 1.0).tolist()},
            "quadrature": {"radial_order": RADIAL_ORDER, "angular_order": ANGULAR_ORDER,
                           "bao_derivative_step": STEP}}


def radiofisher(band: Band, template=residual.unit_power, telescope: str = inputs.DEFAULT_TELESCOPE) -> dict:
    """The RadioFisher backend: F, its names and the bin details a table row records.

    Another backend is a module-level function of (band, template, telescope) (importable by name, so worker
    processes started by spawn or forkserver can load it) that returns
      F             the Fisher matrix with a '_Pres' row and column, the residual's projection
      names         the parameter names of F
      z_center      the redshift the bin is evaluated at
      normalization the amplitude normalization of the template, or None
      declaration   a dict with the keys DECLARED: what the backend computes (model), the units of the
                    template amplitude (power_units), where the forecast is valid (support) and how it
                    integrates (quadrature, or None); the table records these in place of RadioFisher's
    """
    F, names, p = channel_fisher(band, expt=inputs.experiment(telescope=telescope), template=template)
    return {"F": F, "names": names, "z_center": float(p["cosmo"]["z"]),
            "normalization": (residual.normalization(p["cosmo"], p["expt"], K_RANGE)
                              if template is residual.unit_power else None),
            "declaration": declaration(template, telescope)}


BACKENDS = {"radiofisher": radiofisher}
DEFAULT_BACKEND = "radiofisher"
