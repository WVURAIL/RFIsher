"""Validation references: the published CHIME pipeline's inputs and grid, and an adaptive integral.

No forecast reaches this module; the tests and tools/ import it.

Published inputs. The published CHIME pipeline (S. Foreman's chime-update
branch of RadioFisher at 99a80dd) and our corrected copy of RadioFisher (commit
ae723f7 of that copy, from which the reference of tests/test_radiofisher.py was
recorded) used other inputs than RFIsher: c = 300000 km/s, the 21 cm frequency
1420.406 MHz, a brightness prefactor of 188 mK, a channel width of 0.390 MHz, a
year of 365 days, their CHIME baseline table in x (data/nx_CHIME_800.dat, made
with that c) and the growth index 0.55 of their growth rate. published() applies
them to a cosmology and an experiment, and published_overview() repeats the
CHIME Overview reproduction with them, the published code's background and its
Simpson grid (both in the last section of radiofisher.py), the like-for-like
comparison with the published pipeline. These values appear nowhere else in
RFIsher.

Adaptive integral. adaptive_fisher() checks the segmented Gauss-Legendre
quadrature (rfisher.science.bao.forecast) with a different rule. Each (k, mu) integral is
nested: the inner integral over mu at fixed k and the outer integral over k
both use the 15-point Kronrod rule with its embedded 7-point Gauss rule,
bisecting every interval whose Kronrod and Gauss estimates differ by more
than its share of the tolerance, until every interval passes. The starting
intervals are the breakpoints the quadrature uses; the bisection also
resolves any edge the list might miss, because it stops only when the error
estimate is small. The work is vectorized over intervals, so the integrand
is called on large batches.
"""

from importlib import resources
from pathlib import Path

import numpy as np
from scipy.constants import hour, mega

from ... import cosmologies, telescopes
from . import overview
from . import radiofisher as rf

# The published CHIME pipeline's speed of light [km/s], 21 cm rest frequency [MHz], brightness prefactor [mK], CHIME
# channel width [MHz], year [h] and CHIME baseline table (all pairs, in x).
PUBLISHED_LIGHT_SPEED_KM_S = 300000.0
PUBLISHED_NU21_MHZ = 1420.406
PUBLISHED_BRIGHTNESS_PREFACTOR_MK = 188
PUBLISHED_CHANNEL_WIDTH_MHZ = 0.390
PUBLISHED_YEAR_HOURS = 8760.0
# The growth index of the published codes' growth rate f = Omega_m(z)^gamma (Linder 2005), as in S. Foreman's CHIME
# configuration
PUBLISHED_GROWTH_INDEX = 0.55
PUBLISHED_DENSITY = Path(str(resources.files("rfisher.data").joinpath("nx_CHIME_800.dat")))


def published(cosmo: dict, expt: dict) -> tuple[dict, dict]:
    """Copies of a cosmology and an experiment with the published CHIME pipeline's inputs (above): a year of 365 days.

    Build the published background from the returned cosmology (radiofisher.background_evolution_splines reads
    its speed of light).
    """
    expt = {key: value for key, value in expt.items() if key not in ("n(d)", "n(x)")}
    expt.update(
        {
            "nu_line": PUBLISHED_NU21_MHZ,
            "dnu": PUBLISHED_CHANNEL_WIDTH_MHZ,
            "n(x)": str(PUBLISHED_DENSITY),
            "ttot": PUBLISHED_YEAR_HOURS * hour * mega,
        }
    )
    cosmo = dict(
        cosmo,
        light_speed_km_s=PUBLISHED_LIGHT_SPEED_KM_S,
        brightness_prefactor_mK=PUBLISHED_BRIGHTNESS_PREFACTOR_MK,
        gamma=PUBLISHED_GROWTH_INDEX,
    )
    return cosmo, expt


def published_overview(bins=None, cosmology: str = "planck2018") -> dict:
    """The CHIME Overview reproduction on the published code's grid: per-bin sigma(D_V)/D_V and sigma(f sigma_8).

    Each bin is rf.simpson_fisher() with the Overview's inputs (Planck 2018 by default) and the published
    constants and baseline table (published()), and the bins are combined jointly with s_NL shared, as
    rfisher.science.bao.overview.forecast combines them. This is a validation helper for comparisons with the published
    pipeline, which integrates on this grid; RFIsher's own reproduction is rfisher.science.bao.overview.forecast, on the
    segmented quadrature.
    """
    bins = overview.overview_bins() if bins is None else list(bins)
    cosmo, expt = published(cosmologies.cosmology(cosmology), telescopes.experiment(baselines="all"))
    background = rf.background_evolution_splines(cosmo)
    results = [rf.simpson_fisher(zmin, zmax, cosmo, expt, background) for zmin, zmax in bins]
    return overview.combine([F for F, _ in results], results[0][1])


# QUADPACK's 15-point Kronrod abscissae and weights (positive half; the last abscissa is 0) and the weights of
# the embedded 7-point Gauss rule at the odd-indexed abscissae (Piessens et al. 1983, QUADPACK, routine dqk15).
# fmt: off
_XK = np.array([0.991455371120812639206854697526329, 0.949107912342758524526189684047851,
                0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
                0.586087235467691130294144845693013, 0.405845151377397166906606412076961,
                0.207784955007898467600689403773245, 0.0])
_WK = np.array([0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
                0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
                0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
                0.204432940075298892414161999234649, 0.209482141084727828012999174891714])
_WG = np.array([0.129484966168869693270611432679082, 0.279705391489276667901467771423780,
                0.381830050505118944950369775488975, 0.417959183673469387755102040816327])
# fmt: on
NODES = np.r_[-_XK[:-1], _XK[::-1]]  # 15 abscissae on [-1, 1]
KRONROD = np.r_[_WK[:-1], _WK[::-1]]
GAUSS = np.zeros(15)
GAUSS[[1, 3, 5, 9, 11, 13]] = np.r_[_WG[:-1], _WG[-2::-1]]
GAUSS[7] = _WG[-1]


def _rule(a, b, values):
    """Kronrod estimate and |Kronrod - Gauss| per interval; values has shape (intervals, 15, outputs)."""
    half = (b - a)[:, None] / 2
    kronrod = half * np.einsum("n,ino->io", KRONROD, values)
    gauss = half * np.einsum("n,ino->io", GAUSS, values)
    return kronrod, np.abs(kronrod - gauss).max(axis=1)


def adaptive(f, a, b, owner, n_owners, atol, density, rtol=1e-9, max_rounds=80):
    """Integrate f over intervals [a, b] that belong to owners; return the per-owner sums and error estimates.

    f(x, owner) takes the flat abscissae and their owners and returns (len(x), outputs). An interval passes when
    its error estimate is below atol * (b - a) * density[owner] (its share of an owner's tolerance), below rtol
    of its largest estimate (the integrand's own noise: the BAO derivative is a central difference with a 1e-7
    step, good to about 1e-9 of its value), or below atol * 1e-4 (an interval narrowed onto an edge).
    """
    total = err = None
    rounds = 0
    while a.size:
        rounds += 1
        if rounds > max_rounds:
            raise RuntimeError("the adaptive integral did not converge")
        x = ((a + b) / 2)[:, None] + ((b - a) / 2)[:, None] * NODES
        values = f(x.ravel(), np.repeat(owner, 15)).reshape(a.size, 15, -1)
        estimate, error = _rule(a, b, values)
        if total is None:
            total = np.zeros((n_owners, estimate.shape[1]))
            err = np.zeros(n_owners)
        ok = (
            (error <= atol * (b - a) * density[owner])
            | (error <= rtol * np.abs(estimate).max(axis=1))
            | (error <= atol * 1e-4)
        )
        np.add.at(total, owner[ok], estimate[ok])
        np.add.at(err, owner[ok], error[ok])
        mid = (a + b) / 2
        a, b, owner = np.r_[a[~ok], mid[~ok]], np.r_[mid[~ok], b[~ok]], np.r_[owner[~ok], owner[~ok]]
    return total, err


def adaptive_fisher(p, radial_edges, angular_edges, scale, atol=1e-11, chunk=400):
    """The Fisher matrix of a prepared bin p (cosmo, expt, Vfac) by nested adaptive Gauss-Kronrod.

    radial_edges are the starting k intervals [Mpc^-1] and angular_edges(k) the starting mu intervals in [0, 1]
    (the integrand is even in mu). Row i is divided by scale[i], for example sqrt(F_ii / Vfac) of another
    estimate, so every scaled element is O(1); atol is the absolute tolerance on the scaled matrix. Returns
    (F, names, error), error being the summed estimate on the scaled elements.
    """
    cosmo, expt = p["cosmo"], p["expt"]
    names = list(rf.fisher_integrands(np.array([0.1]), np.array([0.5]), cosmo, expt, paired=True)[1])
    scale = np.asarray(scale, dtype=float)
    iu = np.triu_indices(len(names))

    def integrand(k, mu):
        rows = np.asarray(rf.fisher_integrands(k, mu, cosmo, expt, paired=True)[0]) / scale[:, None]
        return (2 * k * k * rows[iu[0]] * rows[iu[1]]).T

    def outer(k, _owner):
        out = np.empty((k.size, iu[0].size))
        for s in range(0, k.size, chunk):
            ks = k[s : s + chunk]
            edges = [angular_edges(kk) for kk in ks]
            a = np.concatenate([e[:-1] for e in edges])
            b = np.concatenate([e[1:] for e in edges])
            owner = np.repeat(np.arange(ks.size), [e.size - 1 for e in edges])
            inner, _ = adaptive(
                lambda mu, o, ks=ks: integrand(ks[o], mu), a, b, owner, ks.size, atol / 10, np.ones(ks.size)
            )
            out[s : s + chunk] = inner
        return out

    edges = np.asarray(radial_edges, dtype=float)
    span = edges[-1] - edges[0]
    total, error = adaptive(
        outer, edges[:-1], edges[1:], np.zeros(edges.size - 1, dtype=int), 1, atol, np.array([1 / span])
    )
    G = np.zeros((len(names), len(names)))
    G[iu] = total[0]
    G = G + np.triu(G, 1).T
    return p["Vfac"] * G * np.outer(scale, scale), names, float(error[0])
