# Part of rfisher.radiofisher. Licensed under the Academic Free License version 3.0 (LICENSE in this directory).
"""Validation reference: an adaptive Gauss-Kronrod integral of the forecast integrand.

This is not a forecast route; it checks the segmented Gauss-Legendre quadrature
(rfisher.forecast) with a different rule. Each (k, mu) integral is nested: the
inner integral over mu at fixed k and the outer integral over k both use the
15-point Kronrod rule with its embedded 7-point Gauss rule, bisecting every
interval whose Kronrod and Gauss estimates differ by more than its share of
the tolerance, until every interval passes. The starting intervals are the
breakpoints the quadrature uses; the bisection also resolves any edge the list
might miss, because it stops only when the error estimate is small. The work
is vectorized over intervals, so the integrand is called on large batches.
"""
import numpy as np

from .baofisher import fisher_integrands

# QUADPACK's 15-point Kronrod abscissae and weights (positive half; the last abscissa is 0) and the weights of
# the embedded 7-point Gauss rule at the odd-indexed abscissae (Piessens et al. 1983, QUADPACK, routine dqk15).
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
NODES = np.r_[-_XK[:-1], _XK[::-1]]                       # 15 abscissae on [-1, 1]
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
        ok = ((error <= atol * (b - a) * density[owner]) | (error <= rtol * np.abs(estimate).max(axis=1))
              | (error <= atol * 1e-4))
        np.add.at(total, owner[ok], estimate[ok])
        np.add.at(err, owner[ok], error[ok])
        mid = (a + b) / 2
        a, b, owner = np.r_[a[~ok], mid[~ok]], np.r_[mid[~ok], b[~ok]], np.r_[owner[~ok], owner[~ok]]
    return total, err


def fisher(p, radial_edges, angular_edges, scale, atol=1e-11, chunk=400):
    """The Fisher matrix of a prepared bin p (cosmo, expt, Vfac) by nested adaptive Gauss-Kronrod.

    radial_edges are the starting k intervals [Mpc^-1] and angular_edges(k) the starting mu intervals in [0, 1]
    (the integrand is even in mu). Row i is divided by scale[i], for example sqrt(F_ii / Vfac) of another
    estimate, so every scaled element is O(1); atol is the absolute tolerance on the scaled matrix. Returns
    (F, names, error), error being the summed estimate on the scaled elements.
    """
    cosmo, expt = p["cosmo"], p["expt"]
    names = list(fisher_integrands(np.array([0.1]), np.array([0.5]), cosmo, expt, paired=True)[1])
    scale = np.asarray(scale, dtype=float)
    iu = np.triu_indices(len(names))

    def integrand(k, mu):
        rows = np.asarray(fisher_integrands(k, mu, cosmo, expt, paired=True)[0]) / scale[:, None]
        return (2 * k * k * rows[iu[0]] * rows[iu[1]]).T

    def outer(k, _owner):
        out = np.empty((k.size, iu[0].size))
        for s in range(0, k.size, chunk):
            ks = k[s:s + chunk]
            edges = [angular_edges(kk) for kk in ks]
            a = np.concatenate([e[:-1] for e in edges])
            b = np.concatenate([e[1:] for e in edges])
            owner = np.repeat(np.arange(ks.size), [e.size - 1 for e in edges])
            inner, _ = adaptive(lambda mu, o, ks=ks: integrand(ks[o], mu), a, b, owner, ks.size, atol / 10,
                                np.ones(ks.size))
            out[s:s + chunk] = inner
        return out

    edges = np.asarray(radial_edges, dtype=float)
    span = edges[-1] - edges[0]
    total, error = adaptive(outer, edges[:-1], edges[1:], np.zeros(edges.size - 1, dtype=int), 1, atol,
                            np.array([1 / span]))
    G = np.zeros((len(names), len(names)))
    G[iu] = total[0]
    G = G + np.triu(G, 1).T
    return p["Vfac"] * G * np.outer(scale, scale), names, float(error[0])
