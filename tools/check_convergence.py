"""Integration accuracy of the standard route and of the published code's grid, against refined integrals.

    python tools/check_convergence.py run RUN.jsonl [--workers 4]   compute every case and level (hours)
    python tools/check_convergence.py summarize RUN.jsonl OUT.json  each route at its production setting
                                                                   against the reference, per case and quantity

Cases
  overview  the 15 CHIME Overview bins as `rfisher overview` runs them (Planck 2018, all baselines, clean)
  channel   6 MHz channels 14, 21, 29, 36 and the control 37 as the tolerance table runs them (adopted
            cosmology, inter-cylinder baselines, white unit residual; the '_Pres' column is the response)
  shelf     the bin z = 1.20 to 1.25 of the ae723f7 fixture with its shelf residual cn 1e-3 (k < 0.2)(1 + |mu|),
            whose response changes sign on the fixture's 121 x 201 grid (the quadrature takes the edge at
            k = 0.2 as a declared break, as forecast.prepare does for a template's k_breaks)
Levels
  quadrature  segmented Gauss-Legendre orders (radial, angular) = (8, 16), the production setting, then
              (16, 32) and (32, 64) on every case and (64, 128) on two cases
  simpson     the published grid (the Simpson section of radiofisher.py), 500 log k by 1500 mu, the production
              setting of the public RadioFisher (fe25f96) and of the published CHIME pipeline (99a80dd), then
              1000 x 3000 on every case, 2000 x 6000 on seven and 4000 x 12000 on two; the BAO derivative is
              interpolated on each k grid, as the published code does
Reference
  the finest quadrature level of each case. Its own uncertainty is the change from the level before it
  (reported as reference_step). The Simpson refinements are an independent check: a different rule, on a
  grid that ignores the edges of the integrand, with the grid BAO derivative.

The record of 2026-12-14 is tools/convergence_2026-12-14.json; tests/test_convergence.py checks a reduced
version on one Overview bin.
"""

import argparse
import copy
import itertools
import json
import os
import sys
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np
import scipy.integrate

from rfisher import bands, cosmologies, read_table, telescopes
from rfisher.bands import RedshiftBin
from rfisher.science.bao import forecast, overview
from rfisher.science.bao import radiofisher as rf
from rfisher.science.bao.tolerance import tolerance

CHANNELS = (14, 21, 29, 36, 37)
QUADRATURE = [(8, 16), (16, 32), (32, 64), (64, 128)]
SIMPSON = [(500, 1500), (1000, 3000), (2000, 6000), (4000, 12000)]
SUBSET = [
    ("overview", 0),
    ("overview", 7),
    ("overview", 14),
    ("channel", 14),
    ("channel", 29),
    ("channel", 37),
    ("shelf", "1.20-1.25"),
]
DEEPEST = [("overview", 7), ("channel", 29)]


def shelf(k, u, cn, cs):
    return cn * 1e-3 * (k < 0.2) * (1 + u)


def cases():
    return [("overview", i) for i in range(15)] + [("channel", c) for c in CHANNELS] + [("shelf", "1.20-1.25")]


def tasks():
    out = []
    for case in cases():
        out += [(case, "quadrature", lv) for lv in QUADRATURE[:3]] + [(case, "simpson", lv) for lv in SIMPSON[:2]]
    out += [(case, "simpson", SIMPSON[2]) for case in SUBSET]
    out += [(case, "quadrature", QUADRATURE[3]) for case in DEEPEST]
    out += [(case, "simpson", SIMPSON[3]) for case in DEEPEST]
    return out


def prepared(case):
    kind, label = case
    if kind == "overview":
        return forecast.prepare_named(
            RedshiftBin(*overview.overview_bins()[label]),
            cosmology=overview.OVERVIEW_COSMOLOGY,
            baselines=overview.OVERVIEW_BASELINES,
            template=None,
        )
    if kind == "channel":
        return forecast.prepare(bands.channel(label))

    cosmo = rf.load_power_spectrum(cosmologies.parameters("planck2018"), str(cosmologies.pk_table_path("planck2018")))
    expt = dict(copy.deepcopy(telescopes.inputs("chime")), P_res=shelf)
    c, e, vfac = rf.prepare_bin(1.20, 1.25, cosmo, expt, rf.background(cosmo), 1.0, bao_step=forecast.STEP)
    return {
        "cosmo": c,
        "expt": e,
        "Vfac": vfac,
        "knots": np.asarray(e["n(x)"].x),
        "k_breaks": np.array([0.2]),
        "mu_breaks": np.array([]),
    }


def simpson_integrate(p, nk, nu, chunk=200, derivative="grid"):
    """rf.simpson_fisher's rule on nk x nu samples, integrated over mu in blocks of k to bound the memory.

    derivative "grid" interpolates the BAO derivative on the k grid, as the published code does; "direct" keeps
    the forecast's own central difference (the cosmo of prepare_bin).
    """
    kgrid = np.logspace(-7, 0, nk)
    ugrid = np.linspace(-1, 1, nu)
    c = dict(p["cosmo"])
    if derivative == "grid":
        c["dfbao_dk"] = rf.fbao_derivative(p["cosmo"]["fbao"], kgrid)
    pieces, names = [], None
    for s in range(0, nk, chunk):
        kk = kgrid[s : s + chunk]
        rows, names = rf.fisher_integrands(kk, ugrid, c, p["expt"])
        rows = np.asarray(rows)
        n = len(names)
        part = np.empty((n, n, kk.size))
        for i in range(n):
            for j in range(i, n):
                part[i, j] = part[j, i] = scipy.integrate.simpson(kk[None, :] ** 2 * rows[i] * rows[j], x=ugrid, axis=0)
        pieces.append(part)
    return p["Vfac"] * scipy.integrate.simpson(np.concatenate(pieces, axis=2), x=kgrid, axis=2), list(names)


def aligned_simpson(p, m):
    """Composite Simpson with m subintervals inside every quadrature segment (forecast.radial_edges and
    forecast.angular_edges), on the forecast's own integrand (direct BAO derivative)."""
    t = np.linspace(-1, 1, 2 * m + 1)
    t[[0, -1]] = -1 + 1e-10, 1 - 1e-10  # end values from inside the segment: the integrand jumps at the edges
    w = np.full(t.size, 2.0)
    w[1::2] = 4.0
    w[0] = w[-1] = 1.0
    w *= (2 / (2 * m)) / 3

    def segments():
        edges = forecast.radial_edges(p)
        for left, right in itertools.pairwise(edges):
            nodes, angles, weights = [], [], []
            for k, kw in zip((left + right) / 2 + (right - left) / 2 * t, (right - left) / 2 * w, strict=True):
                angular = forecast.angular_edges(k, p)
                lo, hi = angular[:-1, None], angular[1:, None]
                nodes.append(np.full((angular.size - 1) * t.size, k))
                angles.append(((lo + hi) / 2 + (hi - lo) / 2 * t).ravel())
                weights.append((2 * k * k * kw * (hi - lo) / 2 * w).ravel())
            yield np.concatenate(nodes), np.concatenate(angles), np.concatenate(weights)

    return forecast.integrate_segments(segments(), p["cosmo"], p["expt"], p["Vfac"])


def one(task):
    case, route, level = task
    start = time.time()
    p = prepared(case)
    F, names = simpson_integrate(p, *level) if route == "simpson" else forecast.integrate(p, *level)
    return {
        "case": list(case),
        "route": route,
        "level": list(level),
        "names": list(names),
        "F": F.tolist(),
        "seconds": time.time() - start,
    }


def run(path, workers):
    path = Path(path)
    done = set()
    if path.exists():
        records = map(json.loads, path.read_text().splitlines())
        done = {(tuple(r["case"]), r["route"], tuple(r["level"])) for r in records}
    todo = [t for t in tasks() if (t[0], t[1], tuple(t[2])) not in done]
    cost = {"quadrature": lambda lv: lv[0] * lv[1] / 400, "simpson": lambda lv: lv[0] * lv[1] / 750000}
    todo.sort(key=lambda t: cost[t[1]](t[2]))
    with ProcessPoolExecutor(workers) as pool, path.open("a") as fh:
        for future in as_completed([pool.submit(one, t) for t in todo]):
            r = future.result()
            fh.write(json.dumps(r) + "\n")
            fh.flush()
            print(r["case"], r["route"], r["level"], f"{r['seconds']:.0f} s", flush=True)


def quantities(case, F, names, prior):
    out = {f"F[{a},{b}]": F[i, j] for i, a in enumerate(names) for j, b in enumerate(names) if j >= i}
    kind, label = case
    if kind == "overview":
        out["sigma_dv"] = overview.combine([F], names)["sigma_dv"][0]
    else:
        t = tolerance(F, names, prior.get(label, 0.0))
        out.update(sigma_dv=t["sigma_dv"], response_dv=t["response_dv"], a_tol=t["a_tol"])
    return out


def summarize(path, out_path):
    res = defaultdict(dict)
    for r in map(json.loads, Path(path).read_text().splitlines()):
        res[tuple(r["case"])][(r["route"], tuple(r["level"]))] = (np.array(r["F"]), r["names"])
    prior = {r["channel"]: r["damping_prior_information"] for r in read_table()["channels"]}
    record = {
        "reference": "finest quadrature level of each case; reference_step is its change from the level "
        "before; errors are |value - reference| / |reference|",
        "cases": {},
    }
    for case in cases():
        have = res[case]
        qlev = [lv for lv in QUADRATURE if ("quadrature", lv) in have]
        ref = quantities(case, *have[("quadrature", qlev[-1])], prior)
        prev = quantities(case, *have[("quadrature", qlev[-2])], prior)
        prod = {
            route: quantities(case, *have[(route, ladder[0])], prior)
            for route, ladder in (("quadrature", QUADRATURE), ("simpson", SIMPSON))
        }
        sims = {lv: quantities(case, *have[("simpson", lv)], prior) for lv in SIMPSON if ("simpson", lv) in have}
        per = {}
        for key, value in ref.items():
            scale = abs(value) or 1.0
            per[key] = {
                "reference": value,
                "reference_step": abs(value - prev[key]) / scale,
                "quadrature": prod["quadrature"][key],
                "simpson": prod["simpson"][key],
                "error_quadrature": abs(prod["quadrature"][key] - value) / scale,
                "error_simpson": abs(prod["simpson"][key] - value) / scale,
                "simpson_refined": {f"{a}x{b}": abs(v[key] - value) / scale for (a, b), v in sims.items()},
            }
        record["cases"][f"{case[0]}:{case[1]}"] = {"reference_level": list(qlev[-1]), "quantities": per}
    joint = {}
    for route, level in (
        ("quadrature", QUADRATURE[0]),
        ("quadrature", QUADRATURE[2]),
        ("simpson", SIMPSON[0]),
        ("simpson", SIMPSON[1]),
    ):
        mats = [res[("overview", i)].get((route, level)) for i in range(15)]
        if all(m is not None for m in mats):
            joint[f"{route} {level[0]}x{level[1]}"] = overview.combine([m for m, _ in mats], mats[0][1])["sigma_dv"]
    record["overview_joint_sigma_dv"] = joint
    Path(out_path).write_text(json.dumps(record, indent=1) + "\n")


INDEPENDENT = [("channel", 14), ("channel", 21), ("channel", 29), ("channel", 37), ("overview", 0), ("overview", 14)]


def independent_one(case):
    """Production and doubled quadrature orders against the nested adaptive Gauss-Kronrod integral."""
    from rfisher.science.bao import validation

    start = time.time()
    p = prepared(case)
    production = forecast.integrate(p)
    refined = forecast.integrate(p, 2 * forecast.RADIAL_ORDER, 2 * forecast.ANGULAR_ORDER)
    scale = np.sqrt(np.abs(np.diag(production[0])) / p["Vfac"])
    F, names, error = validation.adaptive_fisher(
        p, forecast.radial_edges(p), lambda k: forecast.angular_edges(k, p), scale
    )
    return {
        "case": list(case),
        "names": names,
        "adaptive": F.tolist(),
        "adaptive_error_scaled": error,
        "production": production[0].tolist(),
        "refined": refined[0].tolist(),
        "seconds": time.time() - start,
    }


def independent(out_path, workers):
    prior = {r["channel"]: r["damping_prior_information"] for r in read_table()["channels"]}
    with ProcessPoolExecutor(workers) as pool:
        runs = list(pool.map(independent_one, INDEPENDENT))
    record = {
        "reference": "nested adaptive Gauss-Kronrod (validation.adaptive_fisher, absolute tolerance 1e-11 on "
        "the matrix scaled to unit diagonal); differences are relative, and for Fisher elements "
        "|F_ij - A_ij| / sqrt(A_ii A_jj)",
        "cases": {},
    }
    for r in runs:
        case, names = tuple(r["case"]), r["names"]
        A = np.array(r["adaptive"])
        norm = np.sqrt(np.outer(np.diag(A), np.diag(A)))
        out = {"adaptive_error_scaled": r["adaptive_error_scaled"], "seconds": r["seconds"]}
        qa = quantities(case, A, names, prior)
        for level in ("production", "refined"):
            F = np.array(r[level])
            qf = quantities(case, F, names, prior)
            out[level] = {
                "max_element": float(np.max(np.abs(F - A) / norm)),
                **{k: qf[k] / qa[k] - 1 for k in ("sigma_dv", "response_dv", "a_tol") if k in qa},
            }
        out["adaptive_values"] = {k: qa[k] for k in ("sigma_dv", "response_dv", "a_tol") if k in qa}
        record["cases"][f"{case[0]}:{case[1]}"] = out
    Path(out_path).write_text(json.dumps(record, indent=1) + "\n")


ATTRIBUTION = [("overview", i) for i in range(15)] + [("channel", 29)]


def attribution_one(case):
    """The published grid, the same grid with the direct derivative, and Simpson aligned with the segments."""
    p = prepared(case)
    out = {"case": list(case), "quadrature": forecast.integrate(p)}
    out["grid, grid derivative 500x1500"] = simpson_integrate(p, 500, 1500)
    for nk, nu in ((500, 1500), (1000, 3000), (2000, 6000)):
        out[f"grid, direct derivative {nk}x{nu}"] = simpson_integrate(p, nk, nu, derivative="direct")
    for m in (2, 4, 8, 16):
        out[f"segment-aligned Simpson, m={m}"] = aligned_simpson(p, m)
    return {k: (v if k == "case" else (v[0].tolist(), list(v[1]))) for k, v in out.items()}


def attribution(out_path, workers):
    prior = {r["channel"]: r["damping_prior_information"] for r in read_table()["channels"]}
    with ProcessPoolExecutor(workers) as pool:
        runs = list(pool.map(attribution_one, ATTRIBUTION))
    record = {
        "note": "each value relative to the production quadrature; the route difference (published grid) "
        "splits into the derivative (grid vs direct on the same 500x1500 grid) and the rule (direct "
        "derivative on the grid vs the quadrature)",
        "cases": {},
        "overview_joint_sigma_dv": {},
    }
    for r in runs:
        case = tuple(r["case"])
        key = "a_tol" if case[0] == "channel" else "sigma_dv"
        values = {
            name: quantities(case, np.array(F), names, prior)[key] for name, (F, names) in r.items() if name != "case"
        }
        q = values["quadrature"]
        record["cases"][f"{case[0]}:{case[1]}"] = {
            "quantity": key,
            "quadrature": q,
            **{n: v / q - 1 for n, v in values.items() if n != "quadrature"},
            "derivative part": (
                values["grid, grid derivative 500x1500"] / values["grid, direct derivative 500x1500"] - 1
            ),
            "rule part": values["grid, direct derivative 500x1500"] / q - 1,
        }
    labels = [k for k in runs[0] if k != "case"]
    for label in labels:
        mats = [r[label] for r in runs if r["case"][0] == "overview"]
        record["overview_joint_sigma_dv"][label] = overview.combine([np.array(F) for F, _ in mats], mats[0][1])[
            "sigma_dv"
        ]
    Path(out_path).write_text(json.dumps(record, indent=1) + "\n")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    r = sub.add_parser("run")
    r.add_argument("path")
    r.add_argument("--workers", type=int, default=4)
    s = sub.add_parser("summarize")
    s.add_argument("path")
    s.add_argument("out")
    for name in ("independent", "attribution"):
        c = sub.add_parser(name)
        c.add_argument("out")
        c.add_argument("--workers", type=int, default=4)
    args = parser.parse_args(argv)
    if args.command == "run":
        run(args.path, args.workers)
    elif args.command == "summarize":
        summarize(args.path, args.out)
    elif args.command == "independent":
        independent(args.out, args.workers)
    else:
        attribution(args.out, args.workers)


if __name__ == "__main__":
    sys.exit(main())
