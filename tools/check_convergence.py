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
  simpson     the published grid (radiofisher/reference_grid.py), 500 log k by 1500 mu, the production
              setting of RadioFisher ae723f7 and of the published CHIME pipeline, then 1000 x 3000 on every
              case, 2000 x 6000 on seven and 4000 x 12000 on two; the BAO derivative is interpolated on
              each k grid, as the published code does
Reference
  the finest quadrature level of each case. Its own uncertainty is the change from the level before it
  (reported as reference_step). The Simpson refinements are an independent check: a different rule, on a
  grid that ignores the edges of the integrand, with the grid BAO derivative.

The record of 2026-12-14 is tools/convergence_2026-12-14.json; tests/test_convergence.py checks a reduced
version on one Overview bin.
"""
import argparse
import copy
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

from rfisher import bands, forecast, inputs, overview, read_table
from rfisher.radiofisher import baofisher, reference_grid
from rfisher.tolerance import tolerance

CHANNELS = (14, 21, 29, 36, 37)
QUADRATURE = [(8, 16), (16, 32), (32, 64), (64, 128)]
SIMPSON = [(500, 1500), (1000, 3000), (2000, 6000), (4000, 12000)]
SUBSET = [("overview", 0), ("overview", 7), ("overview", 14), ("channel", 14), ("channel", 29), ("channel", 37),
          ("shelf", "1.20-1.25")]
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
    out += [(case, "quadrature", QUADRATURE[3]) for case in DEEPEST] + [(case, "simpson", SIMPSON[3]) for case in DEEPEST]
    return out


def prepared(case):
    kind, label = case
    if kind == "overview":
        zmin, zmax = overview.overview_bins()[label]
        cosmo = inputs.cosmology(overview.OVERVIEW_COSMOLOGY)
        expt = inputs.experiment(baselines="all")
        c, e, vfac = baofisher.prepare_bin(zmin, zmax, cosmo, expt, inputs.background(cosmo), forecast.K_RANGE[1],
                                           bao_step=forecast.STEP)
        return {"cosmo": c, "expt": e, "Vfac": vfac, "knots": np.genfromtxt(e["n(x)_file"])[:, 0]}
    if kind == "channel":
        return forecast.prepare(bands.channel(label))
    import rfisher.radiofisher as rf
    from rfisher.radiofisher.units import HOUR_IN_MHZ_INVERSE
    cosmo = rf.load_power_spectrum(copy.deepcopy(rf.chime.cosmo), str(inputs.pk_table_path("planck2018")))
    expt = dict(copy.deepcopy(rf.chime.CHIME), ttot=8760.0 * HOUR_IN_MHZ_INVERSE, P_res=shelf)
    c, e, vfac = baofisher.prepare_bin(1.20, 1.25, cosmo, expt, rf.background_evolution_splines(cosmo), 1.0,
                                       bao_step=forecast.STEP)
    return {"cosmo": c, "expt": e, "Vfac": vfac, "knots": np.genfromtxt(e["n(x)_file"])[:, 0],
            "k_breaks": np.array([0.2]), "mu_breaks": np.array([])}


def simpson_integrate(p, nk, nu, chunk=200):
    """reference_grid.fisher's rule on nk x nu samples, integrated over mu in blocks of k to bound the memory."""
    kgrid = np.logspace(-7, 0, nk)
    ugrid = np.linspace(-1, 1, nu)
    c = dict(p["cosmo"], dfbao_dk=reference_grid.fbao_derivative(p["cosmo"]["fbao"], kgrid))
    pieces, names = [], None
    for s in range(0, nk, chunk):
        kk = kgrid[s:s + chunk]
        rows, names = baofisher.fisher_integrands(kk, ugrid, c, p["expt"])
        rows = np.asarray(rows)
        n = len(names)
        part = np.empty((n, n, kk.size))
        for i in range(n):
            for j in range(i, n):
                part[i, j] = part[j, i] = scipy.integrate.simpson(kk[None, :] ** 2 * rows[i] * rows[j], x=ugrid,
                                                                  axis=0)
        pieces.append(part)
    return p["Vfac"] * scipy.integrate.simpson(np.concatenate(pieces, axis=2), x=kgrid, axis=2), list(names)


def one(task):
    case, route, level = task
    start = time.time()
    p = prepared(case)
    F, names = simpson_integrate(p, *level) if route == "simpson" else forecast.integrate(p, *level)
    return {"case": list(case), "route": route, "level": list(level), "names": list(names), "F": F.tolist(),
            "seconds": time.time() - start}


def run(path, workers):
    path = Path(path)
    done = set()
    if path.exists():
        done = {(tuple(r["case"]), r["route"], tuple(r["level"])) for r in map(json.loads, path.read_text().splitlines())}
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
    record = {"reference": "finest quadrature level of each case; reference_step is its change from the level "
                           "before; errors are |value - reference| / |reference|", "cases": {}}
    for case in cases():
        have = res[case]
        qlev = [lv for lv in QUADRATURE if ("quadrature", lv) in have]
        ref = quantities(case, *have[("quadrature", qlev[-1])], prior)
        prev = quantities(case, *have[("quadrature", qlev[-2])], prior)
        prod = {route: quantities(case, *have[(route, ladder[0])], prior)
                for route, ladder in (("quadrature", QUADRATURE), ("simpson", SIMPSON))}
        sims = {lv: quantities(case, *have[("simpson", lv)], prior) for lv in SIMPSON if ("simpson", lv) in have}
        per = {}
        for key, value in ref.items():
            scale = abs(value) or 1.0
            per[key] = {"reference": value, "reference_step": abs(value - prev[key]) / scale,
                        "quadrature": prod["quadrature"][key], "simpson": prod["simpson"][key],
                        "error_quadrature": abs(prod["quadrature"][key] - value) / scale,
                        "error_simpson": abs(prod["simpson"][key] - value) / scale,
                        "simpson_refined": {f"{a}x{b}": abs(v[key] - value) / scale for (a, b), v in sims.items()}}
        record["cases"][f"{case[0]}:{case[1]}"] = {"reference_level": list(qlev[-1]), "quantities": per}
    joint = {}
    for route, level in (("quadrature", QUADRATURE[0]), ("quadrature", QUADRATURE[2]), ("simpson", SIMPSON[0]),
                         ("simpson", SIMPSON[1])):
        mats = [res[("overview", i)].get((route, level)) for i in range(15)]
        if all(m is not None for m in mats):
            joint[f"{route} {level[0]}x{level[1]}"] = overview.combine([m for m, _ in mats], mats[0][1])["sigma_dv"]
    record["overview_joint_sigma_dv"] = joint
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
    args = parser.parse_args(argv)
    if args.command == "run":
        run(args.path, args.workers)
    else:
        summarize(args.path, args.out)


if __name__ == "__main__":
    sys.exit(main())
