"""Bit-identity check of the forecast between two installs of the code.

    compute OUT.json [--two-package]   write every output below as JSON
    compare A.json B.json              compare every leaf exactly (float.hex)

Run `compute` once on the two-package setup (RFIsher 1.2.0 with the separate
radiofisher package on PYTHONPATH, --two-package) and once on this tree
(without the flag, `import radiofisher` is blocked, so nothing can reach an
installed copy). What is computed:

  table      rfisher.table.build_table(): the 24 channels 14-37, survey damping
  joint      the joint forecast over the CHIME Overview's 15 bins, as the
             dissertation's scripts/check_joint_forecast.py computes it: each bin's
             segmented Fisher matrix, mode volume and tolerance, the joint responses
             with s_NL shared and per bin, and the mode volume of every channel
  overview   rfisher.overview.reference(): the reproduction of the CHIME
             Overview forecast, 15 bins and the 24 channels
  spline     the fitted smooth power and BAO template of both cosmologies
  direct     Csignal, Cnoise, interferometer_response and fisher_integrands of
             channel 29, as the dissertation's figure and check scripts call them
  historical the bin 1.20-1.25 of the ae723f7 fixture on the published code's
             Simpson grid (radiofisher/reference_grid.py), full size

Only two kinds of leaf are left out of the comparison, and `compare` lists them:
the table's provenance (it names the code that ran) and each row's run time
("seconds").
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import copy
import hashlib
import json
import math
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

WORKERS = int(os.environ.get("COMPARE_WORKERS", "8"))
TWO_PACKAGE = "--two-package" in sys.argv
if not TWO_PACKAGE:
    sys.modules["radiofisher"] = None   # any import of a separate radiofisher package now fails
EXCLUDED = (re.compile(r"^table\.provenance(\.|$)"), re.compile(r"^table\.channels\[\d+\]\.seconds$"))
DTV = range(14, 37)
PER = ("A", "bs8", "fs8", "aperp", "apar")


def backend():
    """(package, its baofisher module, the reference-grid fisher, the two fixture files) of the setup under test."""
    if TWO_PACKAGE:
        import radiofisher
        from radiofisher import baofisher
        data = Path(radiofisher.__file__).resolve().parents[2] / "tests/data"
        return (radiofisher, baofisher, radiofisher.fisher,
                {"pk": data / "pk_planck2018.dat", "reference": data / "reference_ae723f7.json"})
    import rfisher
    from rfisher import radiofisher
    from rfisher.radiofisher import baofisher, reference_grid
    root = Path(rfisher.__file__).resolve()
    return (radiofisher, baofisher, reference_grid.fisher,
            {"pk": root.parent / "data/pk_planck2018.dat",
             "reference": root.parents[2] / "tests/radiofisher/data/reference_ae723f7.json"})


def plain(value):
    """JSON-ready copy: arrays to lists, numpy scalars to Python numbers."""
    if isinstance(value, dict):
        return {str(k): plain(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [plain(v) for v in value]
    if isinstance(value, np.ndarray):
        return plain(value.tolist())
    if isinstance(value, np.generic):
        return value.item()
    return value


def joint_bin(edge):
    from rfisher import forecast, residual, tolerance
    from rfisher.bands import NU21_MHZ, Band
    lo, hi = edge
    band = Band(0, NU21_MHZ / (1 + hi), NU21_MHZ / (1 + lo))
    F, names, p = forecast.channel_fisher(band)
    n = residual.normalization(p["cosmo"], p["expt"])
    t = tolerance.tolerance(F, names)
    return {"F": F, "names": list(names), "mode_volume": n["mode_volume"], "sigma": t["sigma_dv"],
                "response": t["response_dv"], "low": band.low_mhz, "high": band.high_mhz,
                "s_nl": float(p["cosmo"]["sigma_nl"]) ** 2}


def mode_volume_of(band):
    from rfisher import forecast, residual
    p = forecast.prepare(band)
    return residual.normalization(p["cosmo"], p["expt"])["mode_volume"]


def joint_response(bins, shared):
    """As scripts/check_joint_forecast.py of the dissertation: error of each bin's distance, bias of bin j per
    unit power in bin i over the error of bin j, and the shift of each s_NL per unit power in bin i."""
    from rfisher.tolerance import DV_WEIGHTS, RESIDUAL
    n, per = len(bins), PER + (() if shared else ("s_NL",))
    size = n * len(per) + (1 if shared else 0)
    F = np.zeros((size, size))
    B = np.zeros((n, size))
    for i, b in enumerate(bins):
        idx = [b["names"].index(q) for q in per + (("s_NL",) if shared else ())]
        rows = list(range(i * len(per), (i + 1) * len(per))) + ([size - 1] if shared else [])
        F[np.ix_(rows, rows)] += b["F"][np.ix_(idx, idx)]
        B[i, rows] = b["F"][idx, b["names"].index(RESIDUAL)]
    cov = np.linalg.inv(F)
    w = np.zeros((n, size))
    for i in range(n):
        w[i, i * len(per) + per.index("aperp")], w[i, i * len(per) + per.index("apar")] = DV_WEIGHTS
    sigma = np.sqrt(np.einsum("ij,jk,ik->i", w, cov, w))
    damp = [size - 1] if shared else [i * len(per) + per.index("s_NL") for i in range(n)]
    return {"sigma": sigma, "response": (w @ cov @ B.T) / sigma[:, None], "damping_shift": cov[damp] @ B.T}


def historical(label):
    from rfisher import cosmologies, telescopes
    rf, _, fisher, data = backend()
    cosmo, expt = cosmologies.parameters("planck2018"), copy.deepcopy(telescopes.EXPERIMENTS["chime"])
    if not TWO_PACKAGE:   # the fixture's inputs: the published constants, table and year (reference_grid.published)
        from rfisher.radiofisher import reference_grid
        cosmo, expt = reference_grid.published(cosmo, expt)
    else:
        expt["ttot"] = 8760.0 * 3600 * 1_000_000   # one retained year of 365 days in MHz^-1
    cosmo = rf.load_power_spectrum(cosmo, str(data["pk"]))
    fns = rf.background_evolution_splines(cosmo)
    pres = {"scalar": 0.25, "callable": shelf, "clean": None}[label]
    F, names = fisher(1.20, 1.25, cosmo, expt if pres is None else dict(expt, P_res=pres), fns)
    return {"F": F, "names": list(names)}


def shelf(k, u, cn, cs):
    return cn * 1e-3 * (k < 0.2) * (1 + u)


def compute():
    import rfisher
    from rfisher import bands, cosmologies, forecast, overview, table
    _, baofisher, _, data = backend()
    out = {"setup": {"two_package": TWO_PACKAGE}}

    channels = bands.channels()
    assert [b.channel for b in channels] == list(range(14, 38))
    out["table"] = table.build_table(workers=WORKERS)

    with ProcessPoolExecutor(WORKERS) as pool:
        bins = list(pool.map(joint_bin, overview.overview_bins()))
        volumes = list(pool.map(mode_volume_of, channels))
        hist = list(pool.map(historical, ("scalar", "callable", "clean")))
    out["joint"] = {"bins": bins, "shared": joint_response(bins, True), "own": joint_response(bins, False),
                    "channel_mode_volume": dict(zip([b.channel for b in channels], volumes, strict=True))}
    out["overview"] = overview.reference(WORKERS)

    out["spline"] = {}
    for name in ("cmbspa2026", "planck2018"):
        c = cosmologies.cosmology(name)
        out["spline"][name] = {key: {"x": np.asarray(c[key].x), "y": np.asarray(c[key].y)}
                               for key in ("pk_nobao", "fbao")}

    p = forecast.prepare(bands.channel(29))
    c, e = p["cosmo"], p["expt"]
    kp = np.logspace(-3, 0, 300)
    KP, KL = np.meshgrid(kp, kp)
    q, y = c["r"] * KP, c["rnu"] * KL
    D, names = baofisher.fisher_integrands(kp[:50], np.linspace(0, 1, 40), c, e)
    out["direct"] = {"Csignal": baofisher.Csignal(q, y, c, e), "Cnoise": baofisher.Cnoise(q, y, c, e),
                     "interferometer_response": baofisher.interferometer_response(q, y, c, e),
                     "INF_NOISE": baofisher.INF_NOISE, "integrands": np.asarray(D), "names": names}

    fixtures = {key: hashlib.sha256(path.read_bytes()).hexdigest() for key, path in data.items()}
    out["historical"] = {"fixture_sha256": fixtures,
                         **dict(zip(("scalar", "callable", "clean"), hist, strict=True))}
    out["setup"]["rfisher"] = rfisher.__file__
    out["setup"]["baofisher"] = baofisher.__file__
    if not TWO_PACKAGE:
        assert sys.modules.get("radiofisher") is None
    return plain(out)


def leaves(value, path=""):
    if isinstance(value, dict):
        for k in sorted(value):
            yield from leaves(value[k], f"{path}.{k}" if path else k)
    elif isinstance(value, list):
        yield f"{path}[len]", len(value)
        for i, v in enumerate(value):
            yield from leaves(v, f"{path}[{i}]")
    else:
        yield path, value


def same(a, b):
    if type(a) is not type(b):
        return False
    if isinstance(a, float):
        return a.hex() == b.hex() or (math.isnan(a) and math.isnan(b))
    return a == b


def compare(a_path, b_path):
    a = dict(leaves(json.loads(Path(a_path).read_text())))
    b = dict(leaves(json.loads(Path(b_path).read_text())))
    a.pop("setup.two_package", None), b.pop("setup.two_package", None)
    for side in (a, b):
        for key in [k for k in side if k.startswith("setup.")]:
            print(f"{key} = {side.pop(key)}")
    keys = sorted(set(a) | set(b))
    excluded = [k for k in keys if any(p.search(k) for p in EXCLUDED)]
    checked = [k for k in keys if k not in excluded]
    bad = [k for k in checked if k not in a or k not in b or not same(a[k], b[k])]
    floats = sum(isinstance(a.get(k), float) for k in checked)
    by_part = {}
    for k in checked:
        by_part[k.split(".")[0].split("[")[0]] = by_part.get(k.split(".")[0].split("[")[0], 0) + 1
    print(f"leaves compared: {len(checked)} ({floats} floats); by part: {by_part}")
    print(f"leaves left out: {len(excluded)} (table provenance and run times)")
    for k in excluded:
        if k.startswith("table.provenance") and (a.get(k) != b.get(k)):
            print(f"  differs (left out): {k}: {a.get(k)!r} -> {b.get(k)!r}")
    if bad:
        print(f"FAIL: {len(bad)} leaves differ")
        for k in bad[:50]:
            print(f"  {k}: {a.get(k, '<missing>')!r} != {b.get(k, '<missing>')!r}")
        return 1
    print("PASS: every compared leaf is identical (float.hex)")
    return 0


def main():
    args = [a for a in sys.argv[1:] if a != "--two-package"]
    if args[:1] == ["compute"] and len(args) == 2:
        Path(args[1]).write_text(json.dumps(compute(), indent=0, allow_nan=True) + "\n")
        print(f"wrote {args[1]}")
        return 0
    if args[:1] == ["compare"] and len(args) == 3:
        return compare(args[1], args[2])
    sys.exit(__doc__)


if __name__ == "__main__":
    sys.exit(main())
