"""The noise powers of RadioFisher's single-dish and dish-interferometer modes, the reference of
tests/test_single_dish.py.

    python -I tools/single_dish_reference.py RADIOFISHER NBASELINE OUT.json

RADIOFISHER is a checkout of RadioFisher at commit fe25f96 (philbull/RadioFisher, also the master of
sjforeman/RadioFisher); its radiofisher/ folder is loaded as a package without running its __init__, and
nothing else of it is imported. NBASELINE is RFIsher's src/rfisher/data/nd_HIRAX.dat. The script calls
RadioFisher's own baofisher.Cnoise in mode "dish" for two dish arrays, and in mode "idish" for the second, at
an 8 x 8 grid of (k_perp, k_par), with RadioFisher's constants (c = 3e8 m/s, nu_21 = 1420.406 MHz) and
T_sys = T_inst + T_sky(z) at the bin center; the test gives RFIsher the same inputs. RadioFisher's combined
mode raises NotImplementedError at fe25f96, so the test forms the combined reference from the two modes. It
needs numpy, scipy and matplotlib (RadioFisher imports pylab); scipy.misc, which SciPy >= 1.14 lacks and the
noise functions do not use, is stubbed.
"""

import json
import sys
import types
from pathlib import Path

import numpy as np
import scipy
import scipy.interpolate

reference, table, out = (Path(a) for a in sys.argv[1:4])
sys.modules["scipy.misc"] = types.SimpleNamespace(derivative=None)
package = types.ModuleType("radiofisher")
package.__path__ = [str(reference / "radiofisher")]
sys.modules["radiofisher"] = package
import radiofisher.baofisher as bf

NU_LINE = 1420.406  # RadioFisher's 21 cm frequency [MHz]
ZMIN, ZMAX = 1.35, 1.45
z = 0.5 * (ZMIN + ZMAX)
# distances of the order of the bin's [Mpc]; the noise takes them as given
cosmo = {"aperp": 1.0, "apar": 1.0, "z": z, "r": 4250.0, "rnu": 11500.0, "ns": 0.965}
survey = {
    "nu_line": NU_LINE,
    "dnutot": NU_LINE / (1 + ZMIN) - NU_LINE / (1 + ZMAX),
    "survey_dnutot": 400.0,
    "survey_numax": 800.0,
    "ttot": 10e3 * 3600 * 1e6,  # RadioFisher's 10,000 h [MHz^-1]
    "Sarea": 15000 * (np.pi / 180) ** 2,
    "dnu": 0.390625,
    "k_nl0": 0.14,
}
configs = {
    # 64 dishes of 15 m with four beams each, one polarization, aperture efficiency 0.8
    "four_beams": dict(survey, Ndish=64, Nbeam=4, Ddish=15.0, Tinst=25e3, effic=0.8, npol=1),
    # a 32 x 32 grid of 6 m dishes, on the baselines of nd_HIRAX.dat
    "grid": dict(survey, Ndish=1024, Nbeam=1, Ddish=6.0, Tinst=50e3),
}

# RadioFisher's load_interferom_file of the table in x at its c = 3e8 m/s (300 m per unit of x)
d, nd = np.genfromtxt(table).T
density = scipy.interpolate.interp1d(
    d / 300.0, nd * 300.0**2, kind="linear", bounds_error=False, fill_value=1.0 / bf.INF_NOISE
)
kperp = np.array([0.002, 0.005, 0.01, 0.02, 0.04, 0.07, 0.1, 0.2])  # [Mpc^-1]
kpar = np.array([0.001, 0.003, 0.01, 0.03, 0.05, 0.1, 0.2, 0.3])  # [Mpc^-1]
KPERP, KPAR = np.meshgrid(kperp, kpar)
q, y = cosmo["r"] * KPERP, cosmo["rnu"] * KPAR

record = {
    "note": (
        "RadioFisher's baofisher.Cnoise [mK^2] at commit fe25f96, rows k_par and columns k_perp, made by "
        f"tools/single_dish_reference.py with numpy {np.__version__} and scipy {scipy.__version__}"
    ),
    "zmin": ZMIN,
    "zmax": ZMAX,
    "cosmo": cosmo,
    "kperp": kperp.tolist(),
    "kpar": kpar.tolist(),
    "configs": {},
}
for name, expt in configs.items():
    tsky = 60e3 * (300.0 * (1.0 + z) / expt["nu_line"]) ** 2.55  # RadioFisher's sky temperature [mK]
    entry = {"expt": dict(expt), "tsys_mK": expt["Tinst"] + tsky}
    entry["dish"] = bf.Cnoise(q, y, cosmo, dict(expt, mode="dish")).tolist()
    if name == "grid":
        entry["idish"] = bf.Cnoise(q, y, cosmo, dict(expt, mode="idish", **{"n(x)": density})).tolist()
    record["configs"][name] = entry
out.write_text(json.dumps(record, indent=1) + "\n")
