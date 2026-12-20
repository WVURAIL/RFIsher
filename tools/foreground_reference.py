"""RadioFisher's residual foreground power, the reference of tests/test_foreground.py.

    python -I tools/foreground_reference.py RADIOFISHER OUT.json

RADIOFISHER is a checkout of RadioFisher at commit fe25f96 (philbull/RadioFisher, also the master of
sjforeman/RadioFisher); its radiofisher/ folder is loaded as a package without running its __init__. The script
calls RadioFisher's own baofisher.Cfg with its foreground components (radiofisher.experiments.foregrounds) and
its default epsilon_fg (radiofisher.experiments.SURVEY) at two redshifts and nine transverse wavenumbers, q = 0
included. It needs numpy, scipy and matplotlib (RadioFisher imports pylab); scipy.misc, which SciPy >= 1.14 lacks
and Cfg does not use, is stubbed.
"""

import json
import sys
import types
from pathlib import Path

import numpy as np
import scipy

reference, out = (Path(a) for a in sys.argv[1:3])
sys.modules["scipy.misc"] = types.SimpleNamespace(derivative=None)
package = types.ModuleType("radiofisher")
package.__path__ = [str(reference / "radiofisher")]
sys.modules["radiofisher"] = package
import radiofisher.baofisher as bf
from radiofisher import experiments

q = np.array([0.0, 1.0, 10.0, 42.5, 100.0, 425.0, 1000.0, 4250.0, 10000.0])  # r k_perp
y = np.full_like(q, 100.0)  # r_nu k_par; C_F does not depend on it
record = {
    "note": (
        "RadioFisher's baofisher.Cfg [mK^2] at commit fe25f96, with its foregrounds and epsilon_fg, made by "
        f"tools/foreground_reference.py with numpy {np.__version__} and scipy {scipy.__version__}"
    ),
    "foregrounds": experiments.foregrounds,
    "epsilon_fg": experiments.SURVEY["epsilon_fg"],
    "nu_line": experiments.SURVEY["nu_line"],
    "q": q.tolist(),
    "y": y.tolist(),
    "z": {},
}
for z in (0.8, 1.4):
    cosmo = {"z": z, "foregrounds": experiments.foregrounds}
    expt = {"nu_line": experiments.SURVEY["nu_line"], "epsilon_fg": experiments.SURVEY["epsilon_fg"]}
    record["z"][str(z)] = bf.Cfg(q, y, cosmo, expt).tolist()
out.write_text(json.dumps(record, indent=1) + "\n")
