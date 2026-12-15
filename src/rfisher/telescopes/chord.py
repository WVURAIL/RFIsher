"""Nominal CHORD: a 22 x 24 grid of 6 m dishes observing 300 to 1500 MHz.

These values are nominal. They are not the design of record of the CHORD
collaboration, and no CHORD forecast of its own is reproduced here. The
configuration is the nominal CHORD of the WVURAIL fork of RadioFisher
(https://github.com/WVURAIL/RadioFisher, release 1.2.0, src/radiofisher/arrays.py):

    layout    22 x 24 grid of 6 m dishes, 6.3 m apart east-west and 8.5 m
              north-south, every grid point filled (the layout of the CHORD
              HI-galaxy forecasts, arXiv:2607.24903); baselines shorter than
              one dish diameter are dropped
    band      300 to 1500 MHz in 6144 channels (arXiv:2603.03520)
    T_sys     30 K at every frequency, an assumption of the fork
    sky       31,000 deg^2, the CHIME Overview's area, an assumption of the fork

The survey settings shared by every telescope (the retained time, the 21 cm
line, k_NL,0) are telescopes.SURVEY. CHORD has no survey bins here, so its
channel table fits s_NL on each channel alone (--damping local).

Baseline table. nd_CHORD.dat holds every pair at least one dish diameter long
(baselines.grid_density) on the fork's bins: 1/850 MHz^-1 in x, which is
300/850 m at the 300 m per unit x of the speed of light the fork used, from
zero to two empty bins beyond the longest baseline. It holds the fork's
nx_CHORD.dat in meters (n(d) = n(x) / (300 m)^2) except for the baselines of
exactly 102 m and 126 m, which lie on bin edges: rounding puts them in the
lower bin here and in the upper bin in the fork's table (4 of 671 bins).
The forecast starts the table at one dish diameter (radiofisher.prepare_bin),
as RadioFisher does for dishes and the fork's release 1.2.0 does not.
"""

import math
from importlib import resources
from pathlib import Path

import numpy as np
from scipy.constants import kilo

from . import baselines

ROWS, ROW_SPACING_M = 22, 6.3  # east-west
COLUMNS, COLUMN_SPACING_M = 24, 8.5  # north-south
DISH_DIAMETER_M = 6.0
LAYOUT = {
    "rows": ROWS,
    "columns": COLUMNS,
    "row_spacing_m": ROW_SPACING_M,
    "column_spacing_m": COLUMN_SPACING_M,
    "min_baseline_m": DISH_DIAMETER_M,  # baselines shorter than a dish are dropped
}
BIN_WIDTH_M = 300 / 850  # the fork's bins in meters (above)
FILE = "nd_CHORD.dat"

T_SYS_K = 30  # system temperature [K]
BAND_LOW_MHZ, BAND_HIGH_MHZ = 300.0, 1500.0
CHANNELS = 6144  # frequency channels across the band
SKY_AREA_DEG2 = 31_000


def table_file() -> Path:
    """The baseline table (every pair at least one dish diameter long)."""
    return Path(str(resources.files("rfisher.data").joinpath(FILE)))


def bin_centers_m() -> np.ndarray:
    """The centers (i + 1/2) BIN_WIDTH_M of the table's bins, to two empty bins beyond the longest baseline [m]."""
    span = math.hypot((ROWS - 1) * ROW_SPACING_M, (COLUMNS - 1) * COLUMN_SPACING_M)
    return (np.arange(math.ceil(span / BIN_WIDTH_M) + 2) + 0.5) * BIN_WIDTH_M


def build(path=None) -> Path:
    """Regenerate the baseline table from the layout (by default over the packaged file)."""
    return baselines.build(table_file() if path is None else path, bin_centers_m(), LAYOUT)


# The telescope as the forecast reads it (radiofisher.prepare_bin); telescopes.SURVEY completes it
CHORD = {
    "mode": "idish",  # dish interferometer
    "Ndish": ROWS * COLUMNS,  # dishes, every grid point filled
    "Nbeam": 1,
    "Ddish": DISH_DIAMETER_M,  # dish diameter [m]
    "Tsys_tot(z)": lambda z: T_SYS_K * kilo,  # total system temperature [mK]
    "survey_dnutot": BAND_HIGH_MHZ - BAND_LOW_MHZ,  # bandwidth of the whole survey [MHz]
    "survey_numax": BAND_HIGH_MHZ,  # top of the survey band [MHz]
    "dnu": (BAND_HIGH_MHZ - BAND_LOW_MHZ) / CHANNELS,  # channel width [MHz]
    "Sarea": SKY_AREA_DEG2 * np.radians(1.0) ** 2,  # survey area [rad^2]
    "n(d)": str(table_file()),
}


if __name__ == "__main__":  # pragma: no cover
    print(build())
