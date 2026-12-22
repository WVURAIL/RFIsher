"""Nominal CHORD: a 22 x 24 grid of 6 m dishes observing 300 to 1500 MHz.

These values are nominal. They are not the design of record of the CHORD
collaboration, and no CHORD forecast of its own is reproduced here.

    layout    22 x 24 grid of 6 m dishes, 6.3 m apart east-west and 8.5 m
              north-south (arXiv:2607.24903 v2, Table 1 and Fig. 1), every
              grid point filled (528 dishes); baselines shorter than one dish
              diameter are dropped
    band      300 to 1500 MHz in 6144 channels (Hopkins et al. 2026, ApJ 1008, 136)
    T_sys     30 K at every frequency (arXiv:2607.24903 v2, Table 1)
    sky       13,200 deg^2, the maximum survey footprint of arXiv:2607.24903
              v2 (Table 1): declinations +20 to +80 degrees, the range of
              the dish elevations (its Sec. 2)
    dish      effective area 0.7 pi (D/2)^2 = 19.8 m^2 and field of view
              lambda / D, the backend's values for every dish array
              (radiofisher.py)

The design has 512 dishes on a 22 x 24 grid that is not fully populated
(Hopkins et al. 2026, ApJ 1008, 136; arXiv:2607.24903); which points are
empty is not given, so every point is filled here (528 dishes, 3% more).

The sky between declinations +20 and +80 degrees is 2 pi (sin 80 - sin 20) sr
= 13,258 deg^2 at any observing frequency. CHIME's forecast takes 31,000
deg^2, more than these dishes reach; a telescope file with that area
(docs/EXAMPLES.md) compares the two arrays at equal area.

The dish differs from the published specification, which arXiv:2607.24903 v2
(Table 1 and Sec. 2) gives at 1420 MHz for its galaxy survey: 50% illumination
efficiency, 14 m^2, with a primary beam of 1.2 lambda / D.

The survey settings shared by every telescope (the retained time, the 21 cm
line, k_NL,0) are telescopes.SURVEY. CHORD has no survey bins here, so its
channel table fits s_NL on each channel alone (--damping local).

Baseline table. nd_CHORD.dat spreads every pair at least one dish diameter
long over the uv coverage of its two apertures, a disc of radius one diameter
(baselines.aperture_density), on bins of 300/850 m from zero to two empty
bins beyond the coverage of the longest baseline. Counted at their lengths
alone (baselines.grid_density), the grid's baselines leave 302 of the 652
bins between 6 and 236 m empty, the forecast gives the modes there no weight,
and the limits move with the bin width; spread over the aperture, no bin
inside the array is empty and the limits do not depend on the bin width
(tests/test_telescopes.py). The forecast starts the table at one dish
diameter (radiofisher.prepare_bin), as RadioFisher does for dishes.
"""

import math
from importlib import resources
from pathlib import Path

import numpy as np

from . import baselines
from .temperature import SystemTemperature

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
BIN_WIDTH_M = 300 / 850  # CHIME's bins (chime.py); the limits do not depend on it
FILE = "nd_CHORD.dat"

T_SYS_K = 30  # system temperature [K]
BAND_LOW_MHZ, BAND_HIGH_MHZ = 300.0, 1500.0
CHANNELS = 6144  # frequency channels across the band
SKY_AREA_DEG2 = 13_200  # maximum survey footprint (arXiv:2607.24903 v2, Table 1)


def table_file() -> Path:
    """The baseline table (every pair at least one dish diameter long, spread over the aperture)."""
    return Path(str(resources.files("rfisher.data").joinpath(FILE)))


def longest_baseline_m() -> float:
    """The grid's diagonal [m]."""
    return math.hypot((ROWS - 1) * ROW_SPACING_M, (COLUMNS - 1) * COLUMN_SPACING_M)


def bin_centers_m(width: float = BIN_WIDTH_M) -> np.ndarray:
    """The centers (i + 1/2) width of the bins, to two empty bins beyond the longest baseline's coverage [m]."""
    reach = longest_baseline_m() + DISH_DIAMETER_M
    return (np.arange(math.ceil(reach / width) + 2) + 0.5) * width


def build(path=None, width: float = BIN_WIDTH_M) -> Path:
    """Regenerate the baseline table from the layout (by default over the packaged file), on bins of ``width``."""
    return baselines.build_aperture(
        table_file() if path is None else path, bin_centers_m(width), LAYOUT, DISH_DIAMETER_M
    )


# The telescope as the forecast reads it (radiofisher.prepare_bin); telescopes.SURVEY completes it
CHORD = {
    "mode": "idish",  # dish interferometer
    "Ndish": ROWS * COLUMNS,  # dishes, every grid point filled
    "Nbeam": 1,
    "Ddish": DISH_DIAMETER_M,  # dish diameter [m]
    "Tsys_tot(z)": SystemTemperature(T_SYS_K),  # total system temperature, a function of z [mK]
    "survey_dnutot": BAND_HIGH_MHZ - BAND_LOW_MHZ,  # bandwidth of the whole survey [MHz]
    "survey_numax": BAND_HIGH_MHZ,  # top of the survey band [MHz]
    "dnu": (BAND_HIGH_MHZ - BAND_LOW_MHZ) / CHANNELS,  # channel width [MHz]
    "Sarea": SKY_AREA_DEG2 * np.radians(1.0) ** 2,  # survey area [rad^2]
    "n(d)": str(table_file()),
}


if __name__ == "__main__":  # pragma: no cover
    print(build())
