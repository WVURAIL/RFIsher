"""Nominal HIRAX: the planned 1024-dish array, a 32 x 32 grid of 6 m dishes observing 400 to 800 MHz.

These values are nominal. They are not the design of record of the HIRAX
collaboration, and no HIRAX forecast of its own is reproduced here.

    dishes    1024 dishes of 6 m, the final array (Crichton et al. 2022,
              JATIS 8, 011019, arXiv:2109.13755: Table 1 gives 6 m and the
              initial 256-dish array, the abstract the final 1024; Newburgh et
              al. 2016, SPIE 9906, 99065X, arXiv:1607.02059, Table 1)
    layout    32 x 32 square grid, 7 m apart each way (Newburgh et al. 2016,
              Table 1: "32x32 square grid, 7 m spacing"; Crichton et al. 2022
              require a regular grid but give no spacing). Every grid point is
              filled; baselines shorter than one dish diameter are dropped
    band      400 to 800 MHz in 1024 channels of 390 kHz (Crichton et al.
              2022, Table 1)
    T_sys     50 K at every frequency, the target system temperature
              (Crichton et al. 2022, Table 1), as the total (sky included)
    sky       15,000 deg^2 (Crichton et al. 2022, Section 3.1: about 15,000
              deg^2 from declinations -60 to 0 deg)
    effic     0.7, the forecast's default aperture efficiency, which is the
              requirement of Crichton et al. 2022, Section 4

No published value. The layout of the initial 256-dish array is not
published, so the entry is the full 1024-dish array, whose grid is. The 50 K
is a target, not a measurement. RadioFisher's HIRAX (philbull/RadioFisher,
radiofisher/experiments.py) has the same dishes and band; its 50 K is the receiver, to which it adds
the sky, where this entry's 50 K is the total. It takes 2 pi
sr of sky where this entry takes the published 15,000 deg^2, and it reads a
baseline file of its own.

Time. The retained time is telescopes.SURVEY's, one Julian year, as for every
telescope, so the limits compare with CHIME's and CHORD's. HIRAX plans four
years at about 50% observing efficiency (Crichton et al. 2022, Section 3.1),
about two years of data; give experiment(hours=...) for that.

HIRAX has no survey bins here, so its channel table fits s_NL on each channel
alone (--damping local).

Baseline table. nd_HIRAX.dat spreads every pair at least one dish diameter
long over the uv coverage of its two apertures, a disc of radius one diameter
(baselines.aperture_density), on bins of 0.5 m from zero to two empty bins
beyond the coverage of the longest baseline. Counted at their lengths alone
(baselines.grid_density), the 7 m grid's baselines would leave most narrow
bins empty and the forecast would give the modes there no weight; spread over
the aperture, no bin inside the array is empty and the limits do not depend
on the bin width (tests/test_telescopes.py). The forecast starts the table at
one dish diameter (radiofisher.prepare_bin), as RadioFisher does for dishes.
"""

import math
from importlib import resources
from pathlib import Path

import numpy as np

from . import baselines
from .temperature import SystemTemperature

ROWS = COLUMNS = 32
SPACING_M = 7.0  # both ways
DISH_DIAMETER_M = 6.0
LAYOUT = {
    "rows": ROWS,
    "columns": COLUMNS,
    "row_spacing_m": SPACING_M,
    "column_spacing_m": SPACING_M,
    "min_baseline_m": DISH_DIAMETER_M,  # baselines shorter than a dish are dropped
}
BIN_WIDTH_M = 0.5  # a twelfth of the aperture coverage's 6 m radius; the limits do not depend on it
FILE = "nd_HIRAX.dat"

T_SYS_K = 50  # target system temperature [K]
BAND_LOW_MHZ, BAND_HIGH_MHZ = 400.0, 800.0
CHANNELS = 1024  # frequency channels across the band
SKY_AREA_DEG2 = 15_000


def table_file() -> Path:
    """The baseline table (every pair at least one dish diameter long, spread over the aperture)."""
    return Path(str(resources.files("rfisher.data").joinpath(FILE)))


def longest_baseline_m() -> float:
    """The grid's diagonal [m]."""
    return math.hypot((ROWS - 1) * SPACING_M, (COLUMNS - 1) * SPACING_M)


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
HIRAX = {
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
