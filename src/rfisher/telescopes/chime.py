"""CHIME as in the forecast of the CHIME Overview (CHIME Collaboration 2022, ApJS 261, 29, Appendix A).

The inputs are the as-built 4 x 256 cylinder geometry, T_sys = 55 K,
31000 deg^2, the 1024 channels of the 400 to 800 MHz band, and the
as-built baseline density n(d) of every feed pair, or of the inter-cylinder
pairs only (the default of the channel table). The survey settings shared by
every telescope (the retained time, the 21 cm line, k_NL,0) are
telescopes.SURVEY. S. Foreman's CHIME configuration for RadioFisher
(chime-update branch, chime2021/experiments_CHIME.py) chose the keys and the
layout values.

Baseline tables. The inter-cylinder and all-baseline selections share one
geometry and one set of bins: the 289 bins of the CHIME Overview
pipeline's table (nx_CHIME_800.dat, written by its
chime2021/process_chime_baselines.py), 0.3529521579332808 m wide (its bin width in x,
1.176507193110936e-3 MHz^-1, times the 300 m per unit x of the speed of
light it was made with). telescopes/baselines.py describes the format.

The forecast interpolates a table linearly between its bin centers. The
shortest inter-cylinder pair is 22 m, but the last empty bin center of the
inter-cylinder table is at 21.7066 m and the first occupied one at
22.0595 m, so the interpolated density starts at 21.7066 m. Under
2 pi d n(d) dd the interpolant holds 393,213.0 pair equivalents (393,216
pairs in the table), of which 5,421.0 (1.379%) lie below 22 m. This is a
convention of the continuous model, not a count of physical pairs.

Survey bins. SURVEY_Z_EDGES are the Overview's 15 redshift bins (Table 2):
the bins of the Overview reproduction (rfisher.science.bao.overview) and of the survey
prior on the damping (rfisher.science.bao.damping).
"""

from importlib import resources
from pathlib import Path

import numpy as np
from numpy.typing import ArrayLike

from . import baselines
from .temperature import SystemTemperature

CYLINDERS, CYLINDER_SPACING_M = 4, 22.0
FEEDS, FEED_SPACING_M = 256, 0.3048
LAYOUT = {
    "rows": CYLINDERS,  # one row per cylinder (baselines.grid_density)
    "columns": FEEDS,
    "row_spacing_m": CYLINDER_SPACING_M,
    "column_spacing_m": FEED_SPACING_M,
}
BINS, BIN_WIDTH_M = 289, 0.3529521579332808  # that table's bins in meters (above)
# fmt: off
INTER_FILE = "nd_CHIME_inter.dat"   # the inter-cylinder pairs, the channel table's default
ALL_FILE = "nd_CHIME_all.dat"       # every pair, as the Overview's forecast uses
# fmt: on

T_SYS_K = 55  # system temperature [K]
BAND_LOW_MHZ, BAND_HIGH_MHZ = 400.0, 800.0  # CHIME's band
CHANNELS = 1024  # frequency channels across the band
CYLINDER_WIDTH_M = 20.0

# The Overview's redshift bins (CHIME Collaboration 2022, Table 2)
SURVEY_Z_EDGES = (0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.04, 2.20, 2.355, 2.51)


def inter_file() -> Path:
    """The inter-cylinder table, the default forecast's."""
    return Path(str(resources.files("rfisher.data").joinpath(INTER_FILE)))


def all_file() -> Path:
    """The all-baseline table (every feed pair)."""
    return Path(str(resources.files("rfisher.data").joinpath(ALL_FILE)))


def bin_centers_m() -> np.ndarray:
    """The centers (i + 1/2) BIN_WIDTH_M of the tables' bins [m]."""
    return (np.arange(BINS) + 0.5) * BIN_WIDTH_M


def density(d: ArrayLike, inter_only: bool = True) -> np.ndarray:
    """Compute the CHIME n(d) [m^-2] from the array layout at the supplied bin centers d [m].

    The bins are uniform and start at zero.
    """
    return baselines.grid_density(d, **LAYOUT, inter_row_only=inter_only)


def build(inter_path=None, all_path=None) -> tuple[Path, Path]:
    """Regenerate both tables from the array layout (by default over the packaged files)."""
    inter_path = Path(inter_path) if inter_path is not None else inter_file()
    all_path = Path(all_path) if all_path is not None else all_file()
    d = bin_centers_m()
    return (
        baselines.build(inter_path, d, LAYOUT, inter_row_only=True),
        baselines.build(all_path, d, LAYOUT, inter_row_only=False),
    )


# The telescope as the forecast reads it (radiofisher.prepare_bin); telescopes.SURVEY completes it
CHIME = {
    "mode": "icyl",  # cylinder interferometer
    "Ndish": CYLINDERS * FEEDS,  # feeds (receivers)
    "Nbeam": 1,
    "Ncyl": CYLINDERS,  # cylinders
    "Ddish": CYLINDER_WIDTH_M,  # cylinder width [m]
    "cyl_area": CYLINDER_WIDTH_M * (FEEDS * FEED_SPACING_M),  # illuminated area of one cylinder [m^2]
    "Tsys_tot(z)": SystemTemperature(T_SYS_K),  # total system temperature, a function of z [mK]
    "survey_dnutot": BAND_HIGH_MHZ - BAND_LOW_MHZ,  # bandwidth of the whole survey [MHz]
    "survey_numax": BAND_HIGH_MHZ,  # top of the survey band [MHz]
    "dnu": (BAND_HIGH_MHZ - BAND_LOW_MHZ) / CHANNELS,  # channel width, 0.390625 MHz
    "Sarea": 31e3 * np.radians(1.0) ** 2,  # survey area [rad^2]
    "n(d)": str(all_file()),
}


if __name__ == "__main__":  # pragma: no cover
    print(*build())
