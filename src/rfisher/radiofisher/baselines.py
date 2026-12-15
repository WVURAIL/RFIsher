# Part of rfisher.radiofisher, derived from RadioFisher (P. Bull and P. G. Ferreira, 2013-2014) and modified
# (see NOTICE). Licensed under the Academic Free License version 3.0 (LICENSE in this directory).
"""Baseline density of CHIME from the array layout.

The density n(d) counts unordered feed pairs per square meter of the
baseline plane, in uniform bins of baseline length d [m] that start at zero.
The forecast converts it to n(x), x = u / nu = d / (c / 1 MHz), at its own
speed of light (baofisher.load_baseline_density), so no speed of light is
fixed in the tables. The inter-cylinder and all-baseline selections share
one geometry and one set of bins: the 289 bins of RadioFisher's CHIME table
(nx_CHIME_800.dat), 0.3529521579332808 m wide (its bin width in x,
1.176507193110936e-3 MHz^-1, times the 300 m per unit x of the speed of
light it was made with).

The forecast interpolates a table linearly between its bin centers. The
shortest inter-cylinder pair is 22 m, but the last empty bin center of the
inter-cylinder table is at 21.7066 m and the first occupied one at
22.0595 m, so the interpolated density starts at 21.7066 m. Under
2 pi d n(d) dd the interpolant holds 393,213.0 pair equivalents (393,216
pairs in the table), of which 5,421.0 (1.379%) lie below 22 m. This is a
convention of the continuous model, not a count of physical pairs.
"""
import os
from pathlib import Path

import numpy as np
from numpy.typing import ArrayLike

CYLINDERS, CYLINDER_SPACING_M = 4, 22.0
FEEDS, FEED_SPACING_M = 256, 0.3048
BINS, BIN_WIDTH_M = 289, 0.3529521579332808   # RadioFisher's bins in meters (above)
INTER_FILE = "nd_CHIME_inter.dat"   # the inter-cylinder table's name; RFIsher ships it (rfisher.baselines)
ALL_FILE = Path(__file__).parents[1] / "data" / "nd_CHIME_all.dat"   # every pair, CHIME's default (chime.py)


def bin_centers_m() -> np.ndarray:
    """The centers (i + 1/2) BIN_WIDTH_M of the tables' bins [m]."""
    return (np.arange(BINS) + 0.5) * BIN_WIDTH_M


def grid_density(d: ArrayLike, rows: int, columns: int, row_spacing_m: float, column_spacing_m: float,
                 inter_row_only: bool = False) -> np.ndarray:
    """n(d) [m^-2] of a filled rectangular grid of receivers at the supplied bin centers d [m].

    The grid has ``rows`` lines of ``columns`` receivers. For a cylinder array a
    row is one cylinder, and ``inter_row_only`` drops the pairs on one cylinder.
    The bins are uniform and start at zero: d must be
    the centers (i + 1/2) dd of at least two bins.
    """
    d = np.asarray(d, dtype=float)
    if d.ndim != 1 or d.size < 2 or not np.isfinite(d).all():
        raise ValueError("d must hold at least two finite bin centers")
    width = d[1] - d[0]
    if not width > 0 or np.any(np.abs(np.diff(d) - width) > 1e-9 * width) or abs(d[0] - width / 2) > 1e-9 * width:
        raise ValueError("d must be the centers of uniform bins that start at zero")
    for count, spacing, label in ((rows, row_spacing_m, "row"), (columns, column_spacing_m, "column")):
        if isinstance(count, (bool, np.bool_)) or not isinstance(count, (int, np.integer)) or count < 1:
            raise ValueError(f"the {label} count must be a positive integer")
        if not np.isfinite(spacing) or spacing < 0 or (count > 1 and spacing == 0):
            raise ValueError(f"the {label} spacing must be finite, and positive for more than one {label}")
    edges = np.r_[d - width / 2, d[-1] + width / 2]
    e = np.arange(-(rows - 1), rows)
    n = np.arange(-(columns - 1), columns)
    row_offset, column_offset = np.meshgrid(e, n, indexing="ij")
    pairs = np.outer(rows - np.abs(e), columns - np.abs(n)).astype(float)   # ordered pairs per offset
    length = np.hypot(row_offset * row_spacing_m, column_offset * column_spacing_m)
    keep = length > 0
    if inter_row_only:
        keep &= row_offset != 0
    counts, _ = np.histogram(length[keep], bins=edges, weights=pairs[keep])
    if counts.sum() != pairs[keep].sum():
        raise ValueError("the bins must hold every baseline")
    return counts / (2 * np.pi * d * width) / 2


def density(d: ArrayLike, inter_only: bool = True) -> np.ndarray:
    """Compute the CHIME n(d) [m^-2] from the array layout at the supplied bin centers d [m].

    The bins are uniform and start at zero.
    """
    return grid_density(d, CYLINDERS, FEEDS, CYLINDER_SPACING_M, FEED_SPACING_M, inter_row_only=inter_only)


def build(path: str | os.PathLike, inter_only: bool = True) -> Path:
    """Write the inter-cylinder (or, with inter_only False, the all-baseline) density to ``path``.

    Compare the result with the packaged table rather than writing over it.
    """
    d = bin_centers_m()
    path = Path(path)
    np.savetxt(path, np.c_[d, density(d, inter_only=inter_only)])
    return path
