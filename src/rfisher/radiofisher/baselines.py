# Part of rfisher.radiofisher, derived from RadioFisher (P. Bull and P. G. Ferreira, 2013-2014) and modified
# (see NOTICE). Licensed under the Academic Free License version 3.0 (LICENSE in this directory).
"""Baseline density of CHIME from the array layout.

The density n(x) = n(u) nu[MHz]**2 counts unordered feed pairs, with
x = baseline_length / 300 m under the forecast light-speed convention.
The inter-cylinder and all-baseline selections share one geometry.

The forecast interpolates a table linearly between its bin centers
(baofisher.load_interferom_file). The shortest inter-cylinder pair is 22 m,
but the last empty bin center of nx_CHIME_inter.dat is at 21.7066 m and the
first occupied one at 22.0595 m, so the interpolated density starts at
21.7066 m. Under 2 pi x n(x) dx the interpolant holds 393,213.0 pair
equivalents (393,216 pairs in the table), of which 5,421.0 (1.379%) lie below
22 m. This is a convention of the continuous model, not a count of physical
pairs.
"""
import os
from pathlib import Path

import numpy as np
import scipy.constants
from numpy.typing import ArrayLike

from . import chime
from .units import FORECAST_LIGHT_SPEED_KM_S

CYLINDERS, CYLINDER_SPACING_M = 4, 22.0
FEEDS, FEED_SPACING_M = 256, 0.3048
METERS_PER_X = FORECAST_LIGHT_SPEED_KM_S / scipy.constants.kilo   # x = d / 300 m, RadioFisher's speed of light
INTER_FILE = "nx_CHIME_inter.dat"   # the inter-cylinder table's name; RFIsher ships it (rfisher.baselines)


def radiofisher_file() -> Path:
    """RadioFisher's CHIME density: every pair of feeds."""
    return Path(chime.CHIME["n(x)"])


def grid_density(x: ArrayLike, rows: int, columns: int, row_spacing_m: float, column_spacing_m: float,
                 inter_row_only: bool = False) -> np.ndarray:
    """n(x) of a filled rectangular grid of receivers at the supplied bin centers x.

    The grid has ``rows`` lines of ``columns`` receivers. For a cylinder array a
    row is one cylinder, and ``inter_row_only`` drops the pairs on one cylinder.
    The bins are uniform and start at zero: x must be
    the centers (i + 1/2) dx of at least two bins.
    """
    x = np.asarray(x, dtype=float)
    if x.ndim != 1 or x.size < 2 or not np.isfinite(x).all():
        raise ValueError("x must hold at least two finite bin centers")
    dx = x[1] - x[0]
    if not dx > 0 or np.any(np.abs(np.diff(x) - dx) > 1e-9 * dx) or abs(x[0] - dx / 2) > 1e-9 * dx:
        raise ValueError("x must be the centers of uniform bins that start at zero")
    for count, spacing, label in ((rows, row_spacing_m, "row"), (columns, column_spacing_m, "column")):
        if isinstance(count, (bool, np.bool_)) or not isinstance(count, (int, np.integer)) or count < 1:
            raise ValueError(f"the {label} count must be a positive integer")
        if not np.isfinite(spacing) or spacing < 0 or (count > 1 and spacing == 0):
            raise ValueError(f"the {label} spacing must be finite, and positive for more than one {label}")
    edges = np.r_[x - dx / 2, x[-1] + dx / 2]
    e = np.arange(-(rows - 1), rows)
    n = np.arange(-(columns - 1), columns)
    row_offset, column_offset = np.meshgrid(e, n, indexing="ij")
    pairs = np.outer(rows - np.abs(e), columns - np.abs(n)).astype(float)   # ordered pairs per offset
    d = np.hypot(row_offset * row_spacing_m, column_offset * column_spacing_m) / METERS_PER_X
    keep = d > 0
    if inter_row_only:
        keep &= row_offset != 0
    counts, _ = np.histogram(d[keep], bins=edges, weights=pairs[keep])
    return counts / (2 * np.pi * x * dx) / 2


def density(x: ArrayLike, inter_only: bool = True) -> np.ndarray:
    """Compute the CHIME n(x) from the array layout at the supplied bin centers x.

    The bins are uniform and start at zero.
    """
    return grid_density(x, CYLINDERS, FEEDS, CYLINDER_SPACING_M, FEED_SPACING_M, inter_row_only=inter_only)


def build(path: str | os.PathLike) -> Path:
    """Write the inter-cylinder density on RadioFisher's grid to ``path``.

    Compare the result with rfisher.baselines.inter_file() rather than
    writing over the packaged table.
    """
    x = np.loadtxt(radiofisher_file())[:, 0]
    path = Path(path)
    np.savetxt(path, np.c_[x, density(x, inter_only=True)])
    return path
