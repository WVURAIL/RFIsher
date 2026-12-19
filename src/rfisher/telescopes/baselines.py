"""Baseline density of a filled rectangular grid of receivers, in the table format the forecast reads.

The density n(d) counts unordered receiver pairs per square meter of the
baseline plane, in uniform bins of baseline length d [m] that start at zero:
a histogram of pair lengths divided by 2 pi d dd. A table has two columns,
d at the bin centers and n(d). The forecast converts it to n(x),
x = u / nu = d / (c / 1 MHz), at its own speed of light
(radiofisher.load_baseline_density), so no speed of light is fixed in the
tables.

A layout is a dict of the keyword arguments of grid_density (rows, columns
and their spacings, and for dishes min_baseline_m); telescopes/chime.py and
telescopes/chord.py hold theirs.
"""

import os
from pathlib import Path

import numpy as np
from numpy.typing import ArrayLike


def grid_density(
    d: ArrayLike,
    rows: int,
    columns: int,
    row_spacing_m: float,
    column_spacing_m: float,
    inter_row_only: bool = False,
    min_baseline_m: float = 0.0,
) -> np.ndarray:
    """n(d) [m^-2] of a filled rectangular grid of receivers at the supplied bin centers d [m].

    The grid has ``rows`` lines of ``columns`` receivers. For a cylinder array a
    row is one cylinder, and ``inter_row_only`` drops the pairs on one cylinder.
    Baselines shorter than ``min_baseline_m``, such as those below a dish
    diameter, are dropped. The bins are uniform and start at zero: d must be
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
    if not np.isfinite(min_baseline_m) or min_baseline_m < 0:
        raise ValueError("min_baseline_m must be finite and nonnegative")
    edges = np.r_[d - width / 2, d[-1] + width / 2]
    e = np.arange(-(rows - 1), rows)
    n = np.arange(-(columns - 1), columns)
    row_offset, column_offset = np.meshgrid(e, n, indexing="ij")
    pairs = np.outer(rows - np.abs(e), columns - np.abs(n)).astype(float)  # ordered pairs per offset
    length = np.hypot(row_offset * row_spacing_m, column_offset * column_spacing_m)
    keep = (length > 0) & (length >= min_baseline_m)
    if inter_row_only:
        keep &= row_offset != 0
    counts, _ = np.histogram(length[keep], bins=edges, weights=pairs[keep])
    if counts.sum() != pairs[keep].sum():
        raise ValueError("the bins must hold every baseline")
    return counts / (2 * np.pi * d * width) / 2


def build(path: str | os.PathLike, d: ArrayLike, layout: dict, inter_row_only: bool = False) -> Path:
    """Write the density of ``layout`` (grid_density's keyword arguments) at the bin centers d [m] to ``path``.

    Compare the result with a packaged table rather than writing over it.
    """
    path = Path(path)
    np.savetxt(path, np.c_[d, grid_density(d, **layout, inter_row_only=inter_row_only)])
    return path


APERTURE_SAMPLES = 120  # kernel samples per dish diameter, each way (aperture_density)


def aperture_kernel(
    dish_diameter_m: float, samples: int = APERTURE_SAMPLES
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The uv coverage of one dish pair about its baseline: points (x, y) [m] and weights that sum to one.

    A pair of dishes of diameter D measures the uv plane over the autocorrelation of their apertures, a disc of
    radius D about the baseline. For uniform illumination it is (2/pi)(arccos s - s sqrt(1 - s^2)) at s = r / D
    (the optical transfer function of a circular pupil), sampled here at the centers of a square grid of
    ``samples`` cells per D.
    """
    if not np.isfinite(dish_diameter_m) or dish_diameter_m <= 0:
        raise ValueError("the dish diameter must be finite and positive")
    step = 2 * dish_diameter_m / samples
    axis = (np.arange(samples) + 0.5) * step - dish_diameter_m
    x, y = (a.ravel() for a in np.meshgrid(axis, axis, indexing="ij"))
    s = np.hypot(x, y) / dish_diameter_m
    inside = s < 1
    x, y, s = x[inside], y[inside], s[inside]
    weight = np.arccos(s) - s * np.sqrt(1 - s**2)
    return x, y, weight / weight.sum()


def aperture_density(
    d: ArrayLike,
    rows: int,
    columns: int,
    row_spacing_m: float,
    column_spacing_m: float,
    dish_diameter_m: float,
    min_baseline_m: float | None = None,
) -> np.ndarray:
    """n(d) [m^-2] of a filled grid of dishes, every baseline spread over the uv coverage of its two apertures.

    grid_density counts a baseline at its length alone. On a regular grid that leaves most narrow bins empty
    between the grid's discrete lengths, and the forecast gives the modes there no weight, so the result
    depends on the bin width. Here each pair of dishes covers the disc of radius one dish diameter about its
    baseline (aperture_kernel), as it does on the sky, and the table counts the share of that disc in each
    annulus of the bins. Every pair is counted once: the table holds every pair at least ``min_baseline_m``
    long (by default one dish diameter), and their coverage reaches to one diameter past the longest baseline.
    The bins are uniform and start at zero (d at their centers), as in grid_density.
    """
    min_baseline_m = dish_diameter_m if min_baseline_m is None else min_baseline_m
    d = np.asarray(d, dtype=float)
    grid_density(d, rows, columns, row_spacing_m, column_spacing_m, min_baseline_m=min_baseline_m)  # checks d, layout
    width = d[1] - d[0]
    edges = np.r_[d - width / 2, d[-1] + width / 2]
    e = np.arange(rows)
    n = np.arange(columns)
    row_offset, column_offset = np.meshgrid(e, n, indexing="ij")
    # ordered pairs at each offset |e|, |n|: the four sign combinations share one length
    pairs = np.outer((rows - e) * np.where(e > 0, 2, 1), (columns - n) * np.where(n > 0, 2, 1)).astype(float)
    length = np.hypot(row_offset * row_spacing_m, column_offset * column_spacing_m)
    keep = (length > 0) & (length >= min_baseline_m)
    lengths, index = np.unique(length[keep], return_inverse=True)
    weights = np.bincount(index, weights=pairs[keep])
    if lengths[-1] + dish_diameter_m > edges[-1]:
        raise ValueError("the bins must reach one dish diameter past the longest baseline")
    x, y, kernel = aperture_kernel(dish_diameter_m)
    counts = np.zeros(d.size)
    for b, w in zip(lengths, weights, strict=True):  # the coverage is round, so only the length matters
        counts += w * np.histogram(np.hypot(b + x, y), bins=edges, weights=kernel)[0]
    if not np.isclose(counts.sum(), weights.sum(), rtol=1e-12):
        raise ValueError("the bins must hold every baseline's coverage")
    return counts / (2 * np.pi * d * width) / 2


def build_aperture(path: str | os.PathLike, d: ArrayLike, layout: dict, dish_diameter_m: float) -> Path:
    """Write the aperture-spread density of ``layout`` (aperture_density) at the bin centers d [m] to ``path``."""
    path = Path(path)
    np.savetxt(path, np.c_[d, aperture_density(d, **layout, dish_diameter_m=dish_diameter_m)])
    return path
