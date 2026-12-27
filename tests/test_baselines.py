"""The baseline density: rebuilt from the layout, the inter-cylinder copy the table uses, and both density tables
and their receiver-pair counts from the CHIME geometry."""

import numpy as np
import pytest

from rfisher import telescopes
from rfisher.science.bao import radiofisher as rf
from rfisher.telescopes import baselines, chime


def test_the_all_pair_table_is_radiofishers_density_in_meters():
    """The CHIME Overview pipeline's table (in x, made with c = 300000 km/s, 300 m per unit x) holds the same density in
    the same bins: at that speed of light the meter table loads to it within rounding."""
    from rfisher.science.bao import validation

    ours = rf.load_baseline_density(chime.all_file(), validation.PUBLISHED_LIGHT_SPEED_KM_S)
    theirs = rf.load_interferom_file(validation.PUBLISHED_DENSITY)
    np.testing.assert_allclose(ours.x, theirs.x, rtol=1e-15, atol=0)
    np.testing.assert_allclose(ours.y, theirs.y, rtol=1e-14, atol=0)


def test_the_packaged_density_is_the_inter_cylinder_build():
    d, n = np.loadtxt(chime.inter_file()).T
    np.testing.assert_allclose(n, chime.density(d, inter_only=True), rtol=1e-12)
    width = d[1] - d[0]
    # fmt: off
    assert (n * 2 * np.pi * d * width).sum() == pytest.approx(6 * 256 ** 2, rel=1e-14)   # 6 cylinder pairs
    assert not n[d < 21.9].any()                                                         # nothing shorter than 22 m
    # fmt: on


def test_the_table_uses_inter_cylinder_baselines_and_the_overview_all():
    assert telescopes.experiment()["n(d)"] == str(chime.inter_file())
    assert telescopes.experiment(baselines="all")["n(d)"] == str(chime.all_file())


def test_the_writer_rebuilds_the_packaged_densities(tmp_path):
    written = chime.build(tmp_path / "inter.dat", tmp_path / "all.dat")
    assert written == (tmp_path / "inter.dat", tmp_path / "all.dat")
    np.testing.assert_array_equal(np.loadtxt(written[0]), np.loadtxt(chime.inter_file()))
    np.testing.assert_array_equal(np.loadtxt(written[1]), np.loadtxt(chime.all_file()))


def test_the_sequential_map_runs_white_to_blue():
    from matplotlib.colors import to_rgb

    from rfisher import wvu_palette as wvu

    cmap = wvu.sequential_cmap()
    lightness = [sum(cmap(x)[:3]) for x in (0.0, 0.5, 1.0)]
    assert lightness[0] > lightness[1] > lightness[2]
    assert cmap(0.0)[:3] == pytest.approx(to_rgb(wvu.NOT_QUITE_WHITE))
    assert cmap(1.0)[:3] == pytest.approx(to_rgb(wvu.BLUE))


@pytest.mark.parametrize("inter_only", [False, True])
def test_density_matches_table_and_pair_count(inter_only):
    path = chime.inter_file() if inter_only else chime.all_file()
    d, expected = np.loadtxt(path).T
    got = chime.density(d, inter_only=inter_only)
    np.testing.assert_allclose(got, expected, rtol=1e-14, atol=1e-14)
    pairs = np.sum(got * 2 * np.pi * d * (d[1] - d[0]))
    assert pairs == pytest.approx(393216 if inter_only else 523776)


@pytest.mark.parametrize("inter_only", [False, True])
def test_build_to_explicit_path(tmp_path, inter_only):
    path = baselines.build(tmp_path / "density.dat", chime.bin_centers_m(), chime.LAYOUT, inter_row_only=inter_only)
    assert path.read_bytes() == (chime.inter_file() if inter_only else chime.all_file()).read_bytes()


@pytest.mark.parametrize("d", [[0.5, 1.5, 3.0], [1.0, 2.0, 3.0], [0.5], [0.5, np.nan], [[0.5, 1.5]]])
def test_bins_must_be_uniform_and_start_at_zero(d):
    with pytest.raises(ValueError, match="bin"):
        baselines.grid_density(np.array(d), 2, 2, 5.0, 5.0)


def test_the_bins_must_hold_every_baseline():
    with pytest.raises(ValueError, match="every baseline"):
        baselines.grid_density(np.array([0.5, 1.5]), 2, 2, 5.0, 5.0)


def test_a_meter_table_converts_to_x_at_the_speed_of_light(tmp_path):
    """x = d / (c / 1 MHz) and n(x) = n(d) (c / 1 MHz)^2: the pair count under 2 pi x n(x) dx is unchanged."""
    path = tmp_path / "nd.dat"
    np.savetxt(path, np.c_[[0.5, 1.5, 2.5], [0.0, 2.0, 1.0]])
    for light_speed in (300000.0, 299792.458):
        length = light_speed * 1e3 / 1e6
        nx = rf.load_baseline_density(path, light_speed)
        np.testing.assert_allclose(nx.x, np.array([0.5, 1.5, 2.5]) / length, rtol=1e-15)
        np.testing.assert_allclose(nx.y, np.array([0.0, 2.0, 1.0]) * length**2, rtol=1e-15)


@pytest.mark.parametrize(
    "geometry",
    [
        {"rows": 0},
        {"columns": 2.5},
        {"rows": True},
        {"row_spacing_m": -1.0},
        {"column_spacing_m": 0.0},
        {"row_spacing_m": np.nan},
    ],
)
def test_invalid_grid_geometry_is_refused(geometry):
    layout = {"rows": 2, "columns": 2, "row_spacing_m": 5.0, "column_spacing_m": 5.0} | geometry
    with pytest.raises(ValueError):
        baselines.grid_density((np.arange(40) + 0.5) * 0.25, **layout)


def test_a_single_row_needs_no_row_spacing():
    d = (np.arange(40) + 0.5) * 0.25
    assert baselines.grid_density(d, 1, 4, 0.0, 1.0).sum() > 0


@pytest.mark.parametrize(
    "rows", [[[0.2, 1.0], [0.1, 1.0]], [[0.1, 1.0], [0.2, -1.0]], [[0.1, 1.0], [0.2, np.nan]], [[0.1, 1.0]]]
)
def test_invalid_density_files_are_refused(tmp_path, rows):
    path = tmp_path / "nx.dat"
    np.savetxt(path, np.array(rows))
    with pytest.raises(ValueError, match="baseline density"):
        rf.load_interferom_file(str(path))
    with pytest.raises(ValueError, match="baseline density"):
        rf.load_baseline_density(str(path))


def test_build_needs_an_output_path():
    with pytest.raises(TypeError):
        baselines.build()


def test_the_aperture_kernel_is_the_pupil_autocorrelation():
    x, y, w = baselines.aperture_kernel(6.0)
    r = np.hypot(x, y)
    assert w.sum() == pytest.approx(1.0, rel=1e-14) and r.max() < 6.0 and (w > 0).all()
    assert w[r < 1].mean() > w[r > 5].mean()  # peaked on the baseline, zero at one diameter
    assert np.average(x, weights=w) == pytest.approx(0.0, abs=1e-12)
    with pytest.raises(ValueError, match="dish diameter"):
        baselines.aperture_kernel(0.0)


def test_aperture_density_keeps_every_pair_and_fills_the_bins():
    """Each pair is counted once, spread over one dish diameter about its length, so no bin inside the array
    is empty, where the point count leaves gaps between the grid's lengths."""
    layout = {"rows": 4, "columns": 5, "row_spacing_m": 7.0, "column_spacing_m": 7.0, "min_baseline_m": 6.0}
    d = (np.arange(90) + 0.5) * 0.5
    spread = baselines.aperture_density(d, **layout, dish_diameter_m=6.0)
    point = baselines.grid_density(d, **layout)
    width = d[1] - d[0]
    pairs = 20 * 19 / 2
    for n in (spread, point):
        assert (n * 2 * np.pi * d * width).sum() == pytest.approx(pairs, rel=1e-12)
    inside = (d > 6) & (d < np.hypot(21, 28))
    assert (spread[inside] > 0).all() and (point[inside] == 0).any()
    assert not spread[d > np.hypot(21, 28) + 6].any()  # nothing beyond the coverage of the longest pair
    with pytest.raises(ValueError, match="one dish diameter past the longest baseline"):
        baselines.aperture_density(d[:80], **layout, dish_diameter_m=6.0)


def test_a_small_aperture_tends_to_the_point_count():
    """On bins much wider than the dish, spreading moves almost no pair out of its bin."""
    layout = {"rows": 3, "columns": 3, "row_spacing_m": 60.0, "column_spacing_m": 60.0}  # no length near a bin edge
    d = (np.arange(3) + 0.5) * 100.0
    spread = baselines.aperture_density(d, **layout, dish_diameter_m=0.01, min_baseline_m=0.0)
    np.testing.assert_allclose(spread, baselines.grid_density(d, **layout), rtol=1e-12)
