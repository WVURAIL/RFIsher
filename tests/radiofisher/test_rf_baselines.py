"""CHIME geometry reproduces both density tables and receiver-pair counts.

(Moved from RadioFisher's tests/test_baselines.py, release 1.2.0; Academic Free License 3.0,
see src/rfisher/radiofisher/NOTICE.)
"""
import numpy as np
import pytest

from rfisher import baselines as shipped
from rfisher.radiofisher import baofisher as bf
from rfisher.radiofisher import baselines


@pytest.mark.parametrize("inter_only", [False, True])
def test_density_matches_table_and_pair_count(inter_only):
    path = shipped.inter_file() if inter_only else baselines.ALL_FILE
    d, expected = np.loadtxt(path).T
    got = baselines.density(d, inter_only=inter_only)
    np.testing.assert_allclose(got, expected, rtol=1e-14, atol=1e-14)
    pairs = np.sum(got * 2 * np.pi * d * (d[1] - d[0]))
    assert pairs == pytest.approx(393216 if inter_only else 523776)


@pytest.mark.parametrize("inter_only", [False, True])
def test_build_to_explicit_path(tmp_path, inter_only):
    path = baselines.build(tmp_path / "density.dat", inter_only=inter_only)
    assert path.read_bytes() == (shipped.inter_file() if inter_only else baselines.ALL_FILE).read_bytes()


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
        nx = bf.load_baseline_density(path, light_speed)
        np.testing.assert_allclose(nx.x, np.array([0.5, 1.5, 2.5]) / length, rtol=1e-15)
        np.testing.assert_allclose(nx.y, np.array([0.0, 2.0, 1.0]) * length**2, rtol=1e-15)


@pytest.mark.parametrize("geometry", [{"rows": 0}, {"columns": 2.5}, {"rows": True}, {"row_spacing_m": -1.0},
                                      {"column_spacing_m": 0.0}, {"row_spacing_m": np.nan}])
def test_invalid_grid_geometry_is_refused(geometry):
    layout = {"rows": 2, "columns": 2, "row_spacing_m": 5.0, "column_spacing_m": 5.0} | geometry
    with pytest.raises(ValueError):
        baselines.grid_density((np.arange(40) + 0.5) * 0.25, **layout)


def test_a_single_row_needs_no_row_spacing():
    d = (np.arange(40) + 0.5) * 0.25
    assert baselines.grid_density(d, 1, 4, 0.0, 1.0).sum() > 0


@pytest.mark.parametrize("rows", [[[0.2, 1.0], [0.1, 1.0]], [[0.1, 1.0], [0.2, -1.0]], [[0.1, 1.0], [0.2, np.nan]],
                                  [[0.1, 1.0]]])
def test_invalid_density_files_are_refused(tmp_path, rows):
    path = tmp_path / "nx.dat"
    np.savetxt(path, np.array(rows))
    with pytest.raises(ValueError, match="baseline density"):
        bf.load_interferom_file(str(path))
    with pytest.raises(ValueError, match="baseline density"):
        bf.load_baseline_density(str(path))


def test_build_needs_an_output_path():
    with pytest.raises(TypeError):
        baselines.build()
