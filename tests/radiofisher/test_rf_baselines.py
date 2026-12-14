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
    path = shipped.inter_file() if inter_only else baselines.radiofisher_file()
    x, expected = np.loadtxt(path).T
    got = baselines.density(x, inter_only=inter_only)
    np.testing.assert_allclose(got, expected, rtol=1e-14, atol=1e-14)
    pairs = np.sum(got * 2 * np.pi * x * (x[1] - x[0]))
    assert pairs == pytest.approx(393216 if inter_only else 523776)


def test_build_to_explicit_path(tmp_path):
    path = baselines.build(tmp_path / "density.dat")
    assert path.read_bytes() == shipped.inter_file().read_bytes()


@pytest.mark.parametrize("x", [[0.5, 1.5, 3.0], [1.0, 2.0, 3.0], [0.5], [0.5, np.nan], [[0.5, 1.5]]])
def test_bins_must_be_uniform_and_start_at_zero(x):
    with pytest.raises(ValueError, match="bin"):
        baselines.grid_density(np.array(x), 2, 2, 5.0, 5.0)


@pytest.mark.parametrize("geometry", [{"rows": 0}, {"columns": 2.5}, {"rows": True}, {"row_spacing_m": -1.0},
                                      {"column_spacing_m": 0.0}, {"row_spacing_m": np.nan}])
def test_invalid_grid_geometry_is_refused(geometry):
    layout = {"rows": 2, "columns": 2, "row_spacing_m": 5.0, "column_spacing_m": 5.0} | geometry
    with pytest.raises(ValueError):
        baselines.grid_density((np.arange(40) + 0.5) / 850, **layout)


def test_a_single_row_needs_no_row_spacing():
    x = (np.arange(40) + 0.5) / 850
    assert baselines.grid_density(x, 1, 4, 0.0, 1.0).sum() > 0


@pytest.mark.parametrize("rows", [[[0.2, 1.0], [0.1, 1.0]], [[0.1, 1.0], [0.2, -1.0]], [[0.1, 1.0], [0.2, np.nan]],
                                  [[0.1, 1.0]]])
def test_invalid_density_files_are_refused(tmp_path, rows):
    path = tmp_path / "nx.dat"
    np.savetxt(path, np.array(rows))
    with pytest.raises(ValueError, match="baseline density"):
        bf.load_interferom_file(str(path))


def test_build_needs_an_output_path():
    with pytest.raises(TypeError):
        baselines.build()
