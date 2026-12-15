"""The baseline density: rebuilt from the layout, and the inter-cylinder copy the table uses."""
import numpy as np
import pytest

from rfisher import baselines, inputs


def test_the_all_pair_table_is_radiofishers_density_in_meters():
    """RadioFisher's table (in x, made with c = 300000 km/s, 300 m per unit x) holds the same density in the same
    bins: at that speed of light the meter table loads to it within rounding."""
    from rfisher.radiofisher import baofisher, reference_grid

    ours = baofisher.load_baseline_density(baselines.all_file(), reference_grid.PUBLISHED_LIGHT_SPEED_KM_S)
    theirs = baofisher.load_interferom_file(reference_grid.PUBLISHED_DENSITY)
    np.testing.assert_allclose(ours.x, theirs.x, rtol=1e-15, atol=0)
    np.testing.assert_allclose(ours.y, theirs.y, rtol=1e-14, atol=0)


def test_the_packaged_density_is_the_inter_cylinder_build():
    d, n = np.loadtxt(baselines.inter_file()).T
    np.testing.assert_allclose(n, baselines.density(d, inter_only=True), rtol=1e-12)
    width = d[1] - d[0]
    assert (n * 2 * np.pi * d * width).sum() == pytest.approx(6 * 256 ** 2, rel=1e-14)   # 6 cylinder pairs
    assert not n[d < 21.9].any()                                                         # nothing shorter than 22 m


def test_the_table_uses_inter_cylinder_baselines_and_the_overview_all():
    assert inputs.experiment()["n(d)"] == str(baselines.inter_file())
    assert inputs.experiment(baselines="all")["n(d)"] == str(baselines.all_file())


def test_the_writer_rebuilds_the_packaged_densities(tmp_path):
    written = baselines.build(tmp_path / "inter.dat", tmp_path / "all.dat")
    assert written == (tmp_path / "inter.dat", tmp_path / "all.dat")
    np.testing.assert_array_equal(np.loadtxt(written[0]), np.loadtxt(baselines.inter_file()))
    np.testing.assert_array_equal(np.loadtxt(written[1]), np.loadtxt(baselines.all_file()))


def test_the_sequential_map_runs_white_to_blue():
    from matplotlib.colors import to_rgb

    from rfisher import wvu_palette as wvu
    cmap = wvu.sequential_cmap()
    lightness = [sum(cmap(x)[:3]) for x in (0.0, 0.5, 1.0)]
    assert lightness[0] > lightness[1] > lightness[2]
    assert cmap(0.0)[:3] == pytest.approx(to_rgb(wvu.NOT_QUITE_WHITE))
    assert cmap(1.0)[:3] == pytest.approx(to_rgb(wvu.BLUE))
