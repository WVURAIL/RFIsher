import copy

import pytest
from scipy.constants import Julian_year, hour, mega

from rfisher import inputs, pk_cache
from rfisher import radiofisher as rf


def test_the_power_spectrum_tables_belong_to_their_cosmologies():
    assert inputs.DEFAULT_COSMOLOGY == "cmbspa2026"
    overview = pk_cache.with_explicit_physical_densities(copy.deepcopy(rf.chime.cosmo))
    assert pk_cache.cache_matches(inputs.pk_table_path("planck2018"), overview)
    assert pk_cache.inspect_pk_cache(inputs.pk_table_path("planck2018"))["cosmology"]["h"] == rf.chime.cosmo["h"]
    assert pk_cache.cache_matches(inputs.pk_table_path(), inputs.parameters())


def test_a_different_cosmology_is_refused(monkeypatch):
    monkeypatch.setattr(inputs, "CMBSPA2026", dict(inputs.CMBSPA2026, h=0.70))
    with pytest.raises(ValueError, match="not built for this cosmology"):
        inputs.cosmology()


def test_a_damaged_table_is_refused(tmp_path):
    damaged = tmp_path / "pk.dat"
    lines = inputs.pk_table_path().read_text().splitlines()
    lines[5] = lines[5].replace("e", "E", 1)
    damaged.write_text("\n".join(lines) + "\n")
    with pytest.raises(ValueError, match="digest"):
        pk_cache.inspect_pk_cache(damaged)
    assert not pk_cache.cache_matches(damaged, inputs.parameters())


def test_densities_are_all_or_none():
    with pytest.raises(ValueError):
        pk_cache.physical_densities(dict(rf.chime.cosmo, ombh2=0.02))


def test_one_retained_year():
    assert inputs.experiment()["ttot"] == Julian_year * mega
    assert inputs.experiment(100.0)["ttot"] == 100.0 * hour * mega


def test_the_latest_cosmology_has_its_own_table():
    c = inputs.parameters("cmbspa2026")
    assert (c["h"], c["ombh2"], c["omch2"], c["ns"], c["sigma_8"]) == (0.6832, 0.022506, 0.11755, 0.9742, 0.8117)
    assert c["omega_M_0"] + c["omega_lambda_0"] == pytest.approx(1.0)
    assert pk_cache.cache_matches(inputs.pk_table_path("cmbspa2026"), c)
    assert not pk_cache.cache_matches(inputs.pk_table_path("planck2018"), c)


def test_an_unknown_cosmology_is_refused():
    with pytest.raises(ValueError, match="unknown cosmology"):
        inputs.parameters("planck2013")


def test_unknown_baselines_are_refused():
    with pytest.raises(ValueError, match="unknown baselines"):
        inputs.experiment(baselines="intra")


@pytest.mark.parametrize("hours", [0, -1, float("nan"), float("inf")])
def test_invalid_exposure_is_refused(hours):
    with pytest.raises(ValueError, match="hours"):
        inputs.experiment(hours)


def test_truncated_pk_header_is_refused(tmp_path):
    path = tmp_path / "truncated.dat"
    path.write_text("# incomplete")
    with pytest.raises(ValueError, match="versioned"):
        pk_cache.inspect_pk_cache(path)


def test_an_unknown_telescope_is_refused():
    with pytest.raises(ValueError, match="telescope"):
        inputs.experiment(telescope="nope")
    with pytest.raises(ValueError, match="telescope"):
        inputs.describe("nope")
    assert inputs.describe("chime", "all") == "CHIME (CHIME Overview), all baselines"
    assert inputs.experiment(hours=10.0)["ttot"] == pytest.approx(10.0 * hour * mega)
    with pytest.raises(ValueError, match="telescope"):   # the nominal arrays are not part of RFIsher
        inputs.experiment(telescope="chord")


def test_a_telescope_is_plain_data():
    """experiment() is a copy of the telescope's dict with the retained hours set; the dict is untouched."""
    expt = inputs.experiment(baselines="all")
    assert {k: v for k, v in expt.items() if k != "ttot"} == {k: v for k, v in inputs.EXPERIMENTS["chime"].items()
                                                               if k != "ttot"}
    assert expt is not inputs.EXPERIMENTS["chime"] and inputs.EXPERIMENTS["chime"] is rf.chime.CHIME
    assert set(inputs.EXPERIMENTS) == set(inputs.TELESCOPES)


@pytest.mark.parametrize("change, message", [({"w0": -0.9}, "cosmological constant"),
                                             ({"wa": 0.1}, "cosmological constant"),
                                             ({"omega_k_0": 0.01}, "flat"), ({"omega_lambda_0": 0.6}, "flat")])
def test_a_cosmology_the_tables_do_not_describe_is_refused(change, message):
    # CAMB builds the tables with omk = 0 and w = -1: these fields would not enter the spectrum or its key
    cosmo = dict(inputs.parameters(), **change)
    with pytest.raises(ValueError, match=message):
        pk_cache.cache_matches(inputs.pk_table_path(), cosmo)


def test_inconsistent_redundant_densities_are_refused():
    cosmo = inputs.parameters()
    with pytest.raises(ValueError, match="omega_M_0 disagrees"):
        pk_cache.physical_densities(dict(cosmo, omega_M_0=cosmo["omega_M_0"] * 1.01))
    with pytest.raises(ValueError, match="omega_b_0 disagrees"):
        pk_cache.physical_densities(dict(cosmo, omega_b_0=cosmo["omega_b_0"] * 1.01))


def test_the_split_made_here_matches_the_saved_split_to_a_stated_tolerance():
    """Regeneration. The split smooths a second derivative, so another numpy or scipy build moves it in its last
    digits: a change of 4e-16 in k moved f_BAO by 1.1e-5 (review of 2026-12-13, RFI-05). The bounds are ten times
    that."""
    import numpy as np
    saved = pk_cache.read_fit(inputs.fit_table_path(), inputs.pk_table_path())
    fresh = pk_cache.fit_components(inputs.pk_table_path())
    assert np.array_equal(fresh["k"], saved["k"]) and np.array_equal(fresh["pk"], saved["pk"])
    assert np.max(np.abs(fresh["fbao"] - saved["fbao"])) <= 1e-4
    np.testing.assert_allclose(fresh["pk_nobao"], saved["pk_nobao"], rtol=1e-4, atol=0)


def test_the_saved_split_reproduces_the_shipped_table():
    """Frozen inputs. With the split of record, the most cancelling channel (16) gives the shipped tolerance. What is
    left between builds is quadrature and linear-algebra roundoff, 6e-9 of a tolerance in the review; the bound is
    1e-7 (on the machine of record the agreement is exact)."""
    from rfisher import forecast, read_table
    from rfisher.bands import channel
    from rfisher.tolerance import tolerance
    shipped = next(r for r in read_table()["channels"] if r["channel"] == 16)
    F, names, _ = forecast.channel_fisher(channel(16), cosmo=inputs.cosmology(frozen=True))
    t = tolerance(F, names, shipped["damping_prior_information"])
    # 1e-8: m_p and m_e come from the installed SciPy's CODATA edition, which moves the brightness prefactor by
    # 1.35e-9 between the 2018 and 2022 editions (1.7e-9 in sigma_dv here)
    assert t["sigma_dv"] == pytest.approx(shipped["sigma_dv"], rel=1e-8, abs=0)
    assert t["a_tol"] == pytest.approx(shipped["a_tol"], rel=1e-7, abs=0)


def test_a_saved_split_that_does_not_match_is_refused(tmp_path):
    lines = inputs.fit_table_path().read_text().splitlines()
    damaged = tmp_path / "fit.dat"
    damaged.write_text("\n".join(lines[:5] + [lines[5].replace("e", "E", 1) + "1"] + lines[6:]) + "\n")
    with pytest.raises(ValueError, match="digest"):
        pk_cache.read_fit(damaged, inputs.pk_table_path())
    with pytest.raises(ValueError, match="was not made from"):
        pk_cache.read_fit(inputs.fit_table_path(), inputs.pk_table_path("planck2018"))
    with pytest.raises(ValueError, match="no saved P"):
        inputs.cosmology("planck2018", frozen=True)
