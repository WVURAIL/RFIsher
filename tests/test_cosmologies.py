import json
from importlib import resources

import pytest

from rfisher import cosmologies, pk_cache


def given(name):
    """The parameters as the cosmology's file gives them."""
    return json.loads(resources.files("rfisher.cosmologies").joinpath(f"{name}.json").read_text())["parameters"]


def test_the_power_spectrum_tables_belong_to_their_cosmologies():
    assert cosmologies.DEFAULT_COSMOLOGY == "cmbspa2026"
    overview = cosmologies.parameters("planck2018")
    assert pk_cache.cache_matches(cosmologies.pk_table_path("planck2018"), overview)
    header = pk_cache.inspect_pk_cache(cosmologies.pk_table_path("planck2018"))
    assert header["cosmology"]["h"] == overview["h"]
    assert pk_cache.cache_matches(cosmologies.pk_table_path(), cosmologies.parameters())


def test_a_different_cosmology_is_refused(monkeypatch):
    changed = cosmologies.complete(dict(given("cmbspa2026"), h=0.70))
    monkeypatch.setitem(cosmologies.COSMOLOGIES, "cmbspa2026", cosmologies.entry()._replace(parameters=changed))
    with pytest.raises(ValueError, match="not built for this cosmology"):
        cosmologies.cosmology()


def test_a_damaged_table_is_refused(tmp_path):
    damaged = tmp_path / "pk.dat"
    lines = cosmologies.pk_table_path().read_text().splitlines()
    lines[5] = lines[5].replace("e", "E", 1)
    damaged.write_text("\n".join(lines) + "\n")
    with pytest.raises(ValueError, match="digest"):
        pk_cache.inspect_pk_cache(damaged)
    assert not pk_cache.cache_matches(damaged, cosmologies.parameters())


def test_densities_are_all_or_none():
    with pytest.raises(ValueError):
        pk_cache.physical_densities(dict(cosmologies.entry("planck2018").parameters, ombh2=0.02))


def test_the_latest_cosmology_has_its_own_table():
    c = cosmologies.parameters("cmbspa2026")
    assert (c["h"], c["ombh2"], c["omch2"], c["ns"], c["sigma_8"]) == (0.6832, 0.022506, 0.11755, 0.9742, 0.8117)
    assert c["omega_M_0"] + c["omega_lambda_0"] == pytest.approx(1.0)
    assert pk_cache.cache_matches(cosmologies.pk_table_path("cmbspa2026"), c)
    assert not pk_cache.cache_matches(cosmologies.pk_table_path("planck2018"), c)


def test_every_file_is_a_cosmology_with_a_source():
    folder = resources.files("rfisher.cosmologies")
    names = sorted(p.name.removesuffix(".json") for p in folder.iterdir() if p.name.endswith(".json"))
    assert names == list(cosmologies.COSMOLOGIES) == ["cmbspa2026", "planck2018"]
    assert all(json.loads(folder.joinpath(f"{n}.json").read_text())["source"] for n in names)


def test_a_new_file_is_read_as_a_cosmology(tmp_path):
    path = tmp_path / "mine.json"
    path.write_text(json.dumps({"description": "mine", "parameters": given("cmbspa2026"), "pk_table": "/pk.dat"}))
    assert cosmologies.read(path).parameters == cosmologies.entry("cmbspa2026").parameters
    assert cosmologies.read(path).fit_table is None


@pytest.mark.parametrize(
    "change, message",
    [
        ({"h": None}, r"missing \['h'\]"),
        ({"omch2": None}, "one of"),
        ({"omega_M_0": 0.3}, "one of"),
        ({"w0": -0.9}, r"unknown cosmological parameters \['w0'\]"),
    ],
)
def test_an_incomplete_cosmology_file_is_refused(tmp_path, change, message):
    parameters = {k: v for k, v in {**given("cmbspa2026"), **change}.items() if v is not None}
    path = tmp_path / "mine.json"
    path.write_text(json.dumps({"description": "mine", "parameters": parameters, "pk_table": "/pk.dat"}))
    with pytest.raises(ValueError, match=f"mine.json: .*{message}"):
        cosmologies.read(path)


def test_an_unknown_cosmology_is_refused():
    with pytest.raises(ValueError, match="unknown cosmology"):
        cosmologies.parameters("planck2013")


def test_truncated_pk_header_is_refused(tmp_path):
    path = tmp_path / "truncated.dat"
    path.write_text("# incomplete")
    with pytest.raises(ValueError, match="versioned"):
        pk_cache.inspect_pk_cache(path)


@pytest.mark.parametrize(
    "change, message",
    [
        ({"w0": -0.9}, "cosmological constant"),
        ({"wa": 0.1}, "cosmological constant"),
        ({"omega_k_0": 0.01}, "flat"),
        ({"omega_lambda_0": 0.6}, "flat"),
    ],
)
def test_a_cosmology_the_tables_do_not_describe_is_refused(change, message):
    # CAMB builds the tables with omk = 0 and w = -1: these fields would not enter the spectrum or its key
    cosmo = dict(cosmologies.parameters(), **change)
    with pytest.raises(ValueError, match=message):
        pk_cache.cache_matches(cosmologies.pk_table_path(), cosmo)


def test_inconsistent_redundant_densities_are_refused():
    cosmo = cosmologies.parameters()
    with pytest.raises(ValueError, match="omega_M_0 disagrees"):
        pk_cache.physical_densities(dict(cosmo, omega_M_0=cosmo["omega_M_0"] * 1.01))
    with pytest.raises(ValueError, match="omega_b_0 disagrees"):
        pk_cache.physical_densities(dict(cosmo, omega_b_0=cosmo["omega_b_0"] * 1.01))


def test_the_split_made_here_matches_the_saved_split_to_a_stated_tolerance():
    """Regeneration. The split smooths a second derivative, so another numpy or scipy build moves it in its last
    digits: a change of 4e-16 in k moved f_BAO by 1.1e-5 (review of 2026-12-13, RFI-05). The bounds are ten times
    that."""
    import numpy as np

    saved = pk_cache.read_fit(cosmologies.fit_table_path(), cosmologies.pk_table_path())
    fresh = pk_cache.fit_components(cosmologies.pk_table_path())
    assert np.array_equal(fresh["k"], saved["k"]) and np.array_equal(fresh["pk"], saved["pk"])
    assert np.max(np.abs(fresh["fbao"] - saved["fbao"])) <= 1e-4
    np.testing.assert_allclose(fresh["pk_nobao"], saved["pk_nobao"], rtol=1e-4, atol=0)


def test_the_saved_split_reproduces_the_shipped_table():
    """Frozen inputs. With the split of record, the most cancelling channel (16) gives the shipped tolerance. What is
    left between builds is quadrature and linear-algebra roundoff, 6e-9 of a tolerance in the review; the bound is
    1e-7 (on the machine of record the agreement is exact)."""
    from rfisher import read_table
    from rfisher.bands import channel
    from rfisher.science.bao import forecast
    from rfisher.science.bao.tolerance import tolerance

    shipped = next(r for r in read_table()["channels"] if r["channel"] == 16)
    F, names, _ = forecast.channel_fisher(channel(16), cosmo=cosmologies.cosmology(frozen=True))
    t = tolerance(F, names, shipped["damping_prior_information"])
    # 1e-8: m_p and m_e come from the installed SciPy's CODATA edition, which moves the brightness prefactor by
    # 1.35e-9 between the 2018 and 2022 editions (1.7e-9 in sigma_dv here)
    assert t["sigma_dv"] == pytest.approx(shipped["sigma_dv"], rel=1e-8, abs=0)
    assert t["a_tol"] == pytest.approx(shipped["a_tol"], rel=1e-7, abs=0)


def test_a_saved_split_that_does_not_match_is_refused(tmp_path):
    lines = cosmologies.fit_table_path().read_text().splitlines()
    damaged = tmp_path / "fit.dat"
    damaged.write_text("\n".join(lines[:5] + [lines[5].replace("e", "E", 1) + "1"] + lines[6:]) + "\n")
    with pytest.raises(ValueError, match="digest"):
        pk_cache.read_fit(damaged, cosmologies.pk_table_path())
    with pytest.raises(ValueError, match="was not made from"):
        pk_cache.read_fit(cosmologies.fit_table_path(), cosmologies.pk_table_path("planck2018"))
    with pytest.raises(ValueError, match="no saved P"):
        cosmologies.cosmology("planck2018", frozen=True)


def test_an_unknown_cosmology_and_a_missing_split_are_refused():
    with pytest.raises(ValueError, match="unknown cosmology 'nowhere'"):
        cosmologies.parameters("nowhere")
    with pytest.raises(ValueError, match=r"no saved P\(k\) split for 'planck2018'; one exists for \['cmbspa2026'\]"):
        cosmologies.fit_table_path("planck2018")
