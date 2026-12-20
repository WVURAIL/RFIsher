"""The single-dish and combined observing modes: the noise is RadioFisher's, telescope files take the modes, and a
single-dish telescope runs through a table.

The reference, tests/data/single_dish_fe25f96.json, is RadioFisher's own noise (baofisher.Cnoise at commit
fe25f96) for two dish arrays, made by tools/single_dish_reference.py; this test imports nothing of RadioFisher.
RFIsher's noise is given the same inputs: RadioFisher's speed of light, its 21 cm frequency and its
T_sys = T_inst + T_sky at the bin center. The single-dish values agree to 5e-14 relative, because the beam's
wavelength is rounded in another order (c / nu here, c (1 + z) / nu_21 there) and the beam's exponent, up to 250,
carries that rounding. The interferometer values agree exactly above one dish diameter. Below it both codes put a
stand-in for no measurement (RadioFisher sets 1 / n(u) = INF_NOISE, RFIsher cuts the table, radiofisher._cut_below),
of different sizes and the same effect. RadioFisher's combined mode raises NotImplementedError at fe25f96, so the
combined reference is the inverse-noise sum of RadioFisher's two modes, 1 / (1 / C_N(idish) + 1 / C_N(dish)).
"""

import json
import shutil
from pathlib import Path

import numpy as np
import pytest

from rfisher import bands, cosmologies, telescopes
from rfisher.science.bao import forecast, table
from rfisher.science.bao import radiofisher as rf
from rfisher.telescopes import chord, hirax

ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "docs" / "examples" / "single_dish.json"
REFERENCE = json.loads((Path(__file__).parent / "data" / "single_dish_fe25f96.json").read_text())
RTOL_BEAM = 1e-13  # the wavelength's rounding through the beam's exponent (module text)
NONE = 1e150  # a noise power above this is a stand-in for no measurement


def reference_inputs(name: str) -> tuple:
    """The (q, y) grid, the bin's cosmo and the experiment of a reference configuration, as RFIsher reads them."""
    entry = REFERENCE["configs"][name]
    cosmo = dict(REFERENCE["cosmo"], light_speed_km_s=300000.0)  # RadioFisher's c
    kperp, kpar = np.meshgrid(REFERENCE["kperp"], REFERENCE["kpar"])
    expt = {k: v for k, v in entry["expt"].items() if k != "Tinst"}
    expt["Tsys_tot(z)"] = lambda z: entry["tsys_mK"]
    if name == "grid":
        density = rf.load_baseline_density(hirax.table_file(), cosmo["light_speed_km_s"])
        expt["n(x)"] = rf._cut_below(density, expt["Ddish"] / rf.meters_per_x(cosmo["light_speed_km_s"]))
    return cosmo["r"] * kperp, cosmo["rnu"] * kpar, cosmo, expt


@pytest.mark.parametrize("name", ["four_beams", "grid"])
def test_the_single_dish_noise_is_radiofishers(name):
    q, y, cosmo, expt = reference_inputs(name)
    ours = rf.noise_power(q, y, cosmo, dict(expt, mode="dish"))
    theirs = np.array(REFERENCE["configs"][name]["dish"])
    cut = theirs == rf.INF_NOISE
    assert 0 < cut.sum() < cut.size and np.array_equal(ours == rf.INF_NOISE, cut)
    np.testing.assert_allclose(ours[~cut], theirs[~cut], rtol=RTOL_BEAM, atol=0)


def test_the_dish_interferometer_noise_is_radiofishers():
    q, y, cosmo, expt = reference_inputs("grid")
    ours = rf.noise_power(q, y, cosmo, dict(expt, mode="idish"))
    theirs = np.array(REFERENCE["configs"]["grid"]["idish"])
    measured = theirs < NONE
    assert 0 < measured.sum() < measured.size and np.array_equal(ours < NONE, measured)
    np.testing.assert_allclose(ours[measured], theirs[measured], rtol=1e-15, atol=0)


def test_the_combined_noise_is_the_inverse_noise_sum_of_radiofishers_modes():
    q, y, cosmo, expt = reference_inputs("grid")
    ours = rf.noise_power(q, y, cosmo, dict(expt, mode="combined"))
    interferometer, single_dish = (np.array(REFERENCE["configs"]["grid"][m]) for m in ("idish", "dish"))
    cut = single_dish == rf.INF_NOISE  # the foreground and nonlinear cuts, the same in both modes
    assert np.array_equal(cut, interferometer == rf.INF_NOISE) and np.array_equal(ours == rf.INF_NOISE, cut)
    theirs = 1 / (1 / interferometer[~cut] + 1 / single_dish[~cut])
    np.testing.assert_allclose(ours[~cut], theirs, rtol=RTOL_BEAM, atol=0)
    # the dishes alone measure the modes below one dish diameter, the baselines alone the small transverse scales
    alone = [rf.noise_power(q, y, cosmo, dict(expt, mode=m))[~cut] for m in ("dish", "idish")]
    assert all(np.any(ours[~cut] == mode) for mode in alone)


def test_the_single_dish_noise_follows_its_receivers():
    """C_N(dish) scales as 1 / (N_dish N_beam n_pol effic^2)."""
    q, y, cosmo, expt = reference_inputs("four_beams")
    base = rf.noise_power(q, y, cosmo, dict(expt, mode="dish"))
    live = base < rf.INF_NOISE
    for key, scale, factor in (("Ndish", 2, 1 / 2), ("Nbeam", 2, 1 / 2), ("npol", 2, 1 / 2), ("effic", 1 / 2, 4)):
        changed = rf.noise_power(q, y, cosmo, dict(expt, mode="dish", **{key: expt[key] * scale}))
        np.testing.assert_allclose(changed[live] / base[live], factor, rtol=1e-13)


def prepared(experiment: dict):
    """Channel 29 prepared with an experiment."""
    return forecast.prepare(bands.channel(29), cosmo=cosmologies.cosmology(frozen=True), expt=experiment)


def test_the_single_dish_mode_takes_no_baselines_and_a_survey_that_holds_its_beams():
    expt = telescopes.experiment(telescope=EXAMPLE)
    assert expt["mode"] == "dish" and "n(d)" not in expt
    p = prepared(expt)
    assert "n(x)" not in p["expt"] and p["knots"].size == 0
    with pytest.raises(ValueError, match="reads no baseline-density table"):
        prepared(dict(expt, **{"n(d)": str(hirax.table_file())}))
    theta = rf.wavelength_m(rf.NU21_MHZ / (1 + p["cosmo"]["z"])) / expt["Ddish"]
    with pytest.raises(ValueError, match="smaller than the Nbeam beams of one dish"):
        prepared(dict(expt, Sarea=0.9 * theta**2 / (16 * np.log(2))))


def test_the_combined_mode_is_below_either_mode_alone():
    expt = dict(telescopes.experiment(telescope="chord"), mode="combined")
    p = prepared(expt)
    c, e = p["cosmo"], p["expt"]
    assert p["knots"][0] * rf.meters_per_x() == pytest.approx(chord.CHORD["Ddish"], rel=1e-15)  # cut at one dish
    kperp, kpar = np.meshgrid(np.logspace(-3, -0.7, 30), np.logspace(-2, -0.7, 20))
    q, y = c["r"] * kperp, c["rnu"] * kpar
    combined, interferometer, single_dish = (
        rf.noise_power(q, y, c, dict(e, mode=m)) for m in ("combined", "idish", "dish")
    )
    live = combined < rf.INF_NOISE
    assert np.all(combined[live] <= np.minimum(interferometer, single_dish)[live] * (1 + 1e-15))
    np.testing.assert_allclose(1 / combined[live], 1 / interferometer[live] + 1 / single_dish[live], rtol=1e-14)


def test_a_single_dish_telescope_file_loads_and_writes_back(tmp_path):
    given = telescopes.load(EXAMPLE)
    assert given.baselines == {} and given.experiment["mode"] == "dish"
    assert telescopes.baselines_used(given) is None and telescopes.describe(given) == given.description
    with pytest.raises(ValueError, match="has no baselines"):
        telescopes.baselines_used(given, "all")
    written = telescopes.write(EXAMPLE, tmp_path / "mine.json")
    assert "baselines" not in json.loads(written.read_text()) and list(tmp_path.iterdir()) == [written]
    again = telescopes.load(written)
    assert again.experiment == given.experiment and again.baselines == {}


def test_a_combined_telescope_file_keeps_its_baselines(tmp_path):
    combined = telescopes.Telescope("CHORD, combined", dict(chord.CHORD, mode="combined"), {"all": chord.CHORD["n(d)"]})
    again = telescopes.load(telescopes.write(combined, tmp_path / "combined.json"))
    assert again.experiment["mode"] == "combined" and list(again.baselines) == ["all"]


@pytest.mark.parametrize(
    "mode, changes, message",
    [
        ("dish", {"baselines": {"all": "nd_CHORD.dat"}}, "single-dish mode .* have no baselines"),
        ("combined", {}, r"a telescope needs \['baselines'\]"),
        ("dish", {"Ddish": None}, r"the experiment needs \['Ddish'\]"),
        ("dish", {"Nbeam": 0}, "Nbeam must be a finite, positive number"),
        ("dish", {"Ncyl": 4}, r"unknown experiment keys \['Ncyl'\] \(cylinders only\)"),
    ],
)
def test_a_bad_single_dish_telescope_file_is_refused(tmp_path, mode, changes, message):
    shutil.copy(chord.table_file(), tmp_path / "nd_CHORD.dat")
    given = json.loads(EXAMPLE.read_text())
    given["experiment"]["mode"] = mode
    for key, value in changes.items():
        target = given if key == "baselines" else given["experiment"]
        if value is None:
            target.pop(key)
        else:
            target[key] = value
    path = tmp_path / "bad.json"
    path.write_text(json.dumps(given))
    with pytest.raises(ValueError, match=f"bad.json: .*{message}"):
        telescopes.load(path)


def test_a_single_dish_telescope_runs_through_a_table():
    t = table.build_table(bands=[bands.channel(29)], workers=1, telescope=EXAMPLE, damping="local")
    (row,) = t["channels"]
    assert row["channel"] == 29 and np.isfinite(row["sigma_dv"]) and row["sigma_dv"] > 0
    assert np.isfinite(row["a_tol"]) and row["a_tol"] > 0
    assert t["inputs"]["baselines"] is None and t["provenance"]["baseline_density"] is None
    assert t["inputs"]["experiment"] == json.loads(EXAMPLE.read_text())["description"]
