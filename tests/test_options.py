"""Choices without code edits: the target of the search and the shared tolerance, every fitted parameter's shift,
the error budget zeta, the exposure, a telescope's own survey settings and the coupling of the shelf levels."""

import json
import math

import numpy as np
import pytest
from test_damping import synthetic_backend
from test_user_files import EXAMPLES, chord_file

from rfisher import read_table, residual, telescopes
from rfisher.bands import Band
from rfisher.cli import main
from rfisher.science.bao import forecast, limits, shared, table
from rfisher.science.bao.nonlinear import PARAMETERS
from rfisher.science.bao.tolerance import TARGETS, target_tolerance, tolerance

# --- the target of the finite search


class Shifted:
    """A stand-in for FiniteBAOModel whose fit moves every parameter: theta - theta0 = power * slope, so a target's
    shift is linear in the power and the crossing of zeta errors is known."""

    def __init__(self, slope):
        self.theta0 = np.array([1.0, 50.0, 1.0, 1.0, 0.5, 1.2])
        self.slope = np.asarray(slope, float)
        self.linear_shift, self.scale = self.slope.copy(), np.ones(6)

    def fit(self, power, start):
        theta = self.theta0 + power * self.slope
        return {
            "theta": theta.tolist(),
            "objective": 0.0,
            "log_dv_shift": -(2 * np.log(theta[2]) + np.log(theta[3])) / 3,
            "active_bounds": [],
            "minimum_scaled_curvature_eigenvalue": 1.0,
            "newton_step": [0.0] * 6,
            "edm": 0.0,
        }


SLOPE = [0.0, 0.0, 0.0, 0.0, 0.003, 0.0]  # only f sigma_8 moves: 0.003 per unit power


def test_a_target_vector_and_shift():
    assert limits.target_vector() is None and limits.target_vector("dv") is None
    assert limits.target_vector("fs8").tolist() == [0, 0, 0, 0, 1, 0]
    assert limits.target_vector({"aperp": 2.0, "A": 1.0}).tolist() == [1, 0, 2, 0, 0, 0]
    for bad, message in (({"b_HI": 1.0}, "not fitted"), ({"fs8": 0.0}, "nonzero"), ("dvv", "unknown target")):
        with pytest.raises(ValueError, match=message):
            limits.target_vector(bad)
    theta0 = np.array([1.0, 50.0, 1.0, 1.0, 0.5, 1.2])
    theta = theta0 + [0.1, -2.0, 0.01, -0.02, 0.05, 0.0]
    # the dilations as Delta ln alpha, the others as their change
    assert limits.target_shift(theta, theta0, limits.target_vector("aperp")) == math.log(1.01)
    assert limits.target_shift(theta, theta0, limits.target_vector({"s_NL": 1.0, "A": 2.0})) == pytest.approx(-1.8)
    # the weights of D_V give ln alpha_V, the opposite of Delta ln D_V
    dv = limits.target_shift(theta, theta0, limits.target_vector(TARGETS["dv"]))
    assert dv == pytest.approx((2 * math.log(1.01) + math.log(0.98)) / 3, rel=1e-15)


def test_the_search_holds_the_target_to_zeta_errors(monkeypatch):
    monkeypatch.setattr(limits, "finite_model", lambda band, orders, **_: Shifted(SLOPE))
    band = Band(0, 500.0, 506.0)
    # the distance does not move, so the D_V search reaches its reference tolerance
    distance = limits.search_limit(band, 1.0, 0.01)
    assert distance["boundary_reason"] == "reaches_a_tol" and "target" not in distance
    # f sigma_8 shifts by 0.003 a: one error of 0.001 at a = 1/3 of the reference tolerance 1
    r = limits.search_limit(band, 1.0, 0.001, target="fs8")
    assert r["target"] == {"A": 0.0, "s_NL": 0.0, "aperp": 0.0, "apar": 0.0, "fs8": 1.0, "bs8": 0.0}
    assert r["boundary_reason"] == "finite_bias_crossing"
    lo, hi = r["bracket"]
    assert lo < 1 / 3 <= hi and (hi - lo) / lo <= limits.BRACKET
    assert r["bias_over_sigma"] == pytest.approx(3 * lo, rel=1e-12)
    first = r["scan"][0]
    assert first["selected"]["target_shift"] == pytest.approx(0.003 * 0.01, rel=1e-12)
    assert first["linear_target_shift"] == pytest.approx(0.003 * 0.01, rel=1e-12)
    assert "newton_step_target_over_sigma" in first["convergence"]
    assert "newton_step_dv_over_sigma" not in first["convergence"]
    # zeta = 0.5 halves the reference and the criterion: the crossing at a = 1/6 is again at the fraction 1/3
    half = limits.search_limit(band, 1.0, 0.001, target="fs8", zeta=0.5)
    assert half["fraction"] == r["fraction"] and half["power_limit_mK2"] == 0.5 * r["power_limit_mK2"]


def test_the_limit_reports_every_fitted_parameter(monkeypatch):
    monkeypatch.setattr(limits, "finite_model", lambda band, orders, **_: Shifted(SLOPE))
    r = limits.search_limit(Band(0, 500.0, 506.0), 1.0, 0.001, target="fs8")
    assert list(r["parameters"]) == list(PARAMETERS)
    fs8 = r["parameters"]["fs8"]
    assert fs8["shift_per_mK2"] == 0.003 and fs8["sigma"] == 1.0
    assert fs8["first_order_over_sigma"] == pytest.approx(0.003 * r["power_limit_mK2"], rel=1e-12)
    assert fs8["finite_over_sigma"] == pytest.approx(0.003 * r["power_limit_mK2"], rel=1e-12)
    assert r["parameters"]["A"]["finite_over_sigma"] == 0.0


def test_a_channel_limit_takes_its_target_from_the_row_or_the_forecast(monkeypatch):
    seen = []
    monkeypatch.setattr(
        limits, "search_limit", lambda band, a_tol, sigma, **options: seen.append((a_tol, sigma, options))
    )
    shipped = read_table()
    row = next(r for r in shipped["channels"] if r["channel"] == 29)
    limits.channel_limit(29)
    assert seen.pop()[:2] == (row["a_tol"], row["sigma_dv"])  # D_V: the row's tolerance, bit for bit
    with_target = dict(row, target={"weights": {"aperp": 1.0}, "sigma": 0.02, "response": -4.0e8})
    rows = dict(shipped, channels=[with_target])
    limits.channel_limit(29, rows, target="aperp")
    a_tol, sigma, options = seen.pop()
    assert (a_tol, sigma) == (1 / 4.0e8, 0.02) and options["target"] == "aperp" and options["zeta"] == 1.0
    # a table made at zeta = 0.5 searches at its zeta from the one-error tolerance
    limits.channel_limit(29, dict(rows, inputs=dict(rows["inputs"], zeta=0.5)))
    a_tol, _, options = seen.pop()
    assert a_tol == row["a_tol"] and options["zeta"] == 0.5


def test_the_shared_tolerance_takes_a_target():
    rng = np.random.default_rng(3)
    names = ["A", "s_NL", "aperp", "apar", "fs8", "bs8", "_Pres"]
    bins = []
    for _ in range(3):
        m = rng.normal(size=(7, 7))
        bins.append({"F": m @ m.T + 7 * np.eye(7), "names": names})
    distance = shared.joint_response(bins)
    assert all(np.array_equal(a, b) for a, b in zip(distance, shared.joint_response(bins, target="dv"), strict=True))
    sigma, R, _ = shared.joint_response(bins, target="apar")
    # the joint error of each bin's apar, from the inverse of the joint matrix
    assert np.all(sigma > 0) and not np.allclose(sigma, distance[0]) and R.shape == (3, 3)
    with pytest.raises(ValueError, match="per-bin parameters"):
        shared.joint_response(bins, target={"s_NL": 1.0})


# --- every fitted parameter's shift


def test_every_fitted_parameter_has_its_error_shift_and_response():
    out = synthetic_backend(Band(0, 600.0, 606.0), residual.unit_power, "chime")
    t = tolerance(out["F"], out["names"])
    assert list(t["parameters"]) == ["A", "s_NL", "aperp", "apar", "fs8", "bs8"]
    for p, values in t["parameters"].items():
        alone = target_tolerance(out["F"], out["names"], {p: 1.0})
        assert values["sigma"] == pytest.approx(alone["sigma"], rel=1e-12)
        assert values["bias_per_unit_a"] == pytest.approx(alone["bias_per_unit_a"], rel=1e-12)
        assert values["response"] == values["bias_per_unit_a"] / values["sigma"]
    assert t["dilations"]["sigma"] == pytest.approx([t["parameters"][p]["sigma"] for p in ("aperp", "apar")])


# --- zeta, the coupling and the exposure in a table


def test_zeta_scales_the_tolerances_and_the_coupling_the_shelf_levels():
    out = synthetic_backend(Band(0, 600.0, 606.0), residual.unit_power, "chime")
    one, half = tolerance(out["F"], out["names"]), tolerance(out["F"], out["names"], zeta=0.5)
    assert half["a_tol"] == 0.5 * one["a_tol"] and half["response_dv"] == one["response_dv"]
    target = target_tolerance(out["F"], out["names"], "fs8", zeta=2.0)
    assert target["a_tol"] == 2.0 / abs(target["response"])
    for bad in (0, -1.0, float("nan"), True):
        with pytest.raises(ValueError, match="zeta"):
            tolerance(out["F"], out["names"], zeta=bad)
    assert residual.shelf_level(4.0, 1.0) == 2.0 and residual.shelf_level(4.0, 1.0, coupling=0.25) == 4.0
    assert residual.decibels(1e-6) == -60.0
    for bad in (0, 1.5, -0.1, True):
        with pytest.raises(ValueError, match="coupling"):
            residual.shelf_level(4.0, 1.0, coupling=bad)


def normalized_backend(band, template, telescope):
    """synthetic_backend with a temperature normalization, so that rows have shelf levels."""
    out = synthetic_backend(band, template, telescope)
    return dict(out, normalization={"power_scale": 40.0, "mode_volume": 1.0})


def test_a_table_at_zeta_and_a_coupling(tmp_path):
    bands = [Band(19, 548.0, 554.0)]
    one = table.build_table(bands, workers=1, backend=normalized_backend, damping="local")
    t = table.build_table(bands, workers=1, backend=normalized_backend, damping="local", zeta=0.5, coupling=0.25)
    assert one["inputs"]["zeta"] == 1.0 and one["inputs"]["coupling"] == 1.0
    assert t["inputs"]["zeta"] == 0.5 and t["inputs"]["coupling"] == 0.25
    (r1,), (r,) = one["channels"], t["channels"]
    assert r["a_tol"] == 0.5 / abs(r["response_dv"]) and r1["a_tol"] == 1 / abs(r1["response_dv"])
    assert r1["shelf_tolerance"] == math.sqrt(r1["a_tol"] / 40.0)
    assert r["shelf_tolerance"] == pytest.approx(math.sqrt(r["a_tol"] / 40.0) * 2, rel=1e-15)
    assert r["shelf_tolerance_db"] == 10 * math.log10(r["shelf_tolerance"])
    js, _ = table.write_table(t, tmp_path)
    assert table.read_table(js)["channels"][0]["a_tol"] == r["a_tol"]  # validated against zeta / |response|
    bad = dict(t, inputs=dict(t["inputs"], zeta=1.0))
    with pytest.raises(ValueError, match="zeta/|response|"):
        table.validate_table(bad)
    with pytest.raises(ValueError, match="coupling"):
        table.build_table(bands, workers=1, backend=normalized_backend, damping="local", coupling=2.0)


def test_the_command_line_options_reach_the_table(tmp_path, monkeypatch):
    seen = []
    monkeypatch.setattr(table, "build_table", lambda bands, workers, **options: seen.append(options) or read_table())
    command = ["table", "--out", str(tmp_path), "--channels", "29", "--damping", "local"]
    main([*command, "--zeta", "0.5"])
    assert seen[-1]["zeta"] == 0.5 and seen[-1]["coupling"] == 1.0 and seen[-1]["telescope"] == "chime"
    main([*command, "--hours", "4383", "--coupling", "0.1"])
    options = seen.pop()
    assert options["coupling"] == 0.1 and telescopes.retained_hours(options["telescope"]) == 4383
    assert options["telescope"].description == "CHIME (CHIME Overview), 4383 retained hours"


@pytest.mark.parametrize(
    "extra", [["--zeta", "0"], ["--zeta", "nan"], ["--hours", "-5"], ["--coupling", "1.2"], ["--coupling", "0"]]
)
def test_out_of_range_choices_are_usage_errors(tmp_path, extra, capsys):
    with pytest.raises(SystemExit) as error:
        main(["table", "--out", str(tmp_path), "--channels", "29", *extra])
    assert error.value.code == 2 and extra[0] in capsys.readouterr().err


def test_the_exposure_sets_the_integration_time(monkeypatch):
    year = telescopes.experiment()
    half = telescopes.experiment(telescope=telescopes.observing("chime", telescopes.RETAINED_HOURS / 2))
    assert half["ttot"] == telescopes.experiment(telescopes.RETAINED_HOURS / 2)["ttot"]
    assert {k: v for k, v in half.items() if k != "ttot"} == {k: v for k, v in year.items() if k != "ttot"}
    assert telescopes.retained_hours("chime") == telescopes.RETAINED_HOURS
    monkeypatch.setitem(forecast.BACKENDS, forecast.DEFAULT_BACKEND, normalized_backend)  # the inputs of record
    t = table.build_table(
        [Band(19, 548.0, 554.0)], workers=1, damping="local", telescope=telescopes.observing("chime", 100.0)
    )
    assert t["inputs"]["retained_hours"] == 100.0
    described = "CHIME (CHIME Overview), 100 retained hours"
    assert t["inputs"]["telescope"] == t["provenance"]["telescope"]["description"] == described
    with pytest.raises(ValueError, match="retained hours"):
        telescopes.observing("chime", 0)


# --- a telescope's own survey settings


def own_survey(folder, **settings):
    """The CHORD telescope file of test_user_files with survey settings of its own in its experiment."""
    path = chord_file(folder)
    given = json.loads(path.read_text())
    given["experiment"].update(settings)
    path.write_text(json.dumps(given))
    return path


def test_a_telescope_file_sets_its_own_nonlinear_scale_and_hours(tmp_path):
    mine = telescopes.load(own_survey(tmp_path, k_nl0=0.2, retained_hours=4383.0))
    expt, named = telescopes.experiment(telescope=mine), telescopes.experiment(telescope="chord")
    assert expt["k_nl0"] == 0.2 and named["k_nl0"] == telescopes.SURVEY["k_nl0"] == 0.14
    assert expt["ttot"] == telescopes.experiment(4383.0, telescope="chord")["ttot"]
    assert "retained_hours" not in expt  # the backend reads ttot
    assert telescopes.retained_hours(mine) == 4383.0
    assert telescopes.experiment(100.0, telescope=mine)["ttot"] == named["ttot"] * 100.0 / telescopes.RETAINED_HOURS
    written = telescopes.load(telescopes.write(mine, tmp_path / "again.json"))
    assert written.experiment == mine.experiment
    for bad in ({"k_nl0": 0}, {"retained_hours": -1.0}, {"k_nl0": "high"}):
        with pytest.raises(ValueError, match=f"{next(iter(bad))} must be a finite, positive number"):
            telescopes.load(own_survey(tmp_path, **bad))


def test_the_example_telescope_file_documents_every_optional_key():
    text = (EXAMPLES.parent.parent / "README.md").read_text()
    for key in telescopes.OPTIONAL_EXPERIMENT_KEYS:
        assert f"`{key}`" in text, key
    assert json.loads((EXAMPLES / "telescope.json").read_text())["experiment"]["mode"] == "idish"
