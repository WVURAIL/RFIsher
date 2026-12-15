"""The forecast's background (radiofisher.background) against independent solutions."""
import numpy as np
import pytest
from scipy.integrate import solve_ivp
from scipy.special import hyp2f1

from rfisher import cosmologies, validation
from rfisher import radiofisher as rf

Z = np.linspace(0.0, 3.0, 31)   # covers the CHIME band, z = 0.78 to 2.55


@pytest.fixture(params=["cmbspa2026", "planck2018"])
def cosmo(request):
    return cosmologies.parameters(request.param)


def test_the_hubble_rate_is_the_closed_form(cosmo):
    expected = 100 * cosmo["h"] * np.sqrt(cosmo["omega_M_0"] * (1 + Z) ** 3 + cosmo["omega_lambda_0"])
    np.testing.assert_allclose(rf.background(cosmo).hubble(Z), expected, rtol=1e-14)


def test_the_distance_is_the_closed_form_integral(cosmo):
    """In flat LambdaCDM the integral of dz / E(z) is a hypergeometric function:
    (1 + z) 2F1(1/3, 1/2; 4/3; -x (1 + z)^3) / sqrt(Omega_Lambda), x = Omega_m / Omega_Lambda, minus its value at 0."""
    om, ol = cosmo["omega_M_0"], cosmo["omega_lambda_0"]

    def antiderivative(z):
        return (1 + z) * hyp2f1(1 / 3, 1 / 2, 4 / 3, -om / ol * (1 + z) ** 3) / np.sqrt(ol)
    expected = rf.light_speed_km_s(cosmo) / (100 * cosmo["h"]) * (antiderivative(Z) - antiderivative(0.0))
    np.testing.assert_allclose(rf.background(cosmo).distance(Z), expected, rtol=1e-13, atol=1e-9)


def test_the_growth_solves_the_growth_equation(cosmo):
    """D and f against a numerical solution of the linear growth equation in ln a,
    D'' + (2 + d ln E / d ln a) D' = (3/2) Omega_m(a) D, started in matter domination with D = D' = a."""
    om, ol = cosmo["omega_M_0"], cosmo["omega_lambda_0"]

    def equation(ln_a, y):
        matter = om * np.exp(-3 * ln_a) / (om * np.exp(-3 * ln_a) + ol)   # Omega_m(a); d ln E / d ln a = -1.5 of it
        return [y[1], -(2 - 1.5 * matter) * y[1] + 1.5 * matter * y[0]]
    start = 1e-5
    solution = solve_ivp(equation, (np.log(start), 0.0), [start, start], t_eval=np.log(1 / (1 + Z))[::-1],
                         method="DOP853", rtol=1e-12, atol=1e-30)
    growth, slope = solution.y[0][::-1], solution.y[1][::-1]
    background = rf.background(cosmo)
    np.testing.assert_allclose(background.growth_factor(Z), growth / growth[0], rtol=1e-10)
    np.testing.assert_allclose(background.growth_rate(Z), slope / growth, rtol=1e-10)
    assert background.growth_factor(0.0) == 1.0


def test_only_the_published_inputs_carry_a_growth_index(cosmo):
    assert "gamma" not in cosmo
    assert validation.published(cosmo, {})[0]["gamma"] == validation.PUBLISHED_GROWTH_INDEX == 0.55
