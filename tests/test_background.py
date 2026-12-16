"""The forecast's background (radiofisher.background) against independent solutions."""

import numpy as np
import pytest
from scipy import constants
from scipy.integrate import solve_ivp
from scipy.special import hyp2f1

from rfisher import cosmologies
from rfisher.science.bao import radiofisher as rf
from rfisher.science.bao import validation

Z = np.linspace(0.0, 3.0, 31)  # covers the CHIME band, z = 0.78 to 2.55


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
        matter = om * np.exp(-3 * ln_a) / (om * np.exp(-3 * ln_a) + ol)  # Omega_m(a); d ln E / d ln a = -1.5 of it
        return [y[1], -(2 - 1.5 * matter) * y[1] + 1.5 * matter * y[0]]

    start = 1e-5
    solution = solve_ivp(
        equation,
        (np.log(start), 0.0),
        [start, start],
        t_eval=np.log(1 / (1 + Z))[::-1],
        method="DOP853",
        rtol=1e-12,
        atol=1e-30,
    )
    growth, slope = solution.y[0][::-1], solution.y[1][::-1]
    background = rf.background(cosmo)
    np.testing.assert_allclose(background.growth_factor(Z), growth / growth[0], rtol=1e-10)
    np.testing.assert_allclose(background.growth_rate(Z), slope / growth, rtol=1e-10)
    assert background.growth_factor(0.0) == 1.0


def test_only_the_published_inputs_carry_a_growth_index(cosmo):
    assert "gamma" not in cosmo
    assert validation.published(cosmo, {})[0]["gamma"] == validation.PUBLISHED_GROWTH_INDEX == 0.55


def test_leaving_out_radiation_moves_e_by_less_than_6e_4_across_the_band(cosmo):
    # Omega_r h^2: blackbody photons at T_CMB = 2.7255 K (Fixsen 2009) and N_eff = 3.046 massless neutrinos,
    # Omega_r = Omega_gamma (1 + 7/8 (4/11)^(4/3) N_eff) (Komatsu et al. 2011, ApJS 192, 18)
    photon_energy = np.pi**2 / 15 * (constants.k * 2.7255) ** 4 / (constants.hbar * constants.c) ** 3
    hubble_100 = 100 * constants.kilo / (constants.parsec * constants.mega)
    omega_gamma_h2 = photon_energy / constants.c**2 / (3 * hubble_100**2 / (8 * np.pi * constants.G))
    omega_r_h2 = omega_gamma_h2 * (1 + 7 / 8 * (4 / 11) ** (4 / 3) * 3.046)
    assert omega_r_h2 == pytest.approx(4.18e-5, rel=1e-3)
    z = rf.NU21_MHZ / np.linspace(400.0, 800.0, 401) - 1
    e_z = rf.hubble_ratio(cosmo, z)
    shift = np.sqrt(e_z**2 + omega_r_h2 / cosmo["h"] ** 2 * (1 + z) ** 4) / e_z - 1
    assert shift.max() < 6e-4
    # fmt: off
    assert shift[-1] == pytest.approx(1.9e-4, abs=0.05e-4)   # 800 MHz
    assert shift[0] == pytest.approx(5.0e-4, abs=0.1e-4)     # 400 MHz
    # fmt: on
