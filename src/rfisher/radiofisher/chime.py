# Part of rfisher.radiofisher, derived from RadioFisher (P. Bull and P. G. Ferreira, 2013-2014) and modified
# (see NOTICE). Licensed under the Academic Free License version 3.0 (LICENSE in this directory).
"""CHIME inputs for the forecast of the CHIME Overview (CHIME Collaboration 2022,
ApJS 261, 29, Appendix A). The inputs are the Planck 2018 fiducial cosmology,
the as-built 4 x 256 cylinder geometry, T_sys = 55 K, 31000 deg^2, one year,
epsilon_fg = 0, the BAO-shift dilations only, and the as-built baseline
density n(d) of every feed pair (baselines.py builds it from the layout).

The values are taken from S. Foreman's chime-update branch of RadioFisher
(chime2021/experiments_CHIME.py), and only the keys that the forecast reads
are kept.
"""
import numpy as np
from scipy.constants import hour, kilo, mega

from .baofisher import NU21_MHZ
from .baselines import ALL_FILE

T_SYS_K = 55  # system temperature [K]

# Planck 2018 (CMB only) best fit, CHIME Collaboration 2022 Equation (A8)
cosmo = {
    "omega_M_0": 0.3158,
    "omega_lambda_0": 1 - 0.3158,
    "omega_b_0": 0.022383/0.6732**2,
    "N_eff": 3.046,
    "h": 0.6732,
    "ns": 0.96605,
    "sigma_8": 0.8120,
    "gamma": 0.55,  # growth index, f = Omega_m(z)^gamma
    "w0": -1.0,
    "wa": 0.0,
    "mnu": 0.06,  # eV
    "aperp": 1.0,
    "apar": 1.0,
    "A": 1.0,  # BAO wiggle amplitude
    "sigma_nl": 7.0,  # nonlinear damping scale [Mpc]
}

# Only the BAO shift enters the dilation derivatives
USE = {
    "f_rsd": False,  # RSD constraint on f(z)
    "alpha_volume": False,
    "alpha_rsd_angle": False,
    "alpha_rsd_shift": False,
    "alpha_bao_shift": True,
    "alpha_pk_shift": False,
}

SURVEY = {
    "ttot": 365 * 24 * hour * mega,  # Total integration time [MHz^-1]
    "nu_line": NU21_MHZ,  # Rest-frame freq. of emission line [MHz]
    "epsilon_fg": 0,  # FG subtraction residual amplitude
    "k_nl0": 0.14,  # Non-linear scale at z=0 (sets kmax)
    "use": USE,
}

CHIME = {
    "mode": "icyl",  # cylinder interferometer
    "Ndish": 1024,  # feeds (receivers)
    "Nbeam": 1,
    "Ncyl": 4,  # cylinders
    "Ddish": 20.0,  # cylinder width [m]
    "cyl_area": 20 * (256*0.3048),  # illuminated area of one cylinder [m^2]
    "Tsys_tot(z)": lambda z: T_SYS_K * kilo,  # total system temperature [mK]
    "survey_dnutot": 400.0,  # bandwidth of the whole survey [MHz]
    "survey_numax": 800.0,  # top of the survey band [MHz]
    "dnu": 0.390,  # channel width [MHz]
    "Sarea": 31e3 * np.radians(1.0)**2,  # survey area [rad^2]
    "n(d)": str(ALL_FILE),
}
CHIME.update(SURVEY)
