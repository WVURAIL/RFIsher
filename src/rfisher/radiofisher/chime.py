# Part of rfisher.radiofisher, derived from RadioFisher (P. Bull and P. G. Ferreira, 2013-2014) and modified
# (see NOTICE). Licensed under the Academic Free License version 3.0 (LICENSE in this directory).
"""CHIME inputs for the forecast of the CHIME Overview (CHIME Collaboration 2022,
ApJS 261, 29, Appendix A). The inputs are the Planck 2018 fiducial cosmology,
the as-built 4 x 256 cylinder geometry, T_sys = 55 K, 31000 deg^2, one
(Julian) year, the 1024 channels of the 400 to 800 MHz band, and the as-built
baseline density n(d) of every feed pair (baselines.py builds it from the
layout). The forecast keeps the BAO-shift dilations only and no foreground
residual (baofisher.fisher_integrands).

The values are taken from S. Foreman's chime-update branch of RadioFisher
(chime2021/experiments_CHIME.py), and only the keys that the forecast reads
are kept.
"""
import numpy as np
from scipy.constants import Julian_year, kilo, mega

from .baofisher import NU21_MHZ
from .baselines import ALL_FILE, CYLINDERS, FEED_SPACING_M, FEEDS

T_SYS_K = 55  # system temperature [K]
BAND_LOW_MHZ, BAND_HIGH_MHZ = 400.0, 800.0   # CHIME's band
CHANNELS = 1024   # frequency channels across the band
CYLINDER_WIDTH_M = 20.0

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

SURVEY = {
    "ttot": Julian_year * mega,  # Total integration time, one Julian year [MHz^-1]
    "nu_line": NU21_MHZ,  # Rest-frame freq. of emission line [MHz]
    "k_nl0": 0.14,  # Non-linear scale at z=0 (sets kmax)
}

CHIME = {
    "mode": "icyl",  # cylinder interferometer
    "Ndish": CYLINDERS * FEEDS,  # feeds (receivers)
    "Nbeam": 1,
    "Ncyl": CYLINDERS,  # cylinders
    "Ddish": CYLINDER_WIDTH_M,  # cylinder width [m]
    "cyl_area": CYLINDER_WIDTH_M * (FEEDS * FEED_SPACING_M),  # illuminated area of one cylinder [m^2]
    "Tsys_tot(z)": lambda z: T_SYS_K * kilo,  # total system temperature [mK]
    "survey_dnutot": BAND_HIGH_MHZ - BAND_LOW_MHZ,  # bandwidth of the whole survey [MHz]
    "survey_numax": BAND_HIGH_MHZ,  # top of the survey band [MHz]
    "dnu": (BAND_HIGH_MHZ - BAND_LOW_MHZ) / CHANNELS,  # channel width, 0.390625 MHz
    "Sarea": 31e3 * np.radians(1.0)**2,  # survey area [rad^2]
    "n(d)": str(ALL_FILE),
}
CHIME.update(SURVEY)
