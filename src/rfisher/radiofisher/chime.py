# Part of rfisher.radiofisher, derived from RadioFisher (P. Bull and P. G. Ferreira, 2013-2014) and modified
# (see NOTICE). Licensed under the Academic Free License version 3.0 (LICENSE in this directory).
"""The Planck 2018 fiducial of the CHIME Overview forecast (CHIME Collaboration 2022, ApJS 261, 29,
Appendix A) and the BAO model's fiducials. The telescope is rfisher.telescopes.chime.

The values are taken from S. Foreman's chime-update branch of RadioFisher
(chime2021/experiments_CHIME.py).
"""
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
