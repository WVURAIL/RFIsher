# Part of rfisher.radiofisher, derived from RadioFisher (P. Bull and P. G. Ferreira, 2013-2014) and modified
# (see NOTICE). Licensed under the Academic Free License version 3.0 (LICENSE in this directory).
"""Units and numerical conventions shared by the CHIME forecasts.

The forecast and its tabulated baseline density both use c = 300000 km/s. If
the SI value of 299792.458 km/s is used in only one of them, the distances and
the baselines no longer agree.
"""

import math

import scipy.constants

FORECAST_LIGHT_SPEED_KM_S = 300_000.0  # RadioFisher's convention (above), not the SI value
DEG_TO_RAD = math.radians(1.0)
HOUR_IN_MHZ_INVERSE = scipy.constants.hour * scipy.constants.mega  # seconds per hour times Hz per MHz, exact
NU21_MHZ = 1420.406  # 21 cm rest frequency used by the CHIME Overview
