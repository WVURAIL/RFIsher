"""The BAO Fisher forecast of RadioFisher, the backend of RFIsher's default forecast.

Attribution notice. This subpackage is derived from RadioFisher by Phil Bull and
Pedro G. Ferreira (2013--2014), described in Bull, Ferreira, Patel & Santos
(2015), "Late-time cosmology with 21cm intensity mapping experiments", ApJ 803,
21. The CHIME configuration (chime.py) is S. Foreman's, from his chime-update
branch of RadioFisher. The HI bias table (castorina.py) was computed by
E. Castorina for the PUMANoise code. It was modified: cut to the CHIME path in
2026 in the WVURAIL fork (https://github.com/WVURAIL/RadioFisher, release 1.2.0,
commit be8c93b), and moved into RFIsher by D. Gormley in 2026, keeping only the
code RFIsher and its studies call. Licensed under the Academic Free License
version 3.0 (LICENSE in this directory; NOTICE lists the credits). The rest of
RFIsher is under the MIT licence.

Call sequence of a forecast of one redshift bin (rfisher.forecast does this):

    load_power_spectrum, background_evolution_splines   cosmology inputs
    prepare_bin                                         one bin, direct BAO derivative
    quadrature.radial_edges, angular_edges              segment boundaries
    quadrature.quadrature_segments, integrate_segments  the Fisher matrix, with the '_Pres' row
    results.summarize_fisher                            clean covariance and first-order bias

simpson.fisher is the historical Simpson-grid route, kept for the CHIME
Overview reproduction and the ae723f7 fixture.
"""
from . import chime
from .baofisher import (
    Cnoise,
    Csignal,
    DirectBAODerivative,
    background_evolution_splines,
    fisher_integrands,
    interferometer_response,
    load_power_spectrum,
    prepare_bin,
    spline_pk_nobao,
)
from .results import FisherResult, ProjectedResult, summarize_fisher

# The release of the WVURAIL fork this code was taken from (tables record it in their provenance).
SOURCE = {"url": "https://github.com/WVURAIL/RadioFisher", "version": "1.2.0",
          "commit": "be8c93baebc87b0a5fa7826062d799e3290bf5d7"}

__all__ = [
    "SOURCE",
    "Cnoise",
    "Csignal",
    "DirectBAODerivative",
    "FisherResult",
    "ProjectedResult",
    "background_evolution_splines",
    "chime",
    "fisher_integrands",
    "interferometer_response",
    "load_power_spectrum",
    "prepare_bin",
    "spline_pk_nobao",
    "summarize_fisher",
]
