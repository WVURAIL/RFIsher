"""The science cases, one folder each: what a forecast measures, and how much interference it tolerates.

    bao  the distance from baryon acoustic oscillations in 21 cm maps, one answer per band, since a band's frequency
         is its redshift
    adapt  closed forms that carry the same allowance to pulsar timing and FRB counts, and the growth of the error
           from any Fisher matrix: starting points for another science, not forecasts

A case takes its telescope, cosmology and interferer from the other folders. Its own inputs, its fitted parameters and
what counts as too much interference stay in its folder, because they do not carry over to another case.
"""
