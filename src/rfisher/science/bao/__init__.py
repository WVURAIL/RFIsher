"""The BAO distance forecast and the residual power it tolerates in each band.

    forecast    a band and a residual give a Fisher matrix, by a registered backend (BACKENDS)
    radiofisher that backend: the BAO model of RadioFisher (AFL-3.0, see NOTICE)
    results     what a backend returns, and how a Fisher matrix is reduced
    damping     the survey's information on the damping s_NL
    tolerance   the residual power that shifts the distance by one standard error
    nonlinear   the same shift from a finite-amplitude fit
    limits      the searched power limit: the largest power whose finite fit stays within the criterion
    shared      the one-error tolerance of a survey redshift bin, shared among the channels in it
    power_limit the power limit, the smaller of the two, and its shelf limit (rfisher limits)
    table       one row per band; channel_table.json is the shipped table
    figures     the plates and summaries of a table
    overview    the CHIME Overview forecast, reproduced
    validation  the published CHIME pipeline's inputs and grid, for the tests

hydrogen.json holds the hydrogen density and names its bias table, hi_bias.csv.
"""
