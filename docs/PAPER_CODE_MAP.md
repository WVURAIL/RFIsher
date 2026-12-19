# Calculation and validation

The BAO modules (forecast, radiofisher, tolerance, results, damping, overview, table, nonlinear, limits, shared) are in
science/bao/.

| Step | Implementation | Check |
|---|---|---|
| Fixed cosmology, instrument and exposure | cosmologies/; telescopes/ (chime.py, baselines.py) | Input checks; clean Overview reproduction |
| Channels and the interferer's spectrum | rfi/ (dtv.json, dtv.csv; dvbt2_za.json, dvbt2_za.csv for HIRAX); bands.py | Band list; sinc^2 of a level channel |
| Flat unit additive residual in mK^2 | residual.unit_power | Noise independence and grid-invariant normalization |
| Clean Fisher matrix and residual projection | radiofisher.py (the model); forecast.py (the quadrature) | Quadrature convergence; upstream reference |
| Six-parameter solve and distance projection | tolerance.py; results.py | Known-answer covariance and bias tests |
| Damping shared with the survey | damping.py; survey bins of overview.py | Prior equals the joint fit that shares s_NL |
| First-order channel tolerance | table.py | Rebuilt schema-v3 table |
| Local finite-amplitude model, with the damping prior | nonlinear.py | Derivative, gradient and Hessian checks |
| Searched power limit: finite fits up to a shift of zeta errors | limits.py | Rules on a known shift; one fit, and the searches of channels 21, 29 and 37 (RFISHER_SLOW=1), against the dissertation's record |
| Shared tolerance of a redshift bin | shared.py | The dissertation's record of every channel |

The dilation convention is alpha_V = D_V(fid) / D_V, so the physical distance
bias has the opposite sign to response_dv. The tolerance uses its magnitude.
The residual is additive covariance power. Noise, baseline density, the
foreground mode limit, and nonlinear scale belong to the clean forecast.
The integration grid is not a physical sample count.
The table uses 8,766 retained hours (a Julian year). Keeping a fraction kappa of the data
needs 1/kappa of that time for the same clean errors; a kept residual that
grows the error is costed downstream, not here.

The table ends at the local first-order tolerance a_tol. The power limit of a
channel is the smaller of its searched limit (limits.py) and its shared
tolerance (shared.py), from the table's rows; everything after the power
limits is computed downstream.

## Figures in docs/figures

| File | Drawn by | Status |
|---|---|---|
| overview_reference.png | `rfisher overview` (`figures.overview_figure`) | current: the command redraws it |
| overview_cosmology.png | `figures.py` before 543633b (generator removed) | archival: the 6 MHz forecast in Planck 2018 and in cmbspa2026, kept as drawn on 2026-10-23; no current command draws it |

The channel plates and the summary are drawn from a table by `rfisher figures`
and are not kept in the repository.
