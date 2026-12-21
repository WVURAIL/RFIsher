# Local finite-amplitude check

The FiniteBAOModel helper provides a focused check of the BAO-only local
response. Tests compare its derivatives, likelihood gradient, and Hessian
with the six-coordinate Fisher calculation. The table remains first order.
The helper accepts supplied mode arrays. The search that uses it is
`limits.search_limit`, run for a table by `rfisher limits`, which writes each
search as it ends and reuses it with `--resume`. A finite-amplitude result is
specific to this model and does not establish physical calibration of a
detector proxy.

The searched limits and power limits of the dissertation's CHIME channels are
recorded in `tests/data/power_limits_6358b525.json`, with its sources.

`FiniteBAOModel.fit` is one start of a bounded quasi-Newton fit. Its
`optimizer_success` says only that the solver stopped by its own criteria; it
does not show a minimum, nor the lowest of several. Each fit therefore also
returns, at full precision, the shift of D_V over its clean error
(`dv_shift_over_sigma`), the objective, the smallest eigenvalue of the
curvature in units of the clean errors, the Newton step -H^-1 g to the local
minimum (in the parameters and in D_V over its error) with the EDM, and the
quadrature orders when the model was given them. The search
(`limits.fit_power`) fits each power from three starts, keeps the lowest
objective, and accepts a fit only with no active bound, positive curvature
and a Newton step in D_V below 0.01 of its error. Three starts do not show a
global minimum, and the search samples a grid of powers: it does not show
that every power below its limit is accepted. Nothing in this package rounds
a fitted shift.

The fitter enforces the physical bounds after converting from scaled
optimizer coordinates. This avoids rejecting an exact zero damping variance
when subtraction roundoff reconstructs it as a tiny negative value. A bound
reached this way is still reported in `active_bounds`.
