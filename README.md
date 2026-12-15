# RFIsher

RFIsher computes the first-order BAO distance bias from additive residual
power, by default flat DTV power: F delta_theta = B, with residual power replacing one model derivative
in B (Amara & Refregier, 2008, equations 7-8). The clean covariance is unchanged.

The residual template is P_DTV = 1 mK^2 at every forecast mode. Its amplitude
a is additive covariance power in mK^2. The response is bias / sigma per mK^2,
and a_tol = 1 / abs(response_dv). These are local first-order model tolerances:
the table ends there. A power limit (a finite fit at the limiting power, a
tolerance shared among the channels of a redshift bin) is computed downstream
of this package, by the dissertation's scripts. A zero response has no
tolerance: the row records `"a_tol": null` and `"unbounded": true`, and the
JSON is strict (no Infinity).

Quadrature weights supply the integration measure. Do not divide by the
number of numerical grid points. Refining that grid must leave the residual
power unchanged.

## Run

    rfisher table --out out/table --workers 4
    rfisher figures --table out/table/channel_table.json --out out/figures
    rfisher overview --out out/reference
    python -m pytest -q

The table uses the adopted cosmology, inter-cylinder baselines, six fitted
parameters (A, s_NL, alpha_perp, alpha_parallel, fs8, bs8), and 8,760 retained
hours. The Overview command repeats the clean reference forecast (its test compares with this package's own
earlier result, the 15 bins fitted jointly with s_NL shared; tests/test_overview.py).
Each channel shares the damping s_NL with the survey, as the CHIME Overview
forecast shares it across its bins: the channel takes the rest of the survey's
information on s_NL as a prior (docs/SHARED_DAMPING.md). `--damping local` fits
s_NL on each channel alone, as the table did before.

The last printed digits of the table depend on the smooth and oscillatory parts RadioFisher fits to the
P(k) table (`spline_pk_nobao`), which move between NumPy and SciPy builds: up to 3e-5 of a tolerance on
the near-cancelling channels 16 and 21. The fitted parts of record are shipped
(`src/rfisher/data/pk_cmbspa2026_fit.dat`, with their SHA-256 and the versions that made them);
`inputs.cosmology(frozen=True)` uses them in place of the fit. The P(k) tables cover flat LambdaCDM only
(w0 = -1, wa = 0): another dark energy or curvature is refused, since CAMB would not see it.

The baseline density is the packaged inter-cylinder n(x), interpolated linearly between its knots. The
physical pairs start at 22 m; the interpolation gives the bin below 22 m a small positive weight, as the
published density does. The dissertation reports the sensitivity to that convention.

Schema v3 identifies the additive-power normalization. Earlier tables must
not be interpreted in these units. The simple model assigns temperature Tsys*x to the retained shelf ratio x
and distributes its squared amplitude uniformly over the supported forecast
modes. Each row records the resulting coefficient in a = power_scale*x**2.
This is a stated normalization assumption, not a measured sky calibration.

## Other bands, residuals and targets

The DTV study is the default case. Any set of channels is given as a CSV
with the columns channel, low_mhz and high_mhz and an optional role, and it
is passed with `--bands`. Every band must lie below the 21 cm rest frequency
and inside the telescope's band (CHIME: 400 to 800 MHz). With the survey
damping (the default), a band must also lie inside the survey's bins (404.6 to
789.2 MHz): a band outside them, or partly outside, is refused, and
`--damping local` fits it alone.

The residual template is a function f(k, mu, cn, cs) that returns the
residual power in mK^2 at each forecast mode. The tolerance is then in units
of the template amplitude, and the temperature normalization of the flat DTV
template is recorded as None. The template is evaluated at 0 <= mu <= 1 and
the quadrature doubles that half: it stands for f(k, |mu|), even in mu. A
template with a sharp edge in k or mu declares it as attributes of the
function, `f.k_breaks` (Mpc^-1) and `f.mu_breaks`; the quadrature puts a
segment boundary there. Without one, a feature narrower than the node
spacing can fall between every node and get no weight. A template with
parameters names itself and them in `f.model`, which the table records;
otherwise the table records "module:function", so a lambda or nested function
is refused. Named templates are kept in
`residual.TEMPLATES`, which holds only `flat` at present. A template is passed
in Python as `template=` or on the command line as `--template flat` or
`--template package.module:function`.

The D_V tolerance is always computed. With `--target`, each row also gives
the tolerance on aperp, apar or fs8, and `target_tolerance` accepts any
weighted sum of the fitted parameters.

    rfisher table --out out/custom --bands my_bands.csv --target apar

## Using another Fisher code

A Fisher backend is a module-level function of (band, template, telescope)
that returns F with a '_Pres' row and column, the parameter names, z_center, a
normalization that may be None, and a declaration of what it computes: its
model, the units of the template amplitude, its support and its quadrature
(`forecast.radiofisher` lists the keys). A table made by another backend
records that declaration in place of RadioFisher's cosmology, experiment and
quadrature. The seam is plain functions and plain data: the telescope is a
dict (below), the interferer is the template f(k, mu, cn, cs), and
`tolerance.tolerance(F, names)` turns any backend's F into the residual limit
of the channel. RadioFisher's BAO forecast is the default backend, and others are added to
`forecast.BACKENDS` or passed to `build_table` as `backend=`. A name is
resolved to its function before the workers start, so workers started by
spawn or forkserver (the Linux default from Python 3.14) import the function by
name; a lambda or nested function is refused when there is more than one worker. For a single forecast,
`rfisher.tolerance.target_tolerance(F, names, weights, fitted,
bias_projection=B)` takes the Fisher matrix F without the residual and the
projection B in the order of names.

## Telescopes

`--telescope` selects chime, the only telescope shipped. A telescope is plain
data: a dict of the keys `rfisher/radiofisher/chime.py` lists (geometry,
T_sys(z), survey band, area, channel width and the n(x) baseline-density
file). `inputs.TELESCOPES` names it and `inputs.EXPERIMENTS` holds it, so
another telescope is one more entry in both. Only CHIME has an inter-cylinder
selection; another telescope uses its n(x) file as given. The survey damping
prior uses CHIME's Overview bins, so another telescope needs `--damping local`
(each channel fits its own s_NL).

The nonlinear module is a focused local BAO-model validation helper, separate
from table generation. See docs/PAPER_CODE_MAP.md.

## The forecast backend and its licence

The BAO Fisher forecast is RadioFisher's (Bull, Ferreira, Patel & Santos 2015,
"Late-time cosmology with 21cm intensity mapping experiments", ApJ 803, 21),
cut to the CHIME path in the WVURAIL fork (release 1.2.0, be8c93b) and kept
in the subpackage `src/rfisher/radiofisher` with its tests in
`tests/radiofisher`. Only the code RFIsher and its studies call was moved; the
nominal arrays, the dish mode, the plotting helpers and the table writers of
the fork were left out. Philip Bull and Pedro G. Ferreira wrote RadioFisher
(2013 to 2014); Simon Foreman wrote the CHIME configuration; E. Castorina
computed the HI bias table. Cite Bull et al. (2015) if you use the forecast.

Licences: `src/rfisher/radiofisher` and `tests/radiofisher` are under the
Academic Free License 3.0 (`src/rfisher/radiofisher/LICENSE`, with the credits
and the changes in `src/rfisher/radiofisher/NOTICE`). Everything else in
RFIsher is under the MIT licence (`LICENSE`).

The segmented Gauss-Legendre quadrature (`radiofisher/quadrature.py`) is the
standard route. The historical Simpson grid (`radiofisher/simpson.py`) is kept
only for what was recorded on it: the CHIME Overview reproduction
(`rfisher overview`) and the full-code fixture of RadioFisher ae723f7.

## Changes

Unreleased. NumPy >= 1.26.4 and SciPy >= 1.11.4 are declared, and CI tests those
floors: the OpenBLAS in the NumPy 1.23 wheel gives wrong results in five forecast
tests on AVX-512 runners (up to 0.33% in sigma(D_V)).

2.0.0 (2026-12-14). The separate `radiofisher` package is no longer needed:
its forecast lives in `rfisher.radiofisher` (see above). Every forecast output
is bit-identical to RFIsher 1.2.0 with RadioFisher 1.2.0
(`tools/compare_backend.py`). The nominal arrays chord, hirax, kko, gbo and
hcro are gone from `--telescope`. Tables record the backend subpackage and the
RadioFisher release it was taken from in `provenance.radiofisher`.
