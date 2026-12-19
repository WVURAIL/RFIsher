# RFIsher

RFIsher computes the first-order BAO distance bias from additive residual
power, by default flat DTV power: F delta_theta = B, with residual power replacing one model derivative
in B (Amara & Refregier, 2008, equations 7-8). The clean covariance is unchanged.

The residual template is P_DTV = 1 mK^2 at every forecast mode. Its amplitude
a is additive covariance power in mK^2. The response is bias / sigma per mK^2,
and a_tol = 1 / abs(response_dv). These are local first-order model tolerances:
the table ends there. The power limit of a channel is the smaller of two
library calls, not part of the table: the searched limit
(`rfisher.science.bao.limits.channel_limit`), the largest power at which a
finite-amplitude fit shifts the distance by less than zeta errors, and the
shared tolerance (`rfisher.science.bao.shared.shared_tolerances`), the
one-error tolerance of a survey redshift bin split among the channels in it.
A zero response has no
tolerance: the row records `"a_tol": null` and `"unbounded": true`, and the
JSON is strict (no Infinity).

Quadrature weights supply the integration measure. Do not divide by the
number of numerical grid points. Refining that grid must leave the residual
power unchanged.

## Run

RFIsher needs Python 3.12 or later.

    rfisher table --out out/table --workers 4
    rfisher figures --table out/table/channel_table.json --out out/figures
    rfisher overview --out out/reference
    python -m pytest -q

The table uses the adopted cosmology, inter-cylinder baselines, six fitted
parameters (A, s_NL, alpha_perp, alpha_parallel, fs8, bs8), and 8,766 retained
hours (a Julian year). The Overview command repeats the clean reference forecast on the same
segmented quadrature as the table (its test compares with this package's own
result, the 15 bins fitted jointly with s_NL shared; tests/test_overview.py).
Each channel shares the damping s_NL with the survey, as the CHIME Overview
forecast shares it across its bins: the channel takes the rest of the survey's
information on s_NL as a prior (docs/SHARED_DAMPING.md). `--damping local` fits
s_NL on each channel alone, as the table did before.

The last printed digits of the table depend on the smooth and oscillatory parts RadioFisher fits to the
P(k) table (`spline_pk_nobao`), which move between NumPy and SciPy builds: up to 3e-5 of a tolerance on
the near-cancelling channels 16 and 21. The fitted parts of record are shipped
(`src/rfisher/data/pk_cmbspa2026_fit.dat`, with their SHA-256 and the versions that made them);
`cosmologies.cosmology(frozen=True)` uses them in place of the fit. The physical constants are scipy.constants',
so results differ by a few parts in 1e9 between SciPy builds with different CODATA editions (SciPy 1.15
moved to CODATA 2022); the table's provenance records the SciPy version. The P(k) tables cover flat LambdaCDM only
(w0 = -1, wa = 0): another dark energy or curvature is refused, since CAMB would not see it.

The baseline density is the packaged inter-cylinder table in meters, n(d), converted to x = u / nu with the
forecast's speed of light and interpolated linearly between its knots. The
physical pairs start at 22 m; the interpolation gives the bin below 22 m a small positive weight, as the
published density does. The dissertation reports the sensitivity to that convention.

Schema v3 identifies the additive-power normalization. Earlier tables must
not be interpreted in these units. The simple model assigns temperature Tsys*x to the retained shelf ratio x
and distributes its squared amplitude uniformly over the supported forecast
modes. Each row records the resulting coefficient in a = power_scale*x**2.
This is a stated normalization assumption, not a measured sky calibration.

## Other bands, residuals and targets

The DTV study is the default case. `--rfi NAME` forecasts the bands of another
interferer of the `rfi/` folder. Any other set of channels is given as a CSV
with the columns channel, low_mhz and high_mhz and an optional role, and it
is passed with `--bands`. Every band must lie below the 21 cm rest frequency
and inside the telescope's band (CHIME: 400 to 800 MHz). With the survey
damping (the default), a band must also lie inside the survey's bins (404.6 to
789.2 MHz): a band outside them, or partly outside, is refused, and
`--damping local` fits it alone.

The residual template is a function f(k, mu, cn, cs) that returns the residual
power in mK^2 at each forecast mode. The tolerance is then in units of the
template amplitude. The temperature normalization applies to `flat` and to the
templates of `residual.spectrum`; for any other template it is recorded as None. The template is
evaluated at 0 <= mu <= 1 and the quadrature doubles that half: it stands for
f(k, |mu|), even in mu. A template with a sharp edge in k or mu declares it as
attributes of the function, `f.k_breaks` (Mpc^-1) and `f.mu_breaks`; the
quadrature puts a segment boundary there. Without one, a feature narrower than
the node spacing can fall between every node and get no weight. A template
with parameters names itself and them in `f.model`, which the table records;
otherwise the table records "module:function", so a lambda or nested function
is refused. An interferer is described in frequency: its spectrum S(nu)
across the band (a function of the offset from the band center in MHz, or a
two-column file of offset and relative level; only the shape counts) and
whether it is coherent or noise-like across frequency; `residual.spectrum(S,
coherent=...)` transforms it to k_par, with the comoving distance r_nu * nu /
nu_line along the line of sight as the forecast has it. The option is about
the frequency axis, not time: how steady the residual is in time decides how
much of it survives averaging, which is its amplitude, and the shape in k_par
comes from the frequency axis alone. A residual coherent across frequency has
one smooth complex amplitude that follows S, and a visibility is linear in its
power, so its template is |transform of S|^2 in k_par (no square root of S). A
residual noise-like across frequency, independent from one frequency to the
next, is flat in k_par for any S. The general rule transforms the
frequency-frequency covariance on both sides; these are its two limits. A
single narrow line, such as the DTV pilot, is also flat in k_par, since the
transform of a spike is flat. A file or table is interpolated linearly between
its rows, which must cover the band and be spaced finer than pi / (k_max *
r_nu / nu_line), about 0.37 MHz on CHIME's channel 29; a function must be
smooth on the scale of the quadrature nodes (about 0.05 MHz there) and is
refused when halving them moves the transform, so a narrow feature such as a
line goes in as a table. `flat` is the noise-like case, the ideal example and
the default; it belongs to no interferer and runs on the bands of any. `dtv` is a DTV channel, coherent across frequency with the same
level across the channel (6 MHz for ATSC): a top-hat of depth r_nu * width /
nu_line, whose power is sinc^2(k_par * depth / 2). The spectrum says nothing
about k_perp, so the template is uniform there. Both templates, and any from
`residual.spectrum`, have unit mean over the supported modes of the
temperature normalization, so a = power_scale * x**2 holds for either and
their tolerances compare directly. A template that depends on the channel
carries a `bind(cosmo, expt, k_range)` function, which `forecast.prepare`
calls with the prepared channel. A template is passed in Python as `template=`
or on the command line as `--template flat`, `--template dtv` or `--template
package.module:function`; the shipped templates run on CHIME, CHORD and HIRAX.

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
`rfisher.science.bao.tolerance.target_tolerance(F, names, weights, fitted,
bias_projection=B)` takes the Fisher matrix F without the residual and the
projection B in the order of names.

## Adapting the tolerance to other science

The BAO case holds the distance bias to zeta clean errors. A zero-mean residual is held to the growth of the
error that such a bias gives: the square of the root-mean-square error is the variance plus the squared bias
(Amara & Refregier 2008, Eq. 10), so the allowed growth is sqrt(1 + zeta^2) - 1, 41% at zeta = 1
(`adapt.allowance`). `rfisher.science.adapt` carries that allowance to two measurements that see a noise-like
residual only through the system temperature. It gives closed forms, not forecasts: a starting point for a pulsar
or FRB group to replace with its own model.

A residual that is noise-like across frequency and time adds its temperature T_sys * x to the system
temperature, T_eff = T_sys (1 + x), with x the level of the schema v3 normalization above.

- Pulsar timing. A radiometer-limited arrival time has an uncertainty of about the pulse width over the S/N,
  and its fractional error grows in proportion to T_rec + T_sky (Lorimer 2008, Living Rev. Relativ. 11, 8,
  Sec. 4.1, Eq. 8 of arXiv:0811.0762). Every timing-model error then grows by g = x (`timing_growth`), and the
  tolerance is x <= sqrt(1 + zeta^2) - 1 = 0.41 at zeta = 1 (`timing_tolerance`). Assumed: no pulse jitter,
  scintillation or red noise, which do not scale with T_sys.
- FRB counts. The detection threshold in fluence scales with T_rec + T_sky at a fixed S/N threshold (Lorimer
  2008, Sec. 3.1.1, Eq. 3). With N(>F) proportional to F^alpha the count falls as (1 + x)^alpha, and an error
  that scales as N^(-1/2) grows by g = (1 + x)^(-alpha/2) - 1 (`count_growth`). The tolerance is
  x <= (1 + zeta^2)^(-1/alpha) - 1 (`count_tolerance`): 0.64 at zeta = 1 for the CHIME/FRB Catalog 1 index
  alpha = -1.40 (CHIME/FRB Collaboration 2021, ApJS 257, 59, abstract; `CHIMEFRB_CATALOG1_ALPHA`) and 0.59 for
  the Euclidean -3/2 (`EUCLIDEAN_ALPHA`). At alpha = -2 it is the timing case. Assumed: count-limited errors,
  equal information per burst, a noise-like residual and no false triggers. A real-time search also sees a
  residual through its false-trigger rate, which this leaves out.

Both forms take x as the rise of the effective system temperature of the measurement. A residual in part of a
wideband measurement's band, such as one 6 MHz television channel of CHIME's 400 MHz, raises it less, and how much
depends on how the channels are weighted (`band_rise`, `band_tolerance`; flat source and T_sys across the band).
With inverse-variance weights an infinitely strong residual counts as removing its channels: one 6 MHz channel
raises T_eff by at most 0.76%, far below either allowance. With uniform weights the rise has no bound, and one
channel reaches the timing allowance at x = 7.2.

    from rfisher.science import adapt

    adapt.timing_tolerance(zeta=1.0)             # 0.414
    adapt.count_tolerance(alpha=-1.40, zeta=1.0)  # 0.641
    adapt.band_tolerance(adapt.timing_tolerance(), fraction=6 / 400, weighting="uniform")  # 7.23

For another measurement, or a better model of these two, compute the measurement's own Fisher matrix without and
with the residual's noise and compare the growth with the allowance:

    g = adapt.fisher_growth(F_clean, F_residual, names, {"f0": 1.0})  # sigma_residual / sigma_clean - 1
    g <= adapt.allowance(zeta=1.0)

A residual that biases the fit rather than adding noise goes through the same seam as the BAO case:
`target_tolerance(F, names, weights, fitted=names, bias_projection=B)` with B = J^T N^-1 r, the projection of the
residual's template r through the measurement's Jacobian J and noise covariance N, gives the amplitude at which
the bias reaches one error (`tests/test_adapt.py` has a toy timing fit of each). A forecast of FRB dispersion
measures as a Fisher backend is in development (draft PR #25, `frb-backend`).

## Layout

| Module | What it holds |
|---|---|
| `science/bao/` | the BAO science case: the files below, `nonlinear.py`, `overview.py`, `figures.py`, the hydrogen inputs `hydrogen.json` (the density fit and the sources) and `hi_bias.csv`, and the shipped `channel_table.json` |
| `science/bao/radiofisher.py` | the BAO Fisher model derived from RadioFisher (AFL-3.0): background, HI signal, instrument noise, the integrands of one bin, and the published code's background and Simpson grid as its last section (validation only). It imports nothing from RFIsher and knows no telescope |
| `science/bao/results.py` | the backend seam: `BackendResult`, `Backend`, `DECLARED`, and `summarize_fisher` |
| `science/bao/forecast.py` | the segmented Gauss-Legendre quadrature and the default backend `radiofisher` |
| `telescopes/` | the telescope registry (`TELESCOPES`, `experiment()`), `chime.py` (CHIME's values from the Overview), `chord.py` (the nominal CHORD), `hirax.py` (the nominal HIRAX) and `baselines.py` (the baseline-density builder) |
| `cosmologies/` | the fiducial cosmologies, one JSON file each (`planck2018`, `cmbspa2026`): the values, their source and the P(k) table |
| `science/bao/validation.py` | the published codes' inputs (`published()`), the Overview on the published grid (`published_overview()`) and the adaptive check (`adaptive_fisher`) |
| `rfi/` | the interferers, one JSON file each (`dtv`, `dvbt2_za`) with its bands in a CSV file: the spectrum, its source and the bands |
| `science/bao/tolerance.py`, `damping.py`, `table.py` | the tolerance solve, the shared damping and the channel table |
| `science/bao/limits.py`, `shared.py` | the power limit: the finite-amplitude search of a channel, and the tolerance shared among the channels of a redshift bin |
| `science/adapt.py` | the allowance carried to pulsar timing and FRB counts in closed form, and the error growth from any Fisher matrix |
| `residual.py` | the template: how an interferer's power is shaped in k |
| `data/` | the baseline-density and P(k) tables |

## Adding a telescope, a cosmology or an interferer

- A telescope is one entry in `telescopes.TELESCOPES`: a `telescopes.Telescope` with its description, a
  dict of the keys `telescopes/chime.py` and `telescopes/chord.py` list (mode `icyl` or `idish`, geometry,
  T_sys(z), band, area, channel width), its baseline tables by selection (`'n(d)'` files in meters, built
  with `telescopes.baselines.build`; the first selection is the default) and its survey bins, if it has
  them. `--telescope` selects it. chime, chord and hirax are shipped; chord is a nominal CHORD
  (a 22 x 24 grid of 6 m dishes) and hirax a nominal HIRAX (the planned 32 x 32 grid of 6 m dishes, 7 m
  apart), not designs of record. A dish array's table can spread each baseline over the uv coverage of its
  two apertures (`telescopes.baselines.build_aperture`), so that no bin inside the array is empty and the
  forecast does not depend on the bin width; chord's and hirax's are built that way. A telescope without
  survey bins needs `--damping local` (each channel fits its own s_NL) and cannot run `rfisher overview`.
- A cosmology is one file, `cosmologies/NAME.json`, with its description, its source, its parameters and its
  P(k) table (a file in `data/` or an absolute path, built with `pk_cache.build_pk_cache`, which needs the
  optional camb). Nothing else is edited: every file in the folder is listed by name. `forecast.band_fisher(..., cosmology=NAME)`
  and `rfisher overview --cosmology NAME` use it; the channel table uses the default cosmology. The model
  is flat LambdaCDM: `radiofisher.check_flat_lcdm` refuses curvature and w0-wa dark energy.
- An interferer is one file, `rfi/NAME.json`, with its label, its description, its source, its spectrum
  (`level` or a two-column file) and whether it is coherent across frequency, and its bands in a CSV file
  beside it. The bands may have any widths and leave gaps. Nothing else is edited. `--rfi NAME` forecasts its
  bands and `--template NAME` uses its spectrum; without the second, the template is `flat`. The same service in
  another country, with other bands, is another file. A template written directly
  in k is a function f(k, mu, cn, cs); one that depends on the channel also carries `bind(cosmo, expt,
  k_range)`, which returns the channel's template.

## A forecast with three choices: the CHIME Overview

One call forecasts one band with three choices made by name: the telescope, the cosmology and the
interferer. The CHIME Overview reproduction (`overview.py`, `rfisher overview`) is that call with CHIME on
all its baselines, Planck 2018 and no interferer, over the Overview's 15 redshift bins:

```python
from rfisher import telescopes
from rfisher.science.bao import forecast, overview
from rfisher.bands import Band, RedshiftBin

bins = overview.overview_bins("chime")  # pairs of telescopes.SURVEY_Z_EDGES["chime"]
# template=None: no interferer
F, names, p = forecast.band_fisher(
    RedshiftBin(*bins[4]), telescope="chime", baselines="all", cosmology="planck2018", template=None
)
result = overview.forecast(bins, telescope="chime", cosmology="planck2018")
result["sigma_dv"]  # sigma(D_V)/D_V per bin, s_NL shared across the bins

# the same call for a band given by frequency, with the flat DTV residual as the interferer
F, names, p = forecast.band_fisher(Band(0, 600.0, 606.0), cosmology="planck2018")  # names end with '_Pres'
```

`overview.py` holds only what is the Overview's own: the bins (a telescope's survey bins; a telescope
without them is refused), the parameters that vary per bin (A, b sigma_8, f sigma_8 and the two dilations)
and the one shared (s_NL), and their combination into sigma(D_V)/D_V. On the command line,
`rfisher overview --telescope chime --cosmology planck2018` (the defaults). The forecast uses the exact
flat-LambdaCDM background (`radiofisher.background`). The published Overview values come from the published
inputs, the published background and the published code's grid: `validation.published_overview()` applies
`validation.published()` (with the growth index 0.55) to the same cosmology and telescope and integrates on
`radiofisher.background_evolution_splines` (see Credits and licences below).

The nonlinear module is a focused local BAO-model validation helper, separate
from table generation. See docs/PAPER_CODE_MAP.md.

## Credits and licences

The BAO Fisher model is RadioFisher's (Bull, Ferreira, Patel & Santos 2015,
"Late-time cosmology with 21cm intensity mapping experiments", ApJ 803, 21),
in `src/rfisher/science/bao/radiofisher.py`. Philip Bull and Pedro G. Ferreira wrote
RadioFisher (2013 to 2014); Simon Foreman wrote the CHIME configuration of the
CHIME Overview forecast (CHIME Collaboration 2022); E. Castorina computed the
HI bias table. Cite Bull et al. (2015) if you use the forecast.

`src/rfisher/science/bao/radiofisher.py`, `src/rfisher/data/nx_CHIME_800.dat` and
`src/rfisher/science/bao/hi_bias.csv` are under the Academic Free License 3.0
(`LICENSE-AFL-3.0`). Everything else in RFIsher
is under the MIT licence (`LICENSE`). `NOTICE` lists the credits and the
modifications.

The forecast uses the SI speed of light (`scipy.constants.c`), the measured
21 cm frequency 1420.405751768 MHz (Hellwig et al. 1970), a brightness
prefactor computed from constants and the 21 cm emission rate of Gould (1994),
CHIME's channel width 400 MHz / 1024 and a Julian year. The baseline densities
are tables in meters (`nd_CHIME_inter.dat`, `nd_CHIME_all.dat`, built from the
array layout by `rfisher.telescopes.baselines`), which the forecast converts to
x = u / nu with its own speed of light.

Every forecast, the CHIME Overview reproduction (`rfisher overview`)
included, integrates over (k, mu) with the segmented Gauss-Legendre
quadrature (`forecast.py`), which puts a segment boundary at
every sharp edge of the integrand (mode cuts, baseline knots, BAO template
knots). The Simpson grid of the published RadioFisher code is kept only as a
validation reference (the last section of `radiofisher.py`, not a forecast route):
the tests compare it, and the integrands, with the numbers of the full code at
commit ae723f7 (`tests/data/reference_ae723f7.json`). No command
reaches it. Those codes used other inputs (c = 300000 km/s, 1420.406 MHz,
188 mK, 0.390 MHz, a 365-day year and RadioFisher's baseline table in x);
`validation.published()` applies them, and they appear nowhere else. To
repeat the Overview's 15 bins on the published grid with those inputs, for a
comparison with the published CHIME pipeline:

```python
from rfisher.science.bao import validation

published = validation.published_overview()  # Planck 2018, all baselines, clean, published inputs
published["sigma_dv"]  # sigma(D_V)/D_V per bin, as RFIsher 2.0.0 gave them
published["sigma_fs8"]  # sigma(f sigma_8) per bin
```

## What is not here, and where to find it

The backend keeps only what the CHIME forecast uses, plus the options another
telescope would set in its experiment dict (receiver polarizations `npol`,
beams `Nbeam`, aperture efficiency `effic`, foreground-cut factor `kfg_fac`).
The rest of the RadioFisher lineage is elsewhere:

- The original RadioFisher, about 33,000 lines of Python: the other
  experiments, galaxy surveys and CMB priors, the full parameter set, curved
  and w0-wa backgrounds, the switches for the RSD, volume and other dilation
  derivatives (`use`), the foreground residual `epsilon_fg`, and the plotting
  scripts.
  `philbull/RadioFisher`, last commit fe25f96 (2020-11-24).
- The published CHIME Overview pipeline: the CHIME configuration, the baseline
  scripts and the forecast and plotting scripts (`chime2021/`).
  `sjforeman/RadioFisher`, branch `chime-update` (99a80dd). The branch
  `chord-update` (4a75e22) is an earlier state of the same work, five commits
  behind `chime-update`.

## Changes

Next release. `rfisher.science.adapt`: the allowance sqrt(1 + zeta^2) - 1, its closed forms for radiometer-limited
pulsar timing and count-limited FRB science, the rise of the system temperature from a residual in part of the
band, and the error growth from any pair of Fisher matrices (README, "Adapting the tolerance to other science").
No forecast number changes.

3.0.0 (unreleased). Every forecast number changes: the forecast uses the SI
speed of light (299792.458 km/s, was 300000), the measured 21 cm frequency
(1420.405751768 MHz, was 1420.406), a brightness prefactor computed from
constants (191.06 mK, was 188), CHIME's channel width 400/1024 = 0.390625 MHz
(was 0.390) and a Julian year of 8766 h (was 8760 h, also the default retained
hours). `radiofisher/units.py` is removed; each constant lives in the module
that uses it. The baseline tables are in meters on the same bins as before
(`nd_CHIME_inter.dat` replaces `nx_CHIME_inter.dat`; `nd_CHIME_all.dat` is
CHIME's all-baseline table), converted to x with the forecast's speed of
light; experiments give `'n(d)'` (meters) or `'n(x)'` (x). The single-valued
switches `use` and `epsilon_fg` are removed. The published inputs live only in
`validation.published()`, and with them the ae723f7 fixture and the
published-grid Overview are unchanged bit for bit. Tables name the original
RadioFisher (philbull/RadioFisher, fe25f96) as the source of the BAO model.

Also in 3.0.0, a new layout with every forecast number unchanged bit for bit
(`tools/compare_backend.py`): everything that belongs to the BAO measurement
is in `rfisher.science.bao`, so `rfisher.forecast`, `rfisher.tolerance` and the
other BAO modules are now `rfisher.science.bao.forecast` and so on, with no
aliases; `rfisher.channel_fisher`, `build_table`, `read_table` and `tolerance`
are still there. The derived model is one AFL-3.0 file,
`science/bao/radiofisher.py` (the subpackage `rfisher/radiofisher/` is gone), with
`LICENSE-AFL-3.0` and `NOTICE` at the root; the segmented quadrature is in
`forecast.py`, the backend seam in `results.py` and the published inputs and
the adaptive check in `validation.py`, all in the same folder. The telescopes are in
`rfisher.telescopes` and the cosmologies in `cosmologies/` (was `inputs.py`). The backend functions have PEP 8 names
(`noise_power`, `signal_power`, `hubble_ratio`, `brightness_temperature`,
`system_temperature`, `hi_density`, `hi_bias`, `growth_rate`, `simpson_fisher`,
`simpson_grids`; `validation.adaptive_fisher`), with no aliases for the old
ones; dictionary keys are unchanged. The background and T_b are flat LambdaCDM
only (`check_flat_lcdm` refuses curvature and w0-wa, as the P(k) tables do).
`damping.with_prior` is removed; use `tolerance.with_damping_prior`. The
CHIME Overview reproduction is the forecast call with three named choices
(`forecast.band_fisher`: telescope, cosmology, interferer or none), with
bands given by redshift (`bands.RedshiftBin`) or frequency (`bands.Band`);
`overview.prepared_bin` is removed, and `rfisher overview` takes
`--telescope` and `--cosmology`.

Also in 3.0.0, the forecast's background is exact for flat LambdaCDM
(`radiofisher.background`): H(z) in closed form, r(z) by quadrature, and the
linear growth factor and rate from the integral form of the growing mode
(Heath 1977), in place of 500 interpolated samples, the trapezoid rule and
f = Omega_m(z)^0.55. Against the table with the accurate constants, a_tol moves by at most 0.4%
(channel 16) and sigma(D_V)/D_V by -0.013% to -0.028%; the sign changes of
the response stay at channels 16.09, 21.15 and 29.44. The published
background (`radiofisher.background_evolution_splines`, with the growth
index 0.55 of `validation.published()`) serves the published path only. The
background holds matter and Lambda only: radiation is left out, as in
RadioFisher and the CHIME Overview forecast. With Omega_r h^2 = 4.18e-5
(photons at T_CMB = 2.7255 K plus N_eff = 3.046 massless neutrinos), E(z)
would be higher by about 1.9e-4 at 800 MHz and 5.0e-4 at 400 MHz.

Each cosmology is one entry in `cosmologies.COSMOLOGIES`
(`cosmologies.FIDUCIALS`, `PK_TABLES`, `FIT_TABLES` and `COSMOLOGY_NAMES`
are folded into it).

Interferers are described in frequency (`residual.spectrum`: a spectrum across
the band, coherent or noise-like across frequency) and transformed to k_par.
Each is one file in `rfi/` with its bands: `dtv` (a DTV channel, coherent and
level across the channel, sinc^2 in k_par; its bands were
`data/dtv_channels.csv`). `--rfi` selects the bands, and the template stays
`flat` (the noise-like case) unless `--template` names another.

Each telescope is one entry in `telescopes.TELESCOPES` (`telescopes.EXPERIMENTS`
and `SURVEY_Z_EDGES` are folded into it), with its own baseline selections;
`--telescope chord` adds the nominal CHORD and the dish interferometer mode.
Dish forecasts count no baseline shorter than one dish, as in RadioFisher.

CHORD's baseline table (`nd_CHORD.dat`) spreads every pair over the uv
coverage of its two apertures, as HIRAX's does. Counted at their lengths, the
6.3 m x 8.5 m grid's baselines left 302 of the 652 bins between 6 and 236 m
empty, so the forecast gave those modes no weight and the CHORD limits moved
with the bin width. Every CHORD number changes (channel 29: sigma(D_V)/D_V
1.000% to 0.929%, a_tol 1.67e-9 to 7.12e-10 mK^2). `chord.py` now states the
inputs without a published value: the sources give 512 dishes on a 22 x 24
grid that is not fully populated (every point is filled here), and the 6.3 m
and 8.5 m spacings are not found in a published source.

`--telescope hirax` adds a nominal HIRAX (`telescopes/hirax.py`: the planned
1024 dishes of 6 m on a 32 x 32 grid 7 m apart, 400 to 800 MHz in 1024
channels, a 50 K target system temperature and 15,000 deg^2, each with its
source). Its baseline table spreads every pair over the uv coverage of its
two apertures (`baselines.aperture_density`), so no bin inside the array is
empty and the forecast is stable to the bin width. `--rfi dvbt2_za` adds
South African DVB-T2 television, the 8 MHz UHF channels 21 to 48 (470 to
694 MHz), all inside HIRAX's band:

    rfisher table --out out/hirax --telescope hirax --rfi dvbt2_za --damping local

The code is formatted with `ruff format` (ruff 0.17, pinned in the test extra;
CI runs `ruff format --check`); aligned tables and inline data keep their
layout between `# fmt: off` and `# fmt: on`.

Python 3.12 is the minimum. NumPy >= 1.26.4 and SciPy >= 1.11.4
are declared, and CI tests those floors: the OpenBLAS in the NumPy 1.23 wheel
gives wrong results in five forecast tests on AVX-512 runners (up to 0.33% in
sigma(D_V)).

2.1.0 (unreleased). `rfisher overview` runs on the segmented quadrature like
every other forecast; the Simpson grid of the published RadioFisher code is
kept only as a validation reference (`radiofisher/reference_grid.py`, formerly
`simpson.py`), and the ae723f7 fixture test is unchanged. Against refined
integrals (`tools/check_convergence.py`, record
`tools/convergence_2026-12-14.json`: the 15 Overview bins, channels 14, 21,
29, 36 and 37 and the fixture's shelf residual) the quadrature at its
production orders is within 2e-9 of the converged sigma(D_V)/D_V and 3e-7 of
the tolerance in every case; the published grid is 0.1% to 1.2% off in
sigma(D_V)/D_V and up to 140% in the signed responses. The Overview
reproduction therefore moves by -1.13% to +0.56% per bin, which is the
published grid's integration error. Every other output (tolerance table,
joint forecast, spectra, direct covariances, the fixture bin) is bit-identical
to 2.0.0 (`tools/compare_backend.py`). The backend is brought to current
Python (PEP 8 layout and names inside functions, type hints on public
signatures, unit conversions from `scipy.constants` and `math`, lint rules E,
W, F, I, UP, B and Q across the package), with the unread pivot k_piv and the
unread shot-noise column of the Castorina bias table removed and every output
unchanged bit for bit; "What is not here" says where the rest of RadioFisher
lives.

2.0.0 (2026-12-14). The separate `radiofisher` package is no longer needed:
its forecast lives in `rfisher.radiofisher` (now `rfisher.science.bao.radiofisher`). Every forecast output
is bit-identical to RFIsher 1.2.0 with RadioFisher 1.2.0
(`tools/compare_backend.py`). The nominal arrays chord, hirax, kko, gbo and
hcro are gone from `--telescope`. Tables record the backend subpackage and the
RadioFisher release it was taken from in `provenance.radiofisher`.
