# RFIsher

RFIsher computes how much residual radio interference each frequency channel of a 21 cm intensity-mapping survey
tolerates before it biases the survey's baryon acoustic oscillation (BAO) distance by more than its statistical
error. The residual enters a Fisher forecast as one more parameter, and RFIsher solves for the power that shifts the
fitted distance by zeta errors.

## Quick start

RFIsher needs Python 3.12 or later.

    pip install rfisher
    rfisher limits --out out/limits --channels 29

The command takes the channel table shipped with the package, CHIME (the CHIME Overview's telescope, on its
inter-cylinder baselines, one retained year) in each 6 MHz ATSC television channel, 14 to 36, and channel 37, the
control, with a flat residual. It writes the power limit and the shelf limit of channel 29 to
`out/limits/power_limits.csv`:

| Column | What it holds |
|---|---|
| `channel`, `role` | the channel number and its role (`dtv`, or `control` for channel 37) |
| `low_mhz`, `high_mhz` | the band [MHz] |
| `searched_limit_mK2` | the largest residual power [mK^2] at which a finite-amplitude fit shifts the distance D_V by less than zeta statistical errors |
| `shared_tolerance_mK2` | the tolerance of the survey redshift bin the channel lies in, split equally among the television channels in that bin (empty for the control) |
| `power_limit_mK2` | a_lim, the smaller of the two |
| `set_by` | which of the two sets it: `searched_limit` or `shared_tolerance` |
| `shift_at_limit_over_sigma` | the shift of D_V in a finite-amplitude fit at a_lim, in statistical errors, signed: the search's own last fit where the searched limit sets a_lim, and a fit made at the shared tolerance where that sets it (empty with `--no-fit-at-limit`) |
| `fit_at_limit`, `accepted_at_limit`, `orders_converged_at_limit` | that fit's state: which fit it is (`search`, `fit`, or empty where a_lim is not fitted), whether it is accepted, and whether its refits stopped changing before the largest orders |
| `power_scale` | beta_c = T_sys^2 / M_c [mK^2], which converts a level to a power: a = f_c * power_scale * x^2 |
| `x_lim`, `x_lim_db` | the shelf limit: the interferer's level, as a fraction of the system temperature T_sys, at which its power reaches a_lim at full coupling, and 10 log10 of it |
| `x_tol`, `x_tol_db` | the same at the coupling f_c (`--coupling`), x_lim / sqrt(f_c) |

For channel 29 the power limit is 1.71e-10 mK^2, set by the shared tolerance, and the shelf limit is 1.94e-6, or
-57.13 dB. A search takes ten to forty minutes per channel on one CPU where its refits end at orders (4, 8) or
(8, 16). CHIME's channels 16 to 18 refit up to orders (16, 32) and (32, 16), which takes hours and holds about
30 GB each. Without `--channels` every channel is searched, one per worker process (`--workers`, by default every
CPU), so give as many workers as memory allows. Each search is written to `out/limits/searches` as it ends, each
fit at a shared tolerance to `out/limits/fits_at_limit`, and `--resume` reuses them, so a run that stops can go
on. `power_limits.json` holds the same rows with each search's summary (`search`, at the searched limit) and the
fit at the power limit (`at_limit`). The shelf level x relates to the power by `a = f_c * power_scale * x**2`,
with `power_scale` = T_sys^2 / M_c and M_c the channel's mode volume (`normalization` in each table row).

A power limit is a limit on one channel. The shared tolerance splits the criterion of a redshift bin among the
channels that overlap it. Through the damping scale the bins share, a channel also shifts the bins it does not
overlap, so limits that each hold alone need not hold together. `rfisher limits` therefore sums the first-order
shift of every survey bin over the counted channels it searched, each at its power limit. It prints the largest of
these shifts and the number of bins over the criterion, and writes two vectors as `joint` in `power_limits.json`:
`shift`, the sum with every channel at its limit, and `worst`, the largest magnitude with each channel anywhere
from zero to its limit. `shift` answers for the one set of powers given. A set of limits holds at every lower
power, and for every subset of its channels, when no bin's `worst` exceeds zeta. On CHIME with all 23 television
channels at their limits, six of the 15 bins exceed one error, the largest at 1.97 errors. `shared.joint_shift`
gives both vectors for any set of powers, and `shared.response_per_mK2` in the file holds the response of every bin
to each channel. A search samples a grid of powers and takes the first rejected one as the boundary.
`orders_converged` is false where the refits end at the largest orders while still changing. The run names every
channel whose fit at the power limit is missing, rejected or still changing, as the fit ends and again at the end
of the run, where a search or fit reused with `--resume` is included.

The table given to `rfisher limits` must be the one its inputs give. Every selected channel is forecast again
before any search and must return the row's error, response and power scale, and a telescope or cosmology file,
the baseline density table and the P(k) table must each have the SHA-256 the table records for it. A table of
other inputs is refused: build it again with them.

The table itself is a forecast of each channel:

    rfisher table --out out/table --workers 4

writes `out/table/channel_table.csv`, one line per channel:

| Column | What it holds |
|---|---|
| `channel`, `role`, `low_mhz`, `high_mhz` | as above |
| `z_center` | the redshift of the 21 cm line at the band center |
| `sigma_dv` | sigma_d, the forecast fractional error of the volume distance D_V |
| `response_dv` | R_c, the first-order shift of ln alpha_V in errors per mK^2 of residual power, signed (D_V moves the other way) |
| `a_tol` | the first-order tolerance zeta / abs(R_c) [mK^2], the residual power that shifts D_V by zeta errors |
| `damping_prior_information` | the rest of the survey's information on the damping s_NL, the channel's prior [Mpc^-4] |

`out/table/channel_table.json` holds the same rows and more: each fitted parameter's clean error, first-order shift
per mK^2 and response (`parameters`), the shelf level of `a_tol` (`shelf_tolerance`, and in dB as
`shelf_tolerance_db`), the inputs and the provenance. `rfisher limits --table out/table/channel_table.json` takes
it in place of the shipped table.

The choices of a run are options:

- `--zeta` (default 1, or the table's for `rfisher limits`): the error budget, the number of statistical errors a
  limit allows the distance to shift. Every tolerance scales with it to first order.
- `--hours` (default: the telescope's, one Julian year, 8766 h): the retained hours of data. The statistical error
  falls with exposure while a steady residual stays, so a limit holds at the exposure it was computed for.
- `--coupling` (default 1): f_c, the fraction of the interferer's power T_int^2 = (T_sys x)^2 that reaches the
  map, 0 < f_c <= 1. Interference that adds coherently over the integration keeps all of it (1); one whose phase is
  random from day to day, averaged over N days, keeps about 1/N. The levels rise as x_tol = x_lim / sqrt(f_c), by
  5 log10(1/f_c) dB.
- `--telescope`, `--cosmology`, `--rfi`: a shipped name or a file of your own (the next section); `--channels`
  picks channels; `--target apar` holds another parameter (aperp, apar or fs8) in place of D_V in `rfisher limits`,
  and also gives its tolerance in `rfisher table`.

`rfisher limits` searches with the table's tolerances, so a table of another telescope, cosmology, exposure or
template is made first with `rfisher table` and given with `--table`, and the same `--telescope`, `--cosmology`,
`--hours` and `--template` go to `rfisher limits`. A mismatch is refused: the names are compared, a telescope or
cosmology file and the baseline and P(k) tables must have the SHA-256 the table records, and every selected channel is
forecast again with the inputs given and must return the row's error, response and power scale. The shared tolerance
uses the telescope's survey bins, or the redshift edges of `--edges`; without either the power limit is the searched
limit. In Python, `rfisher.science.bao.power_limit.power_limits` gives the same result, and its parts are
`limits.channel_limit` (the searched limit), `shared.shared_tolerances` (the shared tolerance) and
`residual.shelf_level` (the level of a power). Each takes `zeta=` and `target=` (a name in `tolerance.TARGETS`, or a
mapping of fitted parameter to weight).

## Your own telescope

A telescope, a cosmology or an interferer of your own is a JSON file, kept anywhere. `--telescope`, `--cosmology`
and `--rfi` take its path in place of a shipped name (chime, chord, hirax; cmbspa2026, planck2018; dtv, dvbt2_za),
and so do `telescope=`, `cosmology=` and `rfi=` in Python. A telescope file, `docs/examples/telescope.json`:

<!-- example: telescope-file -->
```json
{
 "description": "Example array: 8 x 8 grid of 6 m dishes, 7 m apart",
 "source": "An illustration of the file format, not a real telescope; docs/EXAMPLES.md builds its baseline table",
 "experiment": {
  "mode": "idish",
  "Ndish": 64,
  "Nbeam": 1,
  "Ddish": 6.0,
  "Tsys_K": 50,
  "survey_numax": 800.0,
  "survey_dnutot": 400.0,
  "dnu": 0.390625,
  "Sarea": 4.5693
 },
 "baselines": {
  "all": "nd_telescope.dat"
 }
}
```

    rfisher table --out out/mine --telescope my/telescope.json --rfi my/interferer.json --damping local

`experiment` holds the keys the forecast reads (`radiofisher.prepare_bin`), in its units: `mode`, the observing mode
(below); `Ndish`, the receivers (dishes, or the feeds of all cylinders); `Nbeam`, beams per receiver (the beams of a
multi-beam feed); `Ddish`, the dish diameter or the cylinder width [m]; `Tsys_K`, the total system temperature [K],
a number or a table `{"frequency_mhz": [...], "kelvin": [...]}` interpolated linearly, which must cover the band;
the band, from `survey_numax - survey_dnutot` to `survey_numax` [MHz]; the channel width `dnu` [MHz]; and the sky
area `Sarea` [rad^2], here 15,000 deg^2 times (pi/180)^2. Optional, with their defaults: `effic` (aperture
efficiency, 0.7), `npol` (polarizations, 2), `kfg_fac` (foreground-cut factor, 1: the foreground cut is k_par >
kfg_fac * 2 pi nu_21 / (survey_dnutot * r_nu)), `k_nl0` (the nonlinear scale at z = 0 [Mpc^-1], 0.14; the forecast
keeps k below k_NL = k_nl0 (1 + z)^(2 / (2 + n_s))) and `retained_hours` (the retained time [h], one Julian year,
8766). The 21 cm line is that of every telescope (`telescopes.SURVEY`), and so are k_nl0 and the retained time where
a file does not give them. `--hours` overrides the file's retained time, as `telescopes.observing(telescope, hours)`
does in Python.

The observing modes are RadioFisher's (Bull et al. 2015, Section 2.2), with its names (`radiofisher.MODES`):

- `icyl`, a cylinder interferometer: the cross-correlations of the feeds; the experiment also gives the cylinders,
  `Ncyl`, and the illuminated area of one, `cyl_area` [m^2].
- `idish`, a dish interferometer: the cross-correlations of the dishes.
- `dish`, dishes in single-dish mode: each dish's autocorrelation, with `Nbeam` beams per dish. Every transverse
  scale is measured, down to the resolution of the dish's beam (FWHM lambda / `Ddish`), and the file has no
  `baselines`. The survey area must hold the beams of one dish, `Sarea` >= `Nbeam` (lambda / D)^2 / (16 ln 2).
  `docs/examples/single_dish.json` is an example.
- `combined`, a dish array's cross- and autocorrelations together: the inverse noise powers of `idish` and `dish`
  add, 1 / C_N = 1 / C_N(idish) + 1 / C_N(dish), as if both were recorded for the whole time. The autocorrelations
  measure the large transverse scales that no baseline reaches, and the baselines the small scales that the dish's
  beam smooths away.

`radiofisher.noise_power` gives each mode's noise with its equation. The noise of `dish` is RadioFisher's
(`dish_response` at fe25f96) to 5e-14, and that of `combined` the inverse-noise sum of RadioFisher's two modes
(`tests/test_single_dish.py`); RadioFisher itself leaves the combined mode unimplemented.

The residual of foreground subtraction is RadioFisher's optional foreground term (Bull et al. 2015, Section 2.3
and Table 1): what the subtraction of the sky's smooth foregrounds leaves, a sum of smooth spectra added to the noise,

    C_F(q) = epsilon_fg^2 sum_X A_X (l_p / (2 pi q))^n_X (nu_p / nu)^m_X,

over extragalactic point sources and free-free and Galactic synchrotron and free-free (`radiofisher.FOREGROUNDS`,
from Santos et al. 2005; in Python another set in `cosmo["foregrounds"]`). It is off unless the experiment sets
`epsilon_fg`, the fraction of the foreground amplitude left (1 is no subtraction; Bull et al. suggest that
epsilon_fg below about 1e-5 is needed). As in RadioFisher, epsilon_fg is a setting of the survey, beside `k_nl0`,
and the components are the sky's. This term is not RFIsher's interference residual: the interferer's power enters
only the first-order bias (`expt["P_res"]`), while C_F is a covariance that widens the clean errors. Its value
matches RadioFisher's `Cfg` at fe25f96 (`tests/test_foreground.py`).

`baselines` gives each baseline selection's n(d) table in meters (`telescopes/baselines.py` describes the format),
a path relative to the file or absolute; the first is the default. `telescopes.baselines.build_aperture` makes the
table of a grid of dishes from its layout, each baseline spread over the uv coverage of its two apertures, so that
no bin inside the array is empty and the forecast does not depend on the bin width (chord's and hirax's are made
that way; docs/EXAMPLES.md makes the example's); `telescopes.baselines.build` counts each baseline at its length.
`survey_z_edges`, optional, are the survey's redshift bin edges, for the survey prior on the damping. A telescope
without them needs `--damping local`, so that each channel fits its own s_NL, and cannot run `rfisher overview`.

`telescopes.load(path)` reads and checks a file: a missing or unknown key (each mode's keys above, all positive
numbers), a missing baseline table, a T_sys table or survey bins outside the band are refused with the file's name.
`telescopes.write("hirax", "my/hirax.json")` writes a shipped telescope as a file, with a copy of its baseline table
beside it, to start one's own from. In Python a telescope can also be a `telescopes.Telescope(description,
experiment, baselines, survey_z_edges)`, its `"Tsys_tot(z)"` a `telescopes.SystemTemperature` so that worker
processes receive it. chime, chord and hirax are shipped; chord is a nominal CHORD (a 22 x 24 grid of 6 m dishes)
and hirax a nominal HIRAX (the planned 32 x 32 grid of 6 m dishes, 7 m apart), not designs of record.

- A cosmology file has the form of the shipped ones (`cosmologies/planck2018.json`): its description, its source,
  its parameters (h, ombh2, ns, sigma_8, N_eff, mnu [eV] and either omch2 or omega_M_0) and its P(k) table, a path
  relative to the file or absolute. `pk_cache.build_pk_cache` makes the table (it needs the optional camb,
  `pip install "rfisher[pk]"`), and a table made for other parameters is refused. The model is flat LambdaCDM:
  `radiofisher.check_flat_lcdm` refuses curvature and w0-wa dark energy.
- An interferer file has the form of the shipped ones (`rfi/dvbt2_za.json`): its label, its description, its
  source, its bands (a CSV of channel, low_mhz, high_mhz and an optional role, relative to the file), its spectrum
  (`level` or a two-column file) and whether it is coherent across frequency. The bands may have any widths and
  leave gaps. Its file's name, NAME.json, names it: NAME is the role of its bands. `--rfi FILE` forecasts its bands
  and `--template FILE` uses its spectrum; without the second, the template is `flat`. A template written
  directly in k is a function f(k, mu, cn, cs); one that depends on the channel also carries `bind(cosmo, expt,
  k_range)`, which returns the channel's template.

A table records each file by its name and SHA-256 (`provenance`), beside the baseline and P(k) tables the forecast
read. The power limit takes the same files again. A telescope or cosmology read in Python (`telescopes.load`,
`cosmologies.load`) must still hold its file's values where the file is recorded or checked, its baseline tables
in the file's order: `build_table` and `power_limit.power_limits` refuse it before any forecast if the file or the
object has changed since, and reading the file again clears that. A direct call such as `table.row` or
`shared.shared_tolerances` records no file and forecasts with the object as it is given. The retained hours may
differ from the file's only as `telescopes.observing` sets them: it ends the description in the hours, written in
full, and a table records the description under any backend. Nothing else of the description is compared. Keep the
files unchanged while a table is made: their hashes
are taken when it is finished. `limits.channel_limit` takes its table on trust, which suits a
table made a line above; for a saved table use `power_limit.power_limits`, which checks the table and every
selected row first:

```python
from rfisher import build_table, rfi
from rfisher.science.bao import limits, shared

mine = {"telescope": "my/telescope.json", "cosmology": "my/cosmology.json"}
table = build_table(rfi="my/interferer.json", damping="local", workers=4, **mine)
searched = limits.channel_limit(2, table, **mine)  # the searched limit of channel 2
# the tolerance shared in survey bins z = 1.2 to 1.3 to 1.4, among the bands of role "interferer"
bins = shared.shared_tolerances(rfi.bands("my/interferer.json"), edges=(1.2, 1.3, 1.4), counted="interferer", **mine)
```

[docs/EXAMPLES.md](https://github.com/WVURAIL/RFIsher/blob/main/docs/EXAMPLES.md) runs the example files of
`docs/examples`.

## Your own Fisher matrix

Any Fisher forecast gives a tolerance. Add the interference amplitude as one more parameter,
`a`, whose derivative is the residual's power spectrum. RFIsher holds `a` at zero and reports how
large it may grow before the target moves by one clean standard deviation (by zeta with `zeta=`):

<!-- example: own-forecast -->
```python
import numpy as np
import rfisher

names = ["w0", "Om", "a"]  # your parameters, then the residual amplitude
# your Fisher matrix, with the row and column of a
F = np.array(
    [
        [40.0, -12.0, 3.0],
        [-12.0, 90.0, -1.5],
        [3.0, -1.5, 2.0],
    ]
)

result = rfisher.target_tolerance(F, names, {"w0": 1.0}, fitted=["w0", "Om"], residual="a")
print(result["sigma"], result["a_tol"])  # clean error on w0; the a that shifts w0 by one error
```

The target is any weighted sum of the fitted parameters, such as `{"w0": 1.0, "Om": 0.5}`.
Parameters left out of `fitted` are held fixed. A forecast that already gives the residual's
projection B separately passes it as `bias_projection=B`, in the order of `names`, and leaves
`a` out of F. Worked runs on CHIME, CHORD and HIRAX are in [docs/EXAMPLES.md](https://github.com/WVURAIL/RFIsher/blob/main/docs/EXAMPLES.md).

## How the tolerance is computed

RFIsher computes the first-order BAO distance bias from additive residual
power, by default with the flat template: F delta_theta = B, with residual power replacing one model derivative
in B (Amara & Refregier, 2008, equations 7-8). The clean covariance is unchanged.

The flat template is U = 1 at every forecast mode. Its amplitude
a is additive covariance power in mK^2. The response is bias / sigma per mK^2,
and a_tol = zeta / abs(response_dv). These are local first-order model tolerances:
the table ends there, and the power limit (the quick start) takes finite fits.
A zero response has no
tolerance: the row records `"a_tol": null` and `"unbounded": true`, and the
JSON is strict (no Infinity).

Quadrature weights supply the integration measure. Do not divide by the
number of numerical grid points. Refining that grid must leave the residual
power unchanged.

## The CHIME table

From a clone, `pip install -e ".[test]"` installs RFIsher to work on the code.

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
s_NL on each channel alone.

The last printed digits of the table depend on the smooth and oscillatory parts RadioFisher fits to the
P(k) table (`spline_pk_nobao`), which move between NumPy and SciPy builds: the largest change measured is
3.2e-5 of a tolerance, on the near-cancelling channel 16. The fitted parts of record are shipped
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

The DTV study is the default case. `--rfi` forecasts the bands of another
interferer, a shipped name or a file of your own. Any other set of channels is given as a CSV
with the columns channel, low_mhz and high_mhz and an optional role, and it
is passed with `--bands`. Every band must lie below the 21 cm rest frequency
and inside the telescope's band (CHIME: 400 to 800 MHz). With the survey
damping (the default), a band must also lie inside the survey's bins (404.7 to
789.1 MHz): a band outside them, or partly outside, is refused, and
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
the default; it belongs to no interferer and runs on the bands of any. It fits most cases: interference reaches
each baseline over a range of delays, from the arrival geometry and from reflections, which spreads its power
along k_par toward flat; flat is exact for a residual noise-like across frequency and for a single narrow line;
and it needs no spectrum, so the limits of different interferers and telescopes compare directly. It is
idealized, not a worst case: run `--template dtv` beside it. `dtv` is a DTV channel, coherent across frequency with the same
level across the channel (6 MHz for ATSC): a top-hat of depth r_nu * width /
nu_line, whose power is sinc^2(k_par * depth / 2). The spectrum says nothing
about k_perp, so the template is uniform there. In the shared tolerance a
channel that crosses the edge of a survey bin puts its power in the two bins
by bandwidth. That is exact for `flat` and `dtv`. A spectrum from
`residual.spectrum` keeps the shape of each part, and a level that differs
between the two parts does not move power from one bin to the other. A spectrum
with no power across one part is refused. Both templates, and any from
`residual.spectrum`, have unit mean over the supported modes of the
temperature normalization, so a = power_scale * x**2 holds for either and
their tolerances compare directly. A template that depends on the channel
carries a `bind(cosmo, expt, k_range)` function, which `forecast.prepare`
calls with the prepared channel. A template is passed in Python as `template=`
or on the command line as `--template flat`, `--template dtv` or `--template
package.module:function`; the shipped templates run on CHIME, CHORD and HIRAX.

The D_V tolerance is always computed. With `--target`, each row also gives
the tolerance on aperp, apar or fs8, and `target_tolerance` accepts any
weighted sum of the fitted parameters. The searched limit (`limits.search_limit`, `limits.channel_limit`) and the
shared tolerance (`shared.shared_tolerances`) take the same `target=`: the search then holds the target's finite
shift to zeta of its error, the dilations as Delta ln alpha, and the shared tolerance splits the target's error
in each survey bin (a target there weighs the per-bin parameters, not s_NL). Each row gives every fitted
parameter's clean error and first-order shift per mK^2 (`parameters`), and each searched limit every fitted
parameter's first-order and fitted shift at the limit (`parameters`).

    rfisher table --out out/custom --bands my_bands.csv --target apar

## Using another Fisher code

A Fisher backend is a module-level function of (band, template, telescope)
that returns F with a '_Pres' row and column, the parameter names, z_center, a
normalization that may be None, and a declaration of what it computes: its
model, the units of the template amplitude, its support and its quadrature
(`forecast.radiofisher` lists the keys). A table made by another backend
records that declaration in place of RadioFisher's cosmology, experiment and
quadrature. The seam is plain functions and plain data: the telescope is a
dict (`telescopes.experiment(telescope=telescope)`), the interferer is the template f(k, mu, cn, cs), and
`tolerance.tolerance(F, names)` turns any backend's F into the residual limit
of the channel. RadioFisher's BAO forecast is the default backend, and others are added to
`forecast.BACKENDS` or passed to `build_table` as `backend=`. A name is
resolved to its function before the workers start, so workers started by
spawn or forkserver (the Linux default from Python 3.14) import the function by
name; a lambda or nested function is refused when there is more than one worker. A table in a cosmology other
than the default passes it to the backend as `cosmology=`, and refuses it for a backend without that keyword
(`results.py`). For a single forecast,
`rfisher.target_tolerance(F, names, weights, fitted,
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
  alpha = -1.40 (CHIME/FRB Collaboration 2021, ApJS 257, 59, abstract; `CHIMEFRB_CATALOG1_ALPHA`) and 0.58 for
  the Euclidean -3/2 (`EUCLIDEAN_ALPHA`), both rounded down. At alpha = -2 it is the timing case. Assumed:
  count-limited errors, equal information per burst, a noise-like residual and no false triggers. A real-time
  search also sees a residual through its false-trigger rate, which this leaves out.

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
measures as a Fisher backend is in development (draft PR #35, `frb-backend`).

## Layout

| Module | What it holds |
|---|---|
| `science/bao/` | the BAO science case: the files below, `nonlinear.py`, `overview.py`, `figures.py`, the hydrogen inputs `hydrogen.json` (the density fit and the sources) and `hi_bias.csv`, and the shipped `channel_table.json` |
| `science/bao/radiofisher.py` | the BAO Fisher model derived from RadioFisher (AFL-3.0): background, HI signal, instrument noise, the integrands of one bin, and the published code's background and Simpson grid as its last section (validation only). It imports nothing from RFIsher and knows no telescope |
| `science/bao/results.py` | the backend seam: `BackendResult`, `Backend`, `DECLARED`, and `summarize_fisher` |
| `science/bao/forecast.py` | the segmented Gauss-Legendre quadrature and the default backend `radiofisher` |
| `telescopes/` | the telescope registry (`TELESCOPES`, `experiment()`) and telescope files (`load`, `write`), `chime.py` (CHIME's values from the Overview), `chord.py` (the nominal CHORD), `hirax.py` (the nominal HIRAX), `baselines.py` (the baseline-density builder) and `temperature.py` (T_sys as data, `SystemTemperature`) |
| `cosmologies/` | the fiducial cosmologies, one JSON file each (`planck2018`, `cmbspa2026`): the values, their source and the P(k) table |
| `science/bao/validation.py` | the published codes' inputs (`published()`), the Overview on the published grid (`published_overview()`) and the adaptive check (`adaptive_fisher`) |
| `rfi/` | the interferers, one JSON file each (`dtv`, `dvbt2_za`) with its bands in a CSV file: the spectrum, its source and the bands |
| `science/bao/tolerance.py`, `damping.py`, `table.py` | the tolerance solve, the shared damping and the channel table |
| `science/bao/limits.py`, `shared.py`, `power_limit.py` | the power limit: the finite-amplitude search of a channel, the tolerance shared among the channels of a redshift bin, and the smaller of the two with its shelf limit (`rfisher limits`) |
| `science/adapt.py` | the allowance carried to pulsar timing and FRB counts in closed form, and the error growth from any Fisher matrix |
| `frb.py` | a rough forecast of FRB dispersion measures, separate from the 21 cm forecast |
| `residual.py` | the template: how an interferer's power is shaped in k |
| `data/` | the baseline-density and P(k) tables |

## A forecast with three choices: the CHIME Overview

One call forecasts one band with three choices, each a shipped name or a file of your own: the telescope, the
cosmology and the interferer. The CHIME Overview reproduction (`overview.py`, `rfisher overview`) is that call with CHIME on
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

To cite RFIsher, cite the version you used (`CITATION.cff`). RFIsher is archived on Zenodo once, at release;
until then doi:10.5281/zenodo.XXXXXXXX is a placeholder for its DOI.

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
published["sigma_dv"]  # sigma(D_V)/D_V per bin on the published grid
published["sigma_fs8"]  # sigma(f sigma_8) per bin
```

## Fast radio bursts: a rough forecast

`rfisher.frb` is a starting point for an FRB expert to tune. It forecasts the angular power spectrum of burst dispersion
measures (DM) and asks what interference costs it. Nothing in the 21 cm forecast uses it, and it has not been
reviewed by an FRB expert.

    python -m rfisher.frb

Interference enters in two places: masked channels lose bursts, and interference left in the data adds scatter to
the DMs. The assumptions are the fields of `frb.Model` and `frb.SURVEYS` (CHIME, CHORD and the published case), and the
module's docstring lists what to check first. With the noise levels that Sharma et al. (arXiv:2509.05866) print, it
gives their signal-to-noise ratio within 3% (17.6 against 18.07 for 10^4 bursts, 80.4 against 79.87 for 10^5). For
CHIME/FRB Catalog 2, with the measured scatter of its DMs, its noise matches that of catalogs whose DMs are shuffled
among the positions, and the standard signal is at most about 1.2 standard deviations (item 7 of the docstring).

## What is not here, and where to find it

The backend keeps only what the CHIME forecast uses, plus the options another
telescope would set in its experiment dict (the observing modes `idish`, `dish`
and `combined`, receiver polarizations `npol`, beams `Nbeam`, aperture
efficiency `effic`, foreground-cut factor `kfg_fac`).
The rest of the RadioFisher lineage is elsewhere:

- The original RadioFisher, about 33,000 lines of Python: the other
  experiments, galaxy surveys and CMB priors, the full parameter set, curved
  and w0-wa backgrounds, the switches for the RSD, volume and other dilation
  derivatives (`use`), and the plotting scripts.
  `philbull/RadioFisher`, last commit fe25f96 (2020-11-24).
- The published CHIME Overview pipeline: the CHIME configuration, the baseline
  scripts and the forecast and plotting scripts (`chime2021/`).
  `sjforeman/RadioFisher`, branch `chime-update` (99a80dd). The branch
  `chord-update` (4a75e22) is an earlier state of the same work, five commits
  behind `chime-update`.

## Conventions

- Constants: the SI speed of light (299792.458 km/s), the measured 21 cm frequency (1420.405751768 MHz), a
  brightness prefactor computed from constants (191.06 mK), CHIME's channel width 400/1024 = 0.390625 MHz and
  a Julian year of 8766 h, also the default retained time. Each constant lives in the module that uses it.
- Background: exact for flat LambdaCDM (`radiofisher.background`): H(z) in closed form, r(z) by quadrature,
  and the linear growth factor and rate from the integral form of the growing mode (Heath 1977).
  `check_flat_lcdm` refuses curvature and w0-wa dark energy. Radiation is left out, as in RadioFisher and the
  CHIME Overview forecast; with Omega_r h^2 = 4.18e-5 (photons at T_CMB = 2.7255 K plus N_eff = 3.046 massless
  neutrinos), E(z) would be higher by about 1.9e-4 at 800 MHz and 5.0e-4 at 400 MHz.
- Quadrature: at its production orders the segmented quadrature is within 2e-9 of the converged
  sigma(D_V)/D_V and 3e-7 of the tolerance (`tools/check_convergence.py`, record
  `tools/convergence_2026-12-14.json`: the 15 Overview bins, channels 14, 21, 29, 36 and 37 and the fixture's
  shelf residual). The published code's Simpson grid is 0.1% to 1.2% off in sigma(D_V)/D_V and 144% at the
  largest in the signed responses, so the Overview reproduction differs from the published one by -1.13% to
  +0.56% per bin, the published grid's integration error.
- Published inputs: only `validation.published()` applies the published constants and background
  (`radiofisher.background_evolution_splines` with growth index 0.55); with them the ae723f7 fixture is
  reproduced.
- Backend: the BAO model is one AFL-3.0 file, `science/bao/radiofisher.py`, derived from philbull/RadioFisher
  (fe25f96); tables name it in `provenance.radiofisher`. `tools/compare_backend.py` compares every output of
  two checkouts bit for bit.
- Telescopes: dish forecasts count no baseline shorter than one dish, as in RadioFisher. chord's sources give
  512 dishes on a 22 x 24 grid that is not fully populated, spaced 6.3 m east-west and 8.5 m north-south
  (arXiv:2607.24903 v2, Table 1); every point is filled here. chord's sky is the maximum survey footprint of the
  same table, 13,200 deg^2 (declinations +20 to +80 degrees, the range of the dish elevations). Its dish is the
  backend's, with an efficiency of 0.7 against the 50% illumination efficiency that the table gives at 1420 MHz
  (`telescopes/chord.py`).
- Code: formatted with `ruff format` (ruff 0.17, pinned in the test extra; CI runs `ruff format --check`);
  aligned tables and inline data keep their layout between `# fmt: off` and `# fmt: on`. Python 3.12 is the
  minimum; NumPy >= 1.26.4 and SciPy >= 1.11.4 are declared, and CI tests those floors (the OpenBLAS in the
  NumPy 1.23 wheel gives wrong results in five forecast tests on AVX-512 runners: sigma(D_V) is off by 0.33%
  at the largest on a channel and by 13% in one bin of the Overview reproduction).

## Release history

Since 1.0.3 (not yet released). From the review of 1.0.3. A table is also checked by the SHA-256 of the baseline
density and P(k) tables it records (`table.forecast_files`): either can change the survey's damping prior and
leave the selected rows as they were, which the row check alone passes. `power_limit.power_limits` and
`shared.shared_tolerances` refuse `workers` of zero or less, as the command line does. A telescope or cosmology
object that differs from the file it was read from is refused by `build_table` and `power_limit.power_limits`
(`table.given_inputs`): until now a table could record the file's current SHA-256 beside values read before the
file was edited. The comparison takes a telescope's baseline tables in order, since the first is its default, and
allows retained hours other than the file's only where `telescopes.observing` set them: hours changed another way
were recorded nowhere by a table of another backend. `telescopes.observing` now writes the hours into the
description in full. It kept six significant digits, so 12345.678 hours were written 12345.7 and a million hours
1e+06. A table of a telescope that is not a file (a built-in one, or one made in Python) made with such hours
records the old description as its telescope: the power limits refuse it for the same hours, and it has to be made
again. The flat template's model name, `flat-additive-power-v1`, cannot be given to another template
(`residual.template_name`, an interferer file's `model`), which a table would have recorded as flat; `build_table`
names the template before the survey bins are forecast, and `rfisher table` and `rfisher limits` refuse a template
that cannot be named as a usage error. Documented numbers that did
not hold as written are corrected: the tolerance with the subtracted damping prior is within 5.2e-6 of the direct
one (two documents said 5.1e-6); the count tolerance at the Euclidean index is 0.58, rounded down from 0.5874 (was
0.59); the published grid's largest error in a signed response is 144% (was "up to 140%"); the NumPy 1.23 wheel's
wrong results reach 13% in one Overview bin (only the 0.33% of the channels was given); the survey's bins are
404.674 to 789.114 MHz, so a band inside 404.7 to 789.1 MHz is accepted (was 404.6 to 789.2); and the largest
change of a tolerance measured between builds is 3.2e-5, on channel 16 (was "up to 3e-5" on channels 16 and 21).
The citation no longer gives the Zenodo DOIs of 1.0.1 to 1.0.3: RFIsher is archived on Zenodo once, at release.
Until then the README gives a placeholder for the DOI and `CITATION.cff` gives none. `telescopes/chord.py` and
`science/bao/hydrogen.json` name the journal versions of three sources they gave by arXiv number: Hopkins et al.
2026, ApJ 1008, 136; Crighton et al. 2015, MNRAS 452, 217; and Castorina & Villaescusa-Navarro 2017, MNRAS 471,
1788. No number changes. `rfi/dvbt2_za.json` gives its sources from the documents themselves: Government Gazette
43341 for the channels, the standard and its carrier mode, and ETSI EN 300 744 and EN 302 755 for the raster and the
occupied bandwidth; its bands and its level spectrum are unchanged. `CITATION.cff` and `.zenodo.json` carry the
author's ORCID iD.

1.0.3 (2026-12-21). Changes from an outside review. `rfisher limits` gives the first-order shift of every
survey bin with the searched channels at their limits (`joint`; `shared.joint_shift` for any set of powers) and
keeps the response of every bin to each channel: each power limit is a limit on one channel, and the limits do not
hold together for every set of channels. A channel whose power limit is its shared tolerance is fitted at that power
(`at_limit`, `fits_at_limit`, `--no-fit-at-limit`; CSV columns `shift_at_limit_over_sigma`, `fit_at_limit`,
`accepted_at_limit`, `orders_converged_at_limit` and `power_scale`), and the run names the fits at a limit that are
missing, rejected or still changing at the last orders, also those reused with `--resume`. In
the shared tolerance a template that depends on the channel (`--template dtv`) keeps its channel's width, where it
took the survey bin's: those shared tolerances change, by about a factor of two on CHIME's channel 29. A table is
checked against the inputs given: every selected row is forecast again and must return its error, response and
power scale (`power_limit.check_row`), and a telescope or cosmology file must have the SHA-256 the table records.
`--workers` caps the processes of every step, also where `--resume` leaves no search to make. A search reports whether
its refits converged (`orders_converged`) and how far its three starts disagree (`start_spread_over_sigma`), and
ends with an error that says so where a refit rejects the first fraction of the grid. The tolerance plot marks the
table's zeta. The nominal chord takes the maximum survey footprint of its source, 13,200 deg^2, where it took
CHIME's 31,000 deg^2, more sky than its dishes reach: its errors and tolerances change (channel 29: sigma(D_V)/D_V
0.0093 to 0.0094, a_tol 7.12e-10 to 4.38e-10 mK^2). With the flat template every other number stays the same bit
for bit.

1.0.2 (2026-12-20). A telescope, cosmology or interferer of your own, as a JSON file kept anywhere: `--telescope`,
`--cosmology` (also on `rfisher table`) and `--rfi` take its path, as do `telescope=`, `cosmology=` and `rfi=` of
`build_table`, `forecast.band_fisher`, the searched limit (`limits.channel_limit`) and the shared tolerance
(`shared.shared_tolerances`, with `counted=` for the role of the counted bands). `telescopes.load` reads and checks
a telescope file and `telescopes.write` writes one; T_sys is a `telescopes.SystemTemperature`, so a telescope
reaches worker processes as data. A table records such files by name and SHA-256. Example files in
`docs/examples`. No number changes.

Also in 1.0.2: the choices of a run without code edits. `--zeta` (the error budget), `--hours` (the retained
time) and `--coupling` (the fraction f_c of the interferer's power that reaches the map) on `rfisher table`, and
`zeta=`, `coupling=` and `telescopes.observing(telescope, hours)` in Python; a table at zeta has a_tol =
zeta / abs(response_dv) and records zeta and the coupling in its inputs. A row also gives each fitted parameter's
clean error, first-order shift per mK^2 and response (`parameters`) and the shelf level of a_tol at the coupling
(`shelf_tolerance`, `shelf_tolerance_db`; `residual.shelf_level`). The searched limit and the shared tolerance take
`target=` as `target_tolerance` does, and a searched limit gives every fitted parameter's shift at the limit. A
telescope file may set `k_nl0` and `retained_hours`. The README opens with a quick start. Defaults give the same
numbers bit for bit.

Also in 1.0.2: `rfisher limits` and `power_limit.power_limits` write the power limit of each channel, the smaller
of its searched limit and its shared tolerance, which of the two sets it, and the shelf limit x_lim (linear and dB)
and x_tol at the coupling, searching the channels in parallel with progress lines, writing each search as it ends
and reusing them with `--resume`. On the record of the dissertation's searches and shared tolerances they give its
power limits and the article's shelf limits. A counted channel outside every survey bin of `edges` has no shared
tolerance.

Also in 1.0.2: the single-dish observing modes of RadioFisher. A telescope's `mode` may be `dish` (dishes in
single-dish mode, each dish's autocorrelation, no baselines) or `combined` (a dish array's cross- and
autocorrelations, the inverse noise powers added), in a telescope file (validated, and written back by
`telescopes.write`) or in Python; `radiofisher.dish_response` is RadioFisher's single-dish beam. The noise matches
RadioFisher's at fe25f96 (`tests/data/single_dish_fe25f96.json`, made by `tools/single_dish_reference.py`). An
example single-dish file in `docs/examples`. The `icyl` and `idish` numbers do not change.

Also in 1.0.2: RadioFisher's residual of foreground subtraction, `radiofisher.foreground_power`, a covariance
added to the noise when a telescope's experiment sets `epsilon_fg` (in a telescope file or in Python), with the
foreground components of Bull et al. (2015), Table 1 (`radiofisher.FOREGROUNDS`). It matches RadioFisher's `Cfg`
at fe25f96 (`tests/data/foreground_fe25f96.json`, made by `tools/foreground_reference.py`). Off by default, so
every number stays the same.

1.0.1 (2026-12-19). `rfisher.target_tolerance` at the top level for any Fisher forecast, worked examples
per telescope (docs/EXAMPLES.md), and archive metadata for Zenodo (`.zenodo.json`).
No number changes.

1.0.0 (2026-12-18). First release.
