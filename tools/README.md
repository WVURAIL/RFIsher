# Plot configuration

The plot colors are in the package, `src/rfisher/wvu_palette.py`, generated from the WVU Beamer
template (see the module text). Forecast generation is available through the package CLI. Local
finite-amplitude checks are covered by `tests/test_nonlinear.py`.

# Backend bit-identity check

`compare_backend.py` computes every forecast output (the 24-channel table, the joint forecast over the
Overview's 15 bins, the Overview reproduction, the fitted spectra, the direct covariances and the ae723f7
fixture bins) on one checkout and compares two runs leaf by leaf with `float.hex`, to show that a change
of structure leaves every number the same bit for bit; the module text gives the commands.

# Integration accuracy

`check_convergence.py` integrates the 15 Overview bins, channels 14, 21, 29, 36 and the control 37, and the
ae723f7 fixture's shelf residual on the segmented quadrature at orders (8, 16) to (32, 64), and (64, 128) on two
cases, and on the published code's Simpson grid at 500 x 1500 to 4000 x 12000 samples. It takes the finest
quadrature level of each case as the reference and records, per case and quantity (every Fisher element,
sigma(D_V)/D_V, the D_V response and the tolerance), each route's relative error at its production setting.
`convergence_2026-12-14.json` is the record of 2026-12-14: no quantity where the quadrature is farther from the
reference than the grid; the largest quadrature errors are 1.8e-9 in sigma(D_V)/D_V and 2.9e-7 in the
tolerance, and the grid's are 0.1% to 1.2% in sigma(D_V)/D_V and 144% at the largest in a signed response.
`tests/test_convergence.py` checks a reduced version.

# RadioFisher's single-dish noise

`single_dish_reference.py` made `tests/data/single_dish_fe25f96.json`, the reference of `tests/test_single_dish.py`:
RadioFisher's own noise (`baofisher.Cnoise` at commit fe25f96) in single-dish mode for two dish arrays and in
dish-interferometer mode for one, at an 8 x 8 grid of (k_perp, k_par). It needs a local RadioFisher checkout and
is run once, with `python -I`; the module text gives the command. The test imports nothing of RadioFisher.

# RadioFisher's residual foreground power

`foreground_reference.py` made `tests/data/foreground_fe25f96.json`, the reference of `tests/test_foreground.py`:
RadioFisher's own `baofisher.Cfg` at commit fe25f96, with its foreground components and its default epsilon_fg,
at two redshifts and nine transverse wavenumbers. It is run once, with `python -I`; the module text gives the
command.
