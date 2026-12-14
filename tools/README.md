# Plot configuration

The plot colors are in the package, `src/rfisher/wvu_palette.py`, generated from the WVU Beamer
template (see the module text). Forecast generation is available through the package CLI. Local
finite-amplitude checks are covered by `tests/test_nonlinear.py`.

# Backend bit-identity check

`compare_backend.py` computes every forecast output (the 24-channel table, the joint forecast over the
Overview's 15 bins, the Overview reproduction, the fitted spectra, the direct covariances and the ae723f7
fixture bins) and compares two runs leaf by leaf with `float.hex`. It was used to show that RFIsher 2.0.0
reproduces RFIsher 1.2.0 with the separate RadioFisher 1.2.0 package bit for bit; the module text gives the
commands.
