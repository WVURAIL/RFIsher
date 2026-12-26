# Shared damping: each channel's s_NL is held by the survey

Status: adopted 2026-12-05, before any power limit, word or outcome was recomputed with it. It is a correction
to make the channel forecast match the CHIME Overview forecast, not a choice made on its outcome, and it is not
to be reverted on the outcome.

## The rule this follows

The channel forecast is the CHIME Overview forecast (CHIME Collaboration 2022, Appendix A, which follows Bull
et al. 2015) with four stated departures, and no others:

1. the fiducial cosmology: SPT-3G + ACT + Planck CMB, lensing and DESI DR2 BAO (Omori et al. 2026) in place of
   Planck 2018;
2. the bins: 6 MHz DTV channels in place of the Overview's 15 redshift bins;
3. the residual: an additive DTV term and its first-order bias row (Amara & Refregier 2008);
4. the baselines: the inter-cylinder baselines CHIME's power-spectrum analysis uses (CHIME Collaboration 2025),
   in place of every baseline.

## What was wrong

The Overview fits one nonlinear damping scale for the whole survey: sigma_NL, fiducial 7 Mpc, marginalized with
no prior, and shared by all 15 bins, while A, b sigma_8, f sigma_8 and the two dilations are fitted per bin.
RFIsher's reproduction of the Overview (`overview.py`) does the same.

The tolerance table did not. It built one Fisher matrix per 6 MHz channel and treated the channel as a
standalone survey, so each channel fitted its own damping. Nobody chose this; a standalone matrix has no other
bins to share s_NL with. It is a fifth departure from the Overview, not on the list above.

It matters because a white residual adds power at high k_parallel, where the damping rolls the signal off. A
fit that omits the residual can explain that power by lowering the damping. One 6 MHz slice barely constrains
s_NL, so on a channel fitted alone the damping can move far, and in the finite fits it reached its bound of
zero on seven channels. In the Overview, and in any BAO analysis of the real survey, the other bins hold about
98% of the information on the damping, and one channel's residual moves it 46 to 56 times less than on the
channel fitted alone (the survey's information over the channel's). The damping freedom changed the tolerances
in both directions: it can absorb residual away from the distance, and through its correlations with the
dilations it can also add to the distance shift.

## What changes

Bins of a Fisher forecast are independent volumes. When they share only s_NL, the information the survey holds
on s_NL with every per-bin parameter marginalized is the sum over bins of each bin's marginal information,

    I_b = F_ss - F_sp F_pp^-1 F_ps    (the Schur complement of the bin's fitted block).

A channel fitted jointly with the rest of the survey gives exactly the same estimates, errors and first-order
bias as the channel alone with a Gaussian prior on s_NL of information I_rest, the survey's information without
the channel. `tests/test_damping.py` checks this identity against the joint matrix. The identity is for a
residual in that channel alone: the per-channel tolerance assumes the other channels are clean, and residuals in
several channels at once also shift each other's distances through the shared s_NL. `shared.joint_shift` gives
the first-order shift of every survey bin for a set of channel powers (README, quick start).

- `damping.survey_information()` forecasts the Overview's 15 bins with the channel forecast's own backend,
  cosmology and baselines, and sums I_b. With the adopted inputs, I_survey = 21.27 Mpc^-4, an error of
  0.217 Mpc^2 on s_NL = sigma_NL^2 = 49 Mpc^2 (the shipped table's `inputs.damping`).
- Each channel takes I_rest = I_survey - I_channel. A channel holds 1.8 to 2.2% of the survey's information.
  The subtraction is approximate: fitted apart, the channel and the rest of its Overview bin would each have
  their own per-bin parameters. No general bound holds: marginal information is not additive over pieces that
  share per-bin parameters, and the error can exceed I_channel. Two slices with fitted blocks
  [[1, 2], [2, 5]] and [[1, -2], [-2, 5]] (parameter p first, s_NL second) are each positive definite and each
  leave 1 on s_NL with their own p marginalized; with one p shared the two leave 10, so subtracting one slice
  from the shared total gives 9 for the other, not 1. For the adopted inputs the error was measured against
  the rest of the survey forecast directly (each Overview bin the channel overlaps replaced by its remaining
  pieces, each fitted as a bin of its own): the subtracted I_rest is within 1.8e-4 of it (largest, channel 36),
  and a_tol within 5.2e-6 (largest, channel 21). Both were measured with RFIsher 1.0.2.
- `tolerance()`, `target_tolerance()` and `table.row()` add the prior to s_NL (`damping_information`).
- `nonlinear.FiniteBAOModel` takes `damping_information` and adds I (s - s0)^2 / 2 to the likelihood objective,
  I (s - s0) to the s_NL entry of its gradient, and I to the s_NL entry of its curvature (Hessian) and its Fisher
  matrix, so the finite fits use the same assumption.
- The table records the prior per row (`damping`, `damping_prior_information`) and the survey under
  `inputs.damping`. The schema stays v3: the units are unchanged.
- `--damping local` (and `damping="local"`) reproduces the old per-channel fit. Other telescopes need it, since
  the survey bins are CHIME's.

## First-order effect

The distance errors sigma_dv change by less than 0.2%: the damping is nearly uncorrelated with the distance
error. The response to the residual changes much more, in both directions. These are first-order tolerances;
the power limits come from the finite fits and must be recomputed with the prior before anything is concluded.
The values below were computed with the published CHIME pipeline's inputs (`validation.published()`), not the
inputs of the shipped table, which gives the current values.

| Channel | a_tol, s_NL fitted alone (mK²) | a_tol, s_NL shared (mK²) | Shared / alone | Channel's share of the survey's s_NL information |
| --- | --- | --- | --- | --- |
| 14 | 4.76e-10 | 2.66e-10 | 0.56 | 1.8% |
| 15 | 6.23e-10 | 4.86e-10 | 0.78 | 1.8% |
| 16 | 1.01e-09 | 3.69e-09 | 3.63 | 1.9% |
| 17 | 7.31e-09 | 8.13e-10 | 0.11 | 1.9% |
| 18 | 9.87e-10 | 4.78e-10 | 0.48 | 1.9% |
| 19 | 4.08e-10 | 4.64e-10 | 1.14 | 2.0% |
| 20 | 2.46e-10 | 6.72e-10 | 2.73 | 2.0% |
| 21 | 1.75e-10 | 3.4e-09 | 19.38 | 2.0% |
| 22 | 1.4e-10 | 8.53e-10 | 6.11 | 2.1% |
| 23 | 1.21e-10 | 3.72e-10 | 3.08 | 2.1% |
| 24 | 1.13e-10 | 2.56e-10 | 2.27 | 2.1% |
| 25 | 1.13e-10 | 2.18e-10 | 1.92 | 2.1% |
| 26 | 1.24e-10 | 2.2e-10 | 1.77 | 2.2% |
| 27 | 1.5e-10 | 2.66e-10 | 1.77 | 2.2% |
| 28 | 2.05e-10 | 4.12e-10 | 2.01 | 2.2% |
| 29 | 3.42e-10 | 1.19e-09 | 3.49 | 2.2% |
| 30 | 9.2e-10 | 1.37e-09 | 1.49 | 2.2% |
| 31 | 2.13e-09 | 4.75e-10 | 0.22 | 2.2% |
| 32 | 6.11e-10 | 3.13e-10 | 0.51 | 2.2% |
| 33 | 4.16e-10 | 2.52e-10 | 0.61 | 2.2% |
| 34 | 3.45e-10 | 2.27e-10 | 0.66 | 2.2% |
| 35 | 2.98e-10 | 2.2e-10 | 0.74 | 2.1% |
| 36 | 2.51e-10 | 2.22e-10 | 0.89 | 2.1% |
| 37 | 2.07e-10 | 2.3e-10 | 1.11 | 2.1% |

The response of the distance is a small difference of larger parameter shifts, and its sign moved. With s_NL
fitted alone it changed sign between channels 17 and 18 and between 30 and 31, so the tolerance peaked on 17
and 31. With s_NL shared it changes sign between 16 and 17, 21 and 22, and 29 and 30, so the peaks move to 16,
21 and 29, and the tolerances of 17 and 31 fall by factors of 9 and 4. A tolerance near a sign change is a
near-cancellation, which is where the finite fits decide the limit.

## What has to be rerun

Everything downstream of the tolerances, in order:

1. The table, on the analysis machine, so that its provenance names a commit: `rfisher table --out <dir>`. The
   provenance of the shipped `channel_table.json` names RFIsher 1.0.0 and no commit.
2. The finite fits that set the power limits (`data/assembly/channel_limits.json` in the dissertation): build
   each `FiniteBAOModel` with `damping_information=row["damping_prior_information"]` and run the same search
   (stopped by one error, a bound or a curvature that is not positive; the limit is the last accepted power,
   capped at a_tol). b_c at the limit (Table A.6) comes from the same fits.
3. The noise forecasts that give G (the reference noise and remainder budgets): add the same prior to every
   Fisher matrix they solve, with `rfisher.science.bao.tolerance.with_damping_prior(F, names, information)` or
   `tolerance(F, names, damping_information=...)`. DTV noise in one channel leaves the rest of the survey's
   information unchanged, so each channel's prior is the same as for its bias.
4. The copies of the table and the limits downstream: pilotproxy's `characterization/data/tolerance_table.json`,
   `power_limits.json`, `second_test.json`, then the fixed words and their three outcomes.
5. The joint test already shares s_NL across the Overview bins. Its per-bin-damping variant is not the
   Overview's model: report it as a sensitivity check, not a result.

## What not to do

Do not compare the new outcome with the old and keep whichever passes more channels. The old outcome rests on a
departure from the forecast this work says it follows. Report the new one, and the old one only as what the
per-channel damping did.
