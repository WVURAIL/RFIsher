# Worked examples: CHIME, CHORD and HIRAX

Each run below forecasts a few channels and writes `channel_table.json` and `channel_table.csv`
in its output folder. A channel takes one to two minutes on one worker. Channel 37 is the
control channel, which has no TV signal. The numbers are what RFIsher 1.0.1 prints, and they agree
bit for bit with the shipped CHIME table and the CHORD and HIRAX tables of the RFIsher paper.

## CHIME: North American TV (ATSC, 6 MHz)

    rfisher table --out out/chime --channels 29,37 --workers 2

CHIME shares the damping s_NL with its survey (the default, `--damping survey`), as the CHIME
Overview forecast does.

## CHORD: the same channels on a dish array

    rfisher table --out out/chord --telescope chord --channels 29,37 --damping local --workers 2

CHORD's configuration is nominal: `src/rfisher/telescopes/chord.py` lists its sources and
assumptions. CHORD and HIRAX have no survey bins here, so they fit s_NL on each channel alone
(`--damping local`).

## HIRAX: South African TV (DVB-T2, 8 MHz)

    rfisher table --out out/hirax --telescope hirax --rfi dvbt2_za --channels 30 --damping local

`--rfi dvbt2_za` uses South Africa's 8 MHz channel plan in place of the ATSC plan.

## Reading the result

`a_tol` is the residual power, in mK^2 at every forecast mode, that shifts the BAO distance by one
clean standard error to first order. Each row's `normalization` converts it to a residual
temperature as a fraction x of the system temperature, a = power_scale * x^2:

```python
import json
import math
import sys

table = json.load(open(sys.argv[1]))
for row in table["channels"]:
    norm = row["normalization"]
    x = math.sqrt(row["a_tol"] / norm["power_scale"])
    print(
        f"channel {row['channel']}: sigma(D_V)/D_V = {row['sigma_dv']:.4f}, "
        f"a_tol = {row['a_tol']:.3g} mK^2, residual up to {x:.2e} of Tsys ({x * norm['temperature_mK']:.3f} mK)"
    )
```

| Telescope | Channel | sigma(D_V)/D_V | a_tol (mK^2) | x (of Tsys) | Residual (mK) |
|---|---|---|---|---|---|
| CHIME | 29 | 0.0140 | 1.50e-9 | 5.74e-6 | 0.315 |
| CHIME | 37 | 0.0144 | 2.40e-10 | 1.84e-6 | 0.101 |
| CHORD | 29 | 0.0093 | 7.12e-10 | 7.53e-6 | 0.226 |
| CHORD | 37 | 0.0097 | 1.41e-9 | 8.65e-6 | 0.259 |
| HIRAX | 30 | 0.0086 | 3.63e-10 | 3.46e-6 | 0.173 |

These are first-order tolerances. The power limit of a channel also takes the finite-amplitude
search (`rfisher.science.bao.limits.channel_limit`) and the tolerance shared by the channels of a
redshift bin (`rfisher.science.bao.shared.shared_tolerances`); see the README.

## Other telescopes and interferers

A telescope is a dict in `src/rfisher/telescopes/`, and an interferer is a channel plan in
`src/rfisher/rfi/`; the README's "Adding a telescope, a cosmology or an interferer" says what each
needs. For a forecast from another Fisher code, see "Your own forecast" in the README.
