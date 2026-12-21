# Worked examples: CHIME, CHORD and HIRAX

Each run below forecasts a few channels and writes `channel_table.json` and `channel_table.csv`
in its output folder. A channel takes one to two minutes on one worker. Channel 37 is the
control channel, which has no TV signal. The numbers are what this version prints, and they agree
bit for bit with the shipped CHIME table and the CHORD and HIRAX tables of the RFIsher paper.

## CHIME: North American TV (ATSC, 6 MHz)

    rfisher table --out out/chime --channels 29,37 --workers 2

CHIME shares the damping s_NL with its survey (the default, `--damping survey`), as the CHIME
Overview forecast does.

## CHORD: the same channels on a dish array

    rfisher table --out out/chord --telescope chord --channels 29,37 --damping local --workers 2

CHORD's configuration is nominal: the module `rfisher.telescopes.chord` lists its sources and
assumptions. Its sky is the 13,200 deg^2 that its dishes reach; the last section runs it with
CHIME's 31,000 deg^2. CHORD and HIRAX have no survey bins here, so they fit s_NL on each channel
alone (`--damping local`).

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
| CHORD | 29 | 0.0094 | 4.38e-10 | 5.90e-6 | 0.177 |
| CHORD | 37 | 0.0100 | 6.48e-10 | 5.86e-6 | 0.176 |
| HIRAX | 30 | 0.0086 | 3.63e-10 | 3.46e-6 | 0.173 |

These are first-order tolerances. The power limit of a channel also takes the finite-amplitude
search (`rfisher.science.bao.limits.channel_limit`) and the tolerance shared by the channels of a
redshift bin (`rfisher.science.bao.shared.shared_tolerances`); see the README.

## Your own telescope, cosmology or interferer

`docs/examples` holds one file of each kind: `telescope.json` (an 8 x 8 grid of 6 m dishes, with its baseline
table `nd_telescope.dat`), `cosmology.json` (Planck 2018, the shipped planck2018 as a file) and `interferer.json`
(three 8 MHz channels from 600 to 624 MHz, with its bands in `interferer.csv`). Copy the folder, put the P(k) table
the cosmology names beside it, and give the files in place of shipped names:

    cp -r docs/examples my
    python -c "import shutil; from rfisher import cosmologies; shutil.copy(cosmologies.pk_table_path('planck2018'), 'my')"
    rfisher table --out out/mine --telescope my/telescope.json --cosmology my/cosmology.json \
        --rfi my/interferer.json --template my/interferer.json --channels 1,2 --damping local --workers 2

The table records each file by its name and SHA-256. The README's "Your own telescope" gives the keys of each
file; nothing inside the installed package is edited.

The baseline table is made from the layout. Each pair of dishes at least one diameter apart is spread over the uv
coverage of its two apertures, on bins of 0.5 m from zero to two empty bins past the longest baseline's coverage:

```python
import numpy as np
from rfisher.telescopes import baselines

layout = {"rows": 8, "columns": 8, "row_spacing_m": 7.0, "column_spacing_m": 7.0, "min_baseline_m": 6.0}
d = (np.arange(153) + 0.5) * 0.5  # the longest baseline, 69.3 m, covers to 75.3 m
baselines.build_aperture("my/nd_telescope.dat", d, layout, dish_diameter_m=6.0)
```

To start from a shipped telescope, write it out as a file, with its baseline table beside it, and edit the file:

```python
from rfisher import telescopes

telescopes.write("hirax", "my/hirax.json")
```

The comparison of CHORD with CHIME at equal area is the shipped chord with CHIME's 31,000 deg^2 as its survey
area `Sarea` [rad^2]:

```python
import json
import math

from rfisher import telescopes

path = telescopes.write("chord", "my/chord.json")
given = json.loads(path.read_text())
given["experiment"]["Sarea"] = 31_000 * math.radians(1.0) ** 2
path.write_text(json.dumps(given, indent=1))
```

    rfisher table --out out/chord_equal_area --telescope my/chord.json --channels 29,37 --damping local --workers 2

It gives channel 29 a sigma(D_V)/D_V of 0.0093 and an a_tol of 7.12e-10 mK^2.

A P(k) table for another cosmology is made with `rfisher.pk_cache.build_pk_cache`, which needs the optional camb
(`pip install "rfisher[pk]"`). For a forecast from another Fisher code, see "Your own Fisher matrix" in the README.
