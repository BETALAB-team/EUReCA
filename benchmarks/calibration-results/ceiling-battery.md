# URBEM ceilings and zero-capacity PV storage

Compared with 7ff5774 using the same driver on both revisions. Each run uses
8,760 hourly steps, the 2023 calendar, seed 1729, Veneto schedules and no
urban shading. These are sensitivity tests without measured consumption.

## Ceiling selection

The URBEM workbook repeats the ground-floor ID for the interior ceiling.
The importer selects the matching symmetric ceiling only when the repeated
ID names the archetype's asymmetric ground floor and the matching ceiling
is unique. Explicit ceiling assignments remain unchanged.

Venice weather, one 10 m by 10 m four-storey building (12 m high) for each
of 93 loadable envelopes, both geometry coefficients set to one, no PV,
and common use and system settings from the first example building.
Totals are annual sensible loads in MWh, with cooling reported as a magnitude.

| Model | Load | Before | After | Change |
| --- | --- | ---: | ---: | ---: |
| 1C | Heating | 4872.018 | 4872.193 | +0.004% |
| 1C | Cooling | 110.303 | 112.373 | +1.876% |
| 2C | Heating | 4931.159 | 4921.034 | -0.205% |
| 2C | Cooling | 246.240 | 244.037 | -0.895% |

1C heating rose for 82 buildings and fell for 11. Cooling rose for all 93.
Both 2C loads fell for all 93. This correction explains little of the
remaining heating bias in aggregate. The separate interior/exterior wall
references were left unchanged.

## Battery dispatch

The five-building example with its original Materials workbook and Denver
International Airport TMY3 weather (725650) isolates the battery change.
TorreArchimede sized to zero Ah in both models. It previously reported
8,760 nonfinite charge readings per model and applied storage efficiency to
grid exchanges. It now reports zero charge throughout and exchanges the
net balance directly with the grid.

| Model | Annual TorreArchimede flow (kWh) | Before | After |
| --- | --- | ---: | ---: |
| 1C | Import | 128351.30 | 125784.27 |
| 1C | Export | 125489.63 | 128050.64 |
| 2C | Import | 124706.29 | 122212.17 |
| 2C | Export | 125430.82 | 127990.63 |

All five buildings retained identical annual heating and cooling totals.
The two positive-capacity systems retained their capacities and grid totals.

## Reproduction

Copy the same benchmark script into the baseline checkout. Run these commands
from each checkout with distinct output paths. On the fixed revision add
`-W error::RuntimeWarning` after `python` to check for recurrence.

```sh
python benchmarks/ceiling_battery.py --model 1C --denver denver.epw --out results-1C.json
python benchmarks/ceiling_battery.py --model 2C --denver denver.epw --out results-2C.json
```
