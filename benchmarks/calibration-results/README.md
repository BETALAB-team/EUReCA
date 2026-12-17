# Calibration of the hourly Numba thermal models

Run from the checkout with EUReCA's dependencies, SciPy and Numba installed.

~~~sh
python benchmarks/calibration.py --out calibration.json
python -m pytest benchmarks/test_calibration.py -q
~~~

Use `--suite flexlab`, `--suite bestest` or `--suite destest` for one study.
The first run downloads public inputs. Set `--cache DIR` to change the default
`~/.cache/eureca-calibration`. SHA-256 checks cover downloads and cached files.
The committed [summary](summary.json) was reproduced with an empty cache on
Python 3.12, NumPy 2.2.2, pandas 2.2.3 and Numba 0.61.2.

The benchmark drives the same 1C and 2C sensible kernels as the annual solver
with an unlimited convective terminal. It excludes plant efficiency, humidity
control and auxiliary electricity. No production defaults change.

## Measured FLEXLAB cooling

The [LBNL report and measurements](https://github.com/LBNL-ETA/FLEXLAB-ASHRAE140/tree/265312ec3843c97d5a24b7d5671ee2891f326af6)
describe a conditioned test cell. Following section 5, prescribe measured
air temperature and estimate the cooling needed to maintain it. Compare
positive cooling power to the two fan coils' measured total cooling rate.
This evaluates conditional load prediction. It does not test free-running
temperature, latent load or a whole-building energy forecast.

Hourly means use fixed PST, hour beginning, June 22–26, 2021. Air temperature
requires at least 20 sensor readings per minute. Each channel uses its available
minutes. Scoring requires 45 jointly observed minutes. The first 12 hours
initialize the masses, then 57 eligible hours before June 25 enter least
squares. Three sparse hours advance state without contributing residuals.
The final 48 hours are held out, including the June 25 heater step from
roughly 345 W to 3,400 W. No cooling observations drive the simulated state.

| Model | Training RMSE, W | Held-out RMSE, W | Held-out CV(RMSE) | Held-out bias |
|---|---:|---:|---:|---:|
| 1C baseline | 116.4 | 217.0 | 9.44% | −5.58% |
| 1C fitted | 107.7 | 88.1 | 3.83% | −0.27% |
| 2C baseline | 148.4 | 242.5 | 10.55% | −7.33% |
| 2C fitted | 136.4 | 134.6 | 5.86% | −0.31% |

Bias is mean predicted minus measured power divided by mean measured power.
CV(RMSE) uses the same denominator. Both use the sample count without a
degrees-of-freedom correction. Compare baseline and fit within each period.
The higher mean load after the step reduces normalized errors.

Both fits moved effective mass capacity from 1.0 to **0.5** times nominal
(allowed 0.5–2) and the internal convective fraction from 0.5 to **1.0**
(allowed 0.2–1). Both reached both bounds. These are exploratory effective
parameters for this cell. The short, nearly constant training regime gives
limited evidence about thermal storage. Obtain independent excitation and
check sensor timing and heater radiation before transferring any values.

The cell uses representative wall sections and a conductance-weighted
exterior surface temperature. The floor finish contributes internal mass.
Steady flux corrections approximate the insulated floor and foam-covered
opening. Measured ventilation heat enters directly. The covered window's
small solar transmission is neglected. These simplifications and using
total coil measurements for a sensible model can affect the fit.

## Annual BESTEST-style diagnostics

These runs use nominal properties throughout. The [LBNL Buildings v9.1.0
cases](https://github.com/lbl-srg/modelica-buildings/tree/v9.1.0/Buildings/ThermalZones/Detailed/Validation/BESTEST)
supply the constructions and published comparison ranges in Case600 and
Case900. Ranges describe peer results. They are not certification criteria.

| Case | Model | Heat MWh | Cool MWh | Peak heat kW | Peak cool kW |
|---|---|---:|---:|---:|---:|
| 600 | Peers | 3.993–4.504 | 5.432–6.162 | 3.020–3.359 | 5.422–6.481 |
| 600 | 1C | 4.967 | 5.662 | 3.372 | 6.218 |
| 600 | 2C | 5.489 | 6.032 | 3.596 | 6.312 |
| 900 | Peers | 1.379–1.814 | 2.267–2.714 | 2.443–2.778 | 2.556–3.376 |
| 900 | 1C | 2.622 | 2.709 | 2.978 | 3.384 |
| 900 | 2C | 3.940 | 4.089 | 3.254 | 4.404 |

The 8 × 6 × 2.7 m room has 12 m² of south glass, 80 W convective and
120 W radiant gains, 20/27 °C air setpoints and 0.414 ACH with fixed
1.2 kg/m³ density. A 1,200-hour cyclic warm-up precedes 8,760 hourly
loads. Peaks are hourly magnitudes. Approximations include EUReCA simple
glazing (U 2.7 W/m²K, SHGC 0.789, frame fraction 0.001), floor finish as
internal mass and steady floor conduction to outdoor air.

Use Denver International 725650 TMY3 from EnergyPlus. The existing example
labelled Denver-Stapleton has inconsistent coordinates and time zone.
The weather reader warns at 100% humidity because it tests strictly below
100%. This EPW spans 5–100% and the benchmark uses sensible loads only.

Annual heating exceeds the peer maximum in every run. The largest gap is
heavyweight 2C. Isolate losses with a dark, fixed-temperature energy balance,
then check solar timing, heat storage and radiant distribution with free-float
cases before changing the underlying physics.

## DESTEST reference only

The [IBPSA CE1 outputs](https://github.com/ibpsa/project1-destest/tree/ac1488189439b341df09dbfa13b47d1ef73e6650/Buildings/CE_1/Results)
for SFD_1_1980s_1 yield 12.79–23.92 MWh of annual heating across five peers.
The script checks all 52,561 timestamps and integrates by trapezoids over
52,560 ten-minute intervals. The pinned building results lack the matching
input specification, schedules and weather. No EUReCA CE1 score is claimed.
