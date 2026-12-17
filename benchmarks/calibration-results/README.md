# Calibration of the hourly Numba thermal models

Run from the checkout with EUReCA's dependencies, SciPy and Numba installed.

~~~sh
python benchmarks/calibration.py --out calibration.json
python -m pytest benchmarks/test_calibration.py -q
~~~

Use `--suite flexlab`, `--suite bestest` or `--suite destest` for one study.
The first run downloads public inputs. Set `--cache DIR` to change the default
`~/.cache/eureca-calibration`. SHA-256 checks cover downloads and cached files.
The committed [summary](summary.json) was regenerated from checksum-verified cached inputs on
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
| 600 | 2C | 5.312 | 5.805 | 3.571 | 6.190 |
| 900 | Peers | 1.379–1.814 | 2.267–2.714 | 2.443–2.778 | 2.556–3.376 |
| 900 | 1C | 2.622 | 2.709 | 2.978 | 3.384 |
| 900 | 2C | 2.595 | 2.465 | 3.043 | 3.120 |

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

## Remaining heating bias

Relative to commit `4caae81`, composing VDI layers from the room outward
lowers 2C heating from 5.489 to 5.312 MWh in case 600 and from 3.940 to
2.595 MWh in case 900. For the latter wall the effective capacity rises
from 23.4 to 138.0 kJ/(m² K), close to the 140 kJ/(m² K) of the exposed
masonry alone. Both 2C cooling totals now lie inside the peer ranges.
The 1C results are unchanged. The columns below show annual heating in MWh.
Excess is relative to the upper peer value, before any sensitivity changes.

| Case | Model | Excess | Pressure only | Mirrored floor only | Both | Peer maximum |
|---|---|---:|---:|---:|---:|---:|
| 600 | 1C | +0.463 | 4.733 | 4.724 | 4.491 | 4.504 |
| 600 | 2C | +0.808 | 5.077 | 5.004 | 4.771 | 4.504 |
| 900 | 1C | +0.808 | 2.417 | 2.511 | 2.308 | 1.814 |
| 900 | 2C | +0.781 | 2.388 | 2.437 | 2.233 | 1.814 |

The BESTEST suite records these experiments in `heating_sensitivity`.
The pressure run scales only infiltration mass flow using the mean Denver
pressure and the [Buildings air density relation](https://github.com/lbl-srg/modelica-buildings/blob/v9.1.0/Buildings/Media/Air.mo)
(1.2 × 83,460 / 101,325 = 0.988 kg/m³). This approximates the
[reference infiltration calculation](https://github.com/lbl-srg/modelica-buildings/blob/v9.1.0/Buildings/ThermalZones/Detailed/Validation/BESTEST/Cases6xx/Case600FF.mo)
with a constant annual density. It does not adjust zone air capacity.
The floor run mirrors the finish about its insulated back to approximate
one-sided storage using the internal partition model. Floor heat loss,
floor area and air volume stay fixed. These are diagnostic assumptions only.

Together they bring 600 1C heating inside the peer range but its cooling
falls to 5.422 MWh, just below the 5.432 minimum. The other three heating
totals still exceed the maximum. These experiments therefore do not support
a universal capacity or infiltration adjustment. The remaining gap needs
independent checks of envelope losses and transmitted solar gains.

A separate dark check held indoor air at 20 °C, both outdoor boundaries at
0 °C and all gains at zero after the same warm-up. Steady heating divided
by 20 K was 90.28 and 90.17 W/K for 1C (600 and 900), and 94.95 and
94.83 W/K for 2C. Both are below the nominal envelope plus infiltration
and floor sums of 99.81 and 99.67 W/K. This check gives no evidence of
double-counted steady losses. It does not validate the reference U-values.

## DESTEST reference only

The [IBPSA CE1 outputs](https://github.com/ibpsa/project1-destest/tree/ac1488189439b341df09dbfa13b47d1ef73e6650/Buildings/CE_1/Results)
for SFD_1_1980s_1 yield 12.79–23.92 MWh of annual heating across five peers.
The script checks all 52,561 timestamps and integrates by trapezoids over
52,560 ten-minute intervals. The pinned building results lack the matching
input specification, schedules and weather. No EUReCA CE1 score is claimed.

## Solar, glazing and floor attribution

Run `python benchmarks/heating_bias.py --out heating-bias.json` for the
[annual and peak results](heating-bias.json). The baseline is the post-VDI
case above. Denver irradiance, geometry, controls and schedules stay fixed.
The [updated BESTEST report, tables 5-11 and 5-12](https://publications.anl.gov/anlpubs/2020/05/158451.pdf#page=40)
provides the alternative window properties.

* Solar uses linear interpolation of tabulated beam optics. Diffuse radiation
  uses hemispherical SHGC 0.670 and transmittance 0.601 in place of the
  original 70-degree proxy. The 2C model treats transmission as radiant and
  the inward absorbed component as convective. The 1C gain split is unchanged.
* Glazing changes U from 2.70 to 2.10 W/(m² K), reducing window conductance
  by 7.2 W/K. Window optics are held independent of U. The 2C network
  recomputes window resistances. The alternative U assumes fixed surface
  coefficients and is not a measured site value.
* Floor mirrors the finish for storage only, as described above.

All eight combinations were simulated per case and model. The first three
columns average each factor's heating reduction over the six orders of
applying the changes, sharing interactions. They sum to the change before
rounding. All values are MWh with infiltration density fixed at 1.2 kg/m³.

| Case | Model | Solar | Glazing | Floor | Combined heat | Combined cool | Heat minus peer max |
|---|---|---:|---:|---:|---:|---:|---:|
| 600 | 1C | 0.067 | 0.438 | 0.245 | 4.217 | 5.948 | −0.287 |
| 600 | 2C | 0.066 | 0.528 | 0.311 | 4.407 | 5.990 | −0.097 |
| 900 | 1C | 0.099 | 0.401 | 0.110 | 2.012 | 3.116 | +0.198 |
| 900 | 2C | 0.096 | 0.475 | 0.155 | 1.869 | 2.831 | +0.055 |

Both 600 annual loads enter the ranges in both models. In 900 the three
assumptions close 75.4% (1C) and 93.0% (2C) of the original heating excess,
but cooling exceeds the 2.714 MWh maximum by 0.402 and 0.117 MWh.
At U = 2.40 alone, heating falls by 0.204 to 0.265 MWh across the four runs.
The attribution depends on the chosen endpoints.

The optical changes lower annual beam gains from 6.722 to 6.452 MWh and
raise diffuse gains from 3.097 to 3.912 MWh before zone allocation. Changing
only diffuse optics increases cooling by 0.382 to 0.548 MWh. Changing only
beam optics increases heating by 0.014 to 0.064 MWh. With glazing and floor
changes alone, 900 2C gives 1.962 MWh heating and 2.556 MWh cooling.
Adding the optical change removes another 0.093 MWh of heating but pushes
cooling above range. Validate diffuse sky radiation and interior absorption
independently before adopting an optical change.

A second set of eight combinations uses 0.988 kg/m³ for infiltration.
With all three changes, 900 heating falls to 1.824 and 1.683 MWh (1C and
2C), while cooling rises to 3.223 and 2.931 MWh. Case 600 heating becomes
3.990 and 4.180 MWh. The 1C value is just below the lower peer limit.
All these variants are benchmark diagnostics only.

## Interior solar distribution and free-floating temperatures

Run `python benchmarks/solar_distribution.py --out solar-distribution.json`.
The [results](solar-distribution.json) include 44 scenarios, each simulated
with thermostats and again with HVAC disabled. Each case checks annual
heating and cooling, hourly load peaks, and minimum, mean and maximum
free-floating air temperature against Buildings v9.1.0
[600FF](https://github.com/lbl-srg/modelica-buildings/blob/v9.1.0/Buildings/ThermalZones/Detailed/Validation/BESTEST/Cases6xx/Case600FF.mo)
and [900FF](https://github.com/lbl-srg/modelica-buildings/blob/v9.1.0/Buildings/ThermalZones/Detailed/Validation/BESTEST/Cases9xx/Case900FF.mo)
and the controlled cases above. Temperatures are hourly solver outputs,
so the extremes can differ from moving hourly averages. Peer ranges are
diagnostic comparisons, not certification or independent field validation.

The simplest 2C configuration meeting all 14 comparisons retained the
original window optics and solar split. It used the Denver mean-pressure
density for infiltration only, U = 2.10 W/(m² K) with optical profiles
held fixed, and the mirrored floor finish. The same assumptions gave the
following results for both models (`pressure_glazing_floor`).

| Case | Model | Heat MWh | Cool MWh | Peak heat kW | Peak cool kW | Min °C | Mean °C | Max °C | In range |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 600 | 1C | 4.055 | 5.674 | 2.985 | 6.184 | −11.66 | 25.50 | 66.04 | 6/7 |
| 600 | 2C | 4.246 | 5.741 | 3.127 | 6.044 | −12.13 | 25.27 | 64.74 | 7/7 |
| 900 | 1C | 1.918 | 2.920 | 2.643 | 3.316 | −2.05 | 25.52 | 46.40 | 3/7 |
| 900 | 2C | 1.773 | 2.650 | 2.627 | 2.929 | 1.28 | 25.29 | 44.95 | 7/7 |

In the allocated variants, [BESTEST table 5-13](https://publications.anl.gov/anlpubs/2020/05/158451.pdf#page=42)
assigns 64.2% of transmitted light to the floor, 32.3% to the remaining
surfaces and 3.5% to escape. Only the 2C box has a distinct floor node.
For 1C, replace the existing ISO window loss on transmitted light with 3.5%
and preserve its mass share. Neither change redistributes inward heat from
glass absorption. With the earlier tabulated optics, nominal density and
glazing/floor changes, this lowers 900 2C cooling from 2.831 to 2.710 MWh
but moves heating only from 1.869 to 1.866 MWh. Solar allocation alone
does not account for the original heating excess.

For the 1C upper bound, replace the mirrored floor response with the
physical finish's full areal heat capacity (19.5 or 112 kJ/(m² K)) before
computing the effective mass area. With the pressure and glazing assumptions
above, 900 heating and cooling fall to 1.724 and 2.677 MWh. Its minimum
temperature is still −0.04 °C against 0.6–2.2 °C. In 600 the heating peak
is 2.980 kW against 3.020–3.359 kW. All other checks pass. This bounds
the sensitivity to accessible storage, without establishing that all the
finish participates on an hourly time scale. Production defaults stay unchanged.

## 1C insulated floor storage

Run `python benchmarks/floor_storage.py --out floor-storage.json` for the
[capacities and 40 annual simulations](floor-storage.json). Each finish
is a single homogeneous slab over massless insulation. A 24-hour sinusoid
drives the room side. The far side of the insulation is held fixed.
The effective capacity is the amplitude of the stored energy per m² per
kelvin, computed from the difference between front and rear heat flux
amplitudes **as complex phasors** divided by angular frequency and the
driving temperature amplitude. A separate 256-cell finite-volume solution
agrees within 0.001% for both finishes, with and without a surface film,
for insulated and zero-flux rear boundaries.

| Case | Partition | Mirrored | Insulated, air driven | Insulated, surface driven | Physical limit |
|---|---:|---:|---:|---:|---:|
| 600 | 9.67 | 18.67 | 18.52 | 19.34 | 19.50 |
| 900 | 46.81 | 64.71 | 64.57 | 109.08 | 112.00 |

Units are kJ/(m² K). The mirrored result is exactly the zero-flux rear
solution with a room-side resistance of 1/6.7 m² K/W. Finite insulation
changes the heavyweight result by just 0.13 kJ/(m² K). The large difference
comes from whether the driving temperature is room air or the finish surface.
The 1C network already includes room-to-surface and surface-to-mass links.
Using the surface response avoids embedding another room film in this storage
estimate, but the aggregate network does not resolve a separate floor surface.
Agreement with the slab equation alone cannot validate that mapping.

The benchmark assigns each candidate to the finish before calculating zone
capacity and effective mass area. Geometry, steady floor loss, gains and
controls remain fixed. With the previous pressure and glazing assumptions,
original optics and surface-driven storage, the results are as follows.

| Case | Heat MWh | Cool MWh | Peak heat kW | Peak cool kW | Min °C | Mean °C | Max °C |
|---|---:|---:|---:|---:|---:|---:|---:|
| 600 | 4.038 | 5.652 | 2.981 | 6.163 | −11.60 | 25.50 | 65.65 |
| 900 | 1.733 | 2.688 | 2.588 | 3.054 | −0.15 | 25.52 | 45.17 |

Twelve of fourteen comparisons fall within the peer ranges. The 600 heating
peak is 0.039 kW below the minimum. The 900 free-floating minimum is 0.75 °C
too low even though the annual mean is in range. The full physical capacity
limit still misses those two checks. Increasing capacity beyond that limit
would be unphysical. With nominal glazing and density, surface-driven storage
alone lowers heating from 4.967 to 4.706 MWh in 600 and from 2.622 to 2.315
MWh in 900. Neither reaches its heating range on storage changes alone.

This experiment applies only to the insulated finish in the benchmark.
An ordinary internal slab can exchange heat at both faces. Applying a one-sided
response to both sides of that slab could double-count storage. No production
defaults or 2C calculations changed.

## Transfer to standard district inputs

Run `python benchmarks/ubem_calibration.py --model 1C --out venice-1C.json`
and repeat with `--model 2C`. Use `--epw` with the cached Denver EPW to
change only the weather. [Building and district results](ubem.json) compare
the same driver at ff764f2 and after correcting floor orientation. The
five-building example uses its existing geometry, materials, windows,
schedules and systems, a full hourly year, seed 1729 and shading disabled.
Building 21 retains the input's unusual 3 m height for 12 floors. All five
buildings used the compiled solver on every pass. All hourly sensible loads
were finite. Denver triggered a separate invalid division warning in the PV
battery state calculation. No battery outputs were used or validated.

The district loader reverses ceiling layers when constructing the floor.
Previously the 1C zone selected the back face again, losing the difference
between the two faces of an asymmetric slab. A room-oriented IntFloor now
uses its interior capacity in both the first and second area moments. A
reused ceiling still uses its opposite face. No new fields are required.
This is separate from the one-sided insulated finish experiment above.

| Venice district | Before | Corrected |
|---|---:|---:|
| 1C capacity, MJ/K | 14,602.29 | 15,111.71 |
| 1C heat, MWh | 1,321.512 | 1,321.416 |
| 1C cool, MWh | 83.567 | 83.199 |
| 2C heat, MWh | 1,393.942 | 1,393.942 |
| 2C cool, MWh | 79.253 | 79.253 |

Area and volume were unchanged per building. All 10 assemblies in the
example Materials workbook changed their paired slab capacity, from −5.29%
to +19.73%. Differences were negligible for all 93 URBEM and 48 Swedish
TABULA archetypes. The URBEM workbook maps ceiling references to constructions
typed GroundFloor, so the orientation check does not validate those surface
coefficients. The source workbooks were left untouched.

The second pass scales volume-based infiltration mass and vapour flows by
mean EPW pressure divided by 101325 Pa. It preserves mass-based inputs,
mechanical ventilation, zone air capacity and constant flow eligibility.
This benchmark-only approximation uses a fixed reference temperature.
Existing schedules can already include altitude adjustments.

| Weather | Model | Original heat MWh | Pressure experiment MWh |
|---|---|---:|---:|
| Venice | 1C | 1321.416 | 1320.562 |
| Venice | 2C | 1393.942 | 1393.060 |
| Denver | 1C | 1669.571 | 1507.009 |
| Denver | 2C | 1734.439 | 1565.185 |

Denver is a climate sensitivity on the Italian district. These results
measure implementation effects without establishing accuracy against
metered district demand. Neither pressure scaling nor benchmark window
and insulated-floor assumptions were applied to production districts.
