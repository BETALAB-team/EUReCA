# GeoJSON floor area and mixed-use mass

Compared with commit `711739e`. All energies below are annual sensible zone
loads in MWh. Heating and cooling are summed separately per zone before
aggregation. Cooling is shown as a positive magnitude.

## Five-building example district

| Model | Heating before | Heating after | Change | Cooling before | Cooling after | Change |
|---|---:|---:|---:|---:|---:|---:|
| 1C | 1247.83 | 1321.51 | +5.90% | 92.97 | 83.57 | −10.11% |
| 2C | 1482.91 | 1393.09 | −6.06% | 93.58 | 78.01 | −16.64% |

Used the bundled `examples/district/inputs` files, including
`Example_District - Copia.geojson`, Venice weather, Materials, Schedules_total
and systems. For each model in a fresh process, set the example config to
January 1 through December 31, 2023 at one step per hour. Seed Python and
NumPy with 1729. Construct City with shading disabled, run
`loads_calculation(region="Veneto")` and call each building's `simulate`.
All 8,760 hourly values per zone were finite in each run. Integrate the
positive and negative parts of `TZ sensible load [kW]` independently.

Total zone floor area changed from 60,688.8 to 62,664.2 m² and volume from
72,823.4 to 80,632.2 m³. The example retains its original coefficients and
building 21's unusual 3 m total height for 12 floors. These differences
measure sensitivity to the implementation. No measured loads were used.

## Isolating the changes

The same 10 × 10 m, four-storey, 12 m high building uses the first example
feature's envelope and VolCoeff 1. The mixed-use case splits off the bottom
storey with ExtWallCoeff 1. The single-use case sets ExtWallCoeff to 1.2.
Each row changes only the relevant calculation between revisions.

| Case | Model | Heating before | Heating after | Cooling before | Cooling after |
|---|---|---:|---:|---:|---:|
| Mixed-use mass | 1C | 35.936 | 38.447 | 5.089 | 6.090 |
| Mixed-use mass | 2C | 43.031 | 39.452 | 4.883 | 6.339 |
| Single-use area and volume | 1C | 46.261 | 45.336 | 6.659 | 6.206 |
| Single-use area and volume | 2C | 47.402 | 46.567 | 6.979 | 6.513 |

The controlled cases use Venice weather, no shading, 80/48 W/m² convective
and 120/48 W/m² radiant gains, 0.414 ACH at 1.2 kg/m³, 20/27 °C limits
and the calibration benchmark's ideal sensible kernels with 1,200 hours of
cyclic warm-up. With one use and both coefficients at 1, heating and cooling
were unchanged to six decimal places in both models. With ExtWallCoeff 1.2
the corrected floor area and volume stay at 400 m² and 1,200 m³ while the
exterior surface areas retain the factor of 1.2.

The slab between uses contributes a ceiling mass to the lower zone and a
floor mass to the upper zone. This preserves the existing internal-mass
approximation without adding interzone heat exchange. The standalone
BESTEST and FLEXLAB boxes bypass the GeoJSON importer.
