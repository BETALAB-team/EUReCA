# Italian TABULA residential benchmark

Annual useful space heating in kWh per square metre of net heated floor area. Positive hourly sensible loads are summed separately from cooling and DHW. The six target values come from the national calculation in [Politecnico di Torino's scientific report, Table 33, p. 89](https://episcope.eu/fileadmin/tabula/public/docs/scientific/IT_TABULA_ScientificReport_POLITO.pdf#page=89). These are modeled examples. They cannot establish bias against measured consumption.

## Results

The closest case here uses 183 heating days, 20 C throughout the season, 0.3 air changes per hour (ACH) and the published dwelling counts. The previous benchmark used the same air exchange in the comparison below. No target demand was used to fit a construction.

| Type | TABULA | Old 1C / 2C | Detailed 1C | Error | Detailed 2C | Error |
|---|---:|---:|---:|---:|---:|---:|
| Detached through 1900 | 335 | 354.9 / 410.5 | 314.1 | -6.2% | 345.1 | +3.0% |
| Detached 1921-45 | 335 | 288.9 / 323.2 | 325.1 | -3.0% | 355.9 | +6.3% |
| Multifamily 1946-60 | 170 | 125.8 / 135.3 | 178.5 | +5.0% | 191.9 | +12.9% |
| Block 1961-75 | 134 | 87.1 / 92.9 | 149.8 | +11.8% | 159.2 | +18.8% |
| Block 1976-90 | 67.6 | 58.5 / 61.1 | 83.0 | +22.8% | 86.3 | +27.6% |
| Block 1991-2005 | 62.9 | 53.3 / 55.3 | 85.4 | +35.7% | 88.8 | +41.2% |
| Area-weighted, one of each | 98.05 | 76.50 / 81.41 | 114.24 | +16.5% | 120.61 | +23.0% |

Mean absolute error across the six types fell from 29.3 to 15.5 for 1C and 29.5 to 20.4 for 2C. Mean absolute percentage error fell from 18.3% to 14.1% for 1C and rose from 16.5% to 18.3% for 2C. The newer, lower-demand blocks carry more weight in the percentage error. The area-weighted comparison sums the annual energy for one of each example and divides by 9,917 m2. It is not a stock estimate.

## What drives the differences

[All 84 hourly simulation summaries](tabula-reproduction.csv) include these stages. The first six rows below are cumulative. The last two change one assumption each relative to national_season.

| Stage | Change | Area-weighted 1C | Area-weighted 2C |
|---|---|---:|---:|
| [Prior proxy](residential-archetypes.csv) | Original 197-day season at 0.3 ACH | 76.50 | 81.41 |
| geometry | Match thermal areas, orientations, storeys and assumed 2.7 m clear height | 111.50 | 118.90 |
| fabric | Equivalent opaque layers, glazing, shading and boundary adjustments | 109.83 | 115.22 |
| bridges | Add approximate bridging | 119.41 | 125.70 |
| full | Use reported apartments instead of area estimate | 117.81 | 124.03 |
| national_season | October 15 through April 15 inclusive | 114.24 | 120.61 |
| no_bridges | Remove bridge allowance | 105.07 | 110.57 |
| buffered | Use half the indoor-outdoor temperature difference for sheltered walls | 109.48 | 115.44 |

The geometry change includes all walls facing unheated spaces. At this intermediate step they still use the original outdoor wall construction. The fabric step treats them separately. AB07 has 760 m2 of such walls and 497.52 m2 of windows. Even without added bridging it reaches 76.7 / 79.4 against 62.9. Compare the hourly window gains and boundary heat losses to the national method before adjusting infiltration. The two sensitivities are not additive.

## Source choices and limitations

* [Italian brochure, 2011](https://episcope.eu/fileadmin/tabula/public/docs/brochure_until2012/IT_TABULA_TypologyBrochure_POLITO_2011.pdf), pp. 45, 49, 85, 104, 106 and 108 supplies original-state construction types, thicknesses where reported, U-values, glazing g-values, storeys and units. Where component U-values disagree with the later workbook, the brochure takes precedence. For example, AB05 has 299.2 m2 of exposed lower floor at U 1.56 and 59 m2 above unheated space at U 1.30.
* [TABULA calculator](https://episcope.eu/communication/download), Calc.Set.Building, IT.MidClim original variants, supplies component areas and windows by orientation. Net floor areas follow Table 33 to keep the target denominator. Gross volumes are for checking compactness only. The six surface-to-volume ratios reproduce the published values within rounding. The modeled air volume is net area times 2.7 m, an assumption. SFH01 / SFH03 / MFH04 / AB05 / AB06 / AB07 have 1 / 1 / 12 / 40 / 48 / 36 dwellings.
* [Reference definitions](../examples/district/tabula_it.py) replace thermal areas after rectangular extrusion. The footprint is a scaffold. The GeoJSON is not a surveyed reconstruction. Opaque areas are apportioned by facade length. Glazing follows the reported compass directions. Detached roofs use a horizontal equivalent. Interior partitions remain EUReCA defaults. Core conductivity is solved to match each effective U-value with a 15 mm interior finish. Densities and heat capacities are engineering assumptions. Neither model has a separate attic or stairwell zone.
* Sheltered walls and attic ceilings use the calculator's 0.3 m2 K/W extra resistance and zero opaque solar absorptance. Their exterior longwave treatment remains approximate. For lower floors, the boundary multiplier is 0.5 for ground or basement, 1 for exposed floor, with extra resistance for basement only. The assembly compensates for EUReCA's built-in ground adjustment. Thermal bridges are approximated as an opaque U increment of 0.05 W/(m2 K) for SFH01 and 0.10 elsewhere. These are calculator-based proxies. The Italian national procedure instead uses construction-specific percentages. Frame and permanent shading multipliers are each 0.8 per p. 86 of the scientific report. EUReCA retains angular solar optics.
* The same [Turin-Caselle IGDG weather](https://energyplus-weather.s3.amazonaws.com/europe_wmo_region_6/ITA/ITA_Torino-Caselle.160590_IGDG/ITA_Torino-Caselle.160590_IGDG.epw) and [household profile](residential-schedules.md) as the prior benchmark are retained. The national method uses UNI 10349 climatic data, simplified gains and heat capacity. The current comparisons cannot assign the residual to either solver alone.
* CSV fields use m2 for areas, m3 for volumes, W/K for ua, kW for peak_kw and degrees Celsius for min_winter_C. Heating, cooling and DHW are annual kWh/m2. Error is signed relative to TABULA. Winter comfort and other controls are checked from 8,760 hourly records per simulation.

## Reproduce

Run from the repository root with the EPW above saved as torino.epw. Each invocation prints its output directory. Both switches are confined to the benchmark.

```powershell
$env:PYTHONPATH = (Get-Location).Path
foreach ($model in '1C','2C') {
    python examples/district/residential_benchmark.py $model --turin-epw ./torino.epw --tabula
    python examples/district/residential_benchmark.py $model --turin-epw ./torino.epw --tabula --national-season
}
```
