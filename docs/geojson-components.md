# Envelope components in the Turin GeoJSON benchmark

[All 168 building-years](geojson-components.csv) use the [standard City workflow](geojson-benchmark.md). Each run changes one assumption from its own baseline. Annual useful heating is the sum of positive hourly zone sensible loads divided by 9,917 m2 of published net area. The six references total 972,409.7 kWh or 98.05 kWh/m2 per year.

## Annual heating in kWh/m2

Matched runs use 183 heating days, 0.3 ACH and the [70% air volume estimate](geojson-air-volume.md). Defaults use 197 days, 1 ACH and full volume. Both use the original 11,505.62 m2 of simulated floor area and 149 estimated dwellings. No NetFloorArea override is applied.

| Single change | Matched 1C | Matched 2C | Default 1C | Default 2C |
|---|---:|---:|---:|---:|
| Base | 79.41 | 84.78 | 151.50 | 159.33 |
| External wall U | 82.42 | 88.00 | 154.67 | 162.79 |
| Exposed opaque area, fixed glass | 82.95 | 88.48 | 155.21 | 163.16 |
| Gross facade area, fixed ratio | 86.53 | 92.40 | 158.89 | 167.19 |
| Roof transmission | 77.56 | 82.63 | 149.58 | 157.05 |
| Ground-floor transmission | 70.30 | 74.72 | 141.74 | 148.45 |
| Glazing ratio | 82.43 | 88.21 | 154.49 | 162.82 |

Do not sum the rows. The two area scenarios are alternative definitions. They overlap with the glazing ratio case. The [whole-envelope test](geojson-fabric-area.md) included approximate bridges and buffered walls. These tests exclude both from outdoor wall targets and retain the original glazing U and solar properties.

## External wall U-values and exposed areas

[Reference inputs](../examples/district/tabula_it.py) exclude stairwell walls from the exposed area. Door area is excluded from wall and window targets. Multiple outdoor wall types use the area-weighted U. Each row gives the GeoJSON U and reference U in W/(m2 K), followed by the outdoor opaque area in m2 and reference window fraction.

| Type | Base U | Target U | Base area | Target area | Target WWR |
|---|---:|---:|---:|---:|---:|
| SFH01 | 2.582 | 1.610 | 213.2 | 224.9 | 7.2% |
| SFH03 | 1.349 | 1.480 | 198.3 | 212.0 | 6.4% |
| MFH04 | 1.055 | 1.480 | 650.2 | 586.1 | 20.3% |
| AB05 | 0.984 | 1.100 | 1825.3 | 2239.0 | 12.5% |
| AB06 | 0.671 | 0.760 | 1964.3 | 2119.2 | 14.6% |
| AB07 | 0.604 | 0.592 | 1634.2 | 1768.9 | 22.0% |

SFH01 heating falls by 70.11 / 91.77 kWh/m2 with the wall U change alone. MFH04 moves in the opposite direction. Changing opaque area alone raises total opaque area from 6,486 to 7,150 m2, holding glass at 927 m2. Changing gross facade area at 12.5% glazing increases glass to 1,064 m2 as well. Area changes also affect the participating thermal mass.

## Roof and ground floor

The temporary materials workbook matches reconstructed component W/K on unchanged horizontal areas by varying layer resistance. Layer thickness, density and specific heat stay fixed. Dynamic response can still change. Roof conductance falls from 2,263 to 1,951 W/K using the reference roof or ceiling area and U, with 0.3 m2 K/W extra attic resistance for multifamily types. Lower boundary conductance falls from 2,640 to 1,218 W/K using the sum of each segment's area times its boundary factor divided by total resistance. The effective U accounts for the engine's ground multiplier once. The basement and ground factors are reconstruction assumptions, not measured losses. Neither test creates unheated zones or changes the exterior temperature model.

## Window-to-wall ratio

Changing the glazing fraction alone replaces opaque area with glass at fixed gross facade area. The same ratio applies to each orientation. Glazing increases from 927 to 1,183 m2 in total, changing both conduction and solar gains. The two detached houses have less glazing and lower heating, while AB07 has more glazing and higher heating.

## Reproduce

Use the weather file from the [base benchmark](geojson-benchmark.md). WindowToWallRatio is an optional fraction from 0 to 0.999, default 0.125. FacadeAreaCoeff is a positive multiplier on gross vertical wall area before shared-wall processing, default 1. Both leave roof and ground areas unchanged. This test uses detached rectangles without shared walls. Each run exports areas.csv and ua.csv alongside the hourly results. The baseline outputs matched the prior runs. Floor area, dwelling count and volume stayed fixed within each set. Unchanged conductances agreed within 0.005 W/K per component after geometry rounding.

```powershell
$env:PYTHONPATH = (Get-Location).Path
foreach ($model in '1C','2C') {
    foreach ($season in 'matched','default') {
        $volume = if ($season -eq 'matched') { 'net70' } else { 'gross' }
        foreach ($case in 'base','wall_u','opaque','facade','roof','ground','wwr') {
            python examples/district/geojson_benchmark.py $model ./torino.epw --season $season --air-volume $volume --sensitivity $case
        }
    }
}
```
