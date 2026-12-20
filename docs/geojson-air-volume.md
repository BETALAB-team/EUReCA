# Effective air volume in the Turin GeoJSON benchmark

The [six standard GeoJSON inputs](geojson-benchmark.md) omit VolCoeff. City uses 1.0, so the zone air volume equals the full extruded volume. Both models use the same airflow in m3/h, calculated as ACH times zone volume. The [Italian TABULA report](https://episcope.eu/fileadmin/tabula/public/docs/scientific/IT_TABULA_ScientificReport_POLITO.pdf#page=54) gives gross heated volume in Table 28, 0.3 ACH on page 86 and net floor areas and heating targets in Table 33. The exact ventilated volumes used for those targets could not be verified.

Two estimates bracket a small range of plausible inputs. The 70% case uses the [regional guidance, page 32](https://www.regione.vda.it/allegato.aspx?pk=81641#page=32) fallback for unknown net volume with walls up to 45 cm thick. The second assumes a uniform 2.7 m clear height over the published net area. Neither is a measured volume.

## Annual useful heating

Sum positive hourly sensible loads across one building of each type and divide by 9,917 m2 of TABULA net area. The reference is 98.06 kWh/(m2 year). Compare rows within a season. The default season has 197 heating days and the matched season has 183.

| Season and volume | ACH | Volume m3 | Flow m3/h | 1C kWh/(m2 year) | 2C kWh/(m2 year) |
|---|---:|---:|---:|---:|---:|
| Default gross | 1.00 | 36,099 | 36,099 | 151.50 | 159.33 |
| Default 70% | 1.00 | 25,270 | 25,270 | 124.72 | 131.66 |
| Matched gross | 0.30 | 36,099 | 10,830 | 87.07 | 92.74 |
| Matched 70% | 0.30 | 25,270 | 7,581 | 79.41 | 84.78 |
| Matched net area x 2.7 m | 0.30 | 26,776 | 8,033 | 80.47 | 85.88 |
| Matched gross, equal airflow control | 0.21 | 36,099 | 7,581 | 79.41 | 84.78 |

At equal airflow, changing the volume affects aggregate heating by less than 0.002 kWh/(m2 year) in either model. The change at fixed ACH is almost entirely due to air exchange. The default overestimate shrinks, while the matched-season underestimate grows. Individual buildings still differ substantially. See [48 building results](geojson-air-volume.csv) and [gross baselines](geojson-benchmark.csv). Each delta uses the same model and season at its original ACH. Floor areas, unit counts, hourly appliance electricity and DHW demand matched the corresponding baseline throughout.

## Reproduce

Use the weather and environment from the [base benchmark](geojson-benchmark.md). Each run writes temporary inputs before City imports them. The 0.21 ACH control leaves the GeoJSON unchanged. No zone objects are edited.

```powershell
$env:PYTHONPATH = (Get-Location).Path
foreach ($model in '1C','2C') {
    foreach ($volume in 'gross','net70','height27','flow_only') {
        python examples/district/geojson_benchmark.py $model ./torino.epw --season matched --air-volume $volume
    }
    foreach ($volume in 'gross','net70') {
        python examples/district/geojson_benchmark.py $model ./torino.epw --season default --air-volume $volume
    }
}
```
