# Standard GeoJSON heating benchmark

[Six standalone GeoJSON buildings](../examples/district/inputs/Turin_residential.geojson) go through [City.simulate](../examples/district/geojson_benchmark.py) without any edits to the buildings or zones after import. Only exported building summaries and hourly CSV files are used for comparison. No reference-specific surfaces, windows, unit counts, gains, stairwells or thermal bridge corrections are injected. [All 36 building-year results](geojson-benchmark.csv) include both area conventions, total heating and cooling and the reported dwelling counts.

See also the [effective air volume](geojson-air-volume.md) and [envelope and heated area](geojson-fabric-area.md) sensitivities for both models.

The [component comparison](geojson-components.md) separates wall U, exposed area, roof, ground floor and glazing ratio.

The [boundary comparison](geojson-boundaries.md) tests ground temperatures, ground factors, thermal bridges and stairwells independently.

## Annual heating

The reference is the original-state useful heating need in [Politecnico di Torino, Table 33, page 89](https://episcope.eu/fileadmin/tabula/public/docs/scientific/IT_TABULA_ScientificReport_POLITO.pdf#page=89). These are modeled examples, not metered consumption. Sum positive hourly zone sensible loads in kW over 8,760 one-hour steps. This excludes boiler losses, DHW and electricity. Compare the total to published net area times published heating intensity. One example of each type forms the aggregate.

| Input scenario | Annual MWh 1C / 2C | Per EUReCA m2 1C / 2C | Per TABULA net m2 1C / 2C | Difference in annual heat 1C / 2C |
|---|---:|---:|---:|---:|
| Default, 197 days and 1 ACH | 1502.4 / 1580.1 | 130.6 / 137.3 | 151.5 / 159.3 | +54.5% / +62.5% |
| National season, 183 days and 1 ACH | 1455.0 / 1531.8 | 126.5 / 133.1 | 146.7 / 154.5 | +49.6% / +57.5% |
| Matched season and air exchange, 183 days and 0.3 ACH | 863.5 / 919.7 | 75.0 / 79.9 | 87.1 / 92.7 | -11.2% / -5.4% |

Reference total is 972.4 MWh, or 98.05 kWh per net m2 per year. The simulated area is 11,505.62 m2 versus 9,917 m2 published. Reporting a second denominator does not correct geometry, air volume, or the area-based dwelling estimate used inside the simulation.

| Type | EUReCA / TABULA m2 | Estimated / published dwellings | Reference | Default 1C / 2C | Matched 1C / 2C |
|---|---:|---:|---:|---:|---:|
| Detached through 1900 | 154.6 / 139 | 2 / 1 | 335 | 482.1 / 552.2 | 400.0 / 463.2 |
| Detached 1921-45 | 131.8 / 116 | 2 / 1 | 335 | 407.6 / 451.4 | 327.8 / 367.3 |
| Multifamily 1946-60 | 961.2 / 827 | 12 / 12 | 170 | 216.4 / 230.2 | 147.7 / 159.0 |
| Block 1961-75 | 2865.6 / 2450 | 37 / 40 | 134 | 168.2 / 177.2 | 99.8 / 106.2 |
| Block 1976-90 | 4125 / 3506 | 54 / 48 | 67.6 | 131.5 / 136.6 | 68.2 / 71.4 |
| Block 1991-2005 | 3267.4 / 2879 | 42 / 36 | 62.9 | 116.7 / 120.7 | 57.0 / 59.2 |

All intensities in this table use TABULA net m2. The oldest house remains high and the 1961-75 block low. Matching air exchange has a larger effect than shortening the season. A uniform infiltration value cannot be inferred from this sample.

## Input choices

The geometry is synthetic and uses projected coordinates in metres (EPSG:32632). The rectangles are separated by 200 m. Footprints use total lower-boundary areas from the [TABULA calculator](https://episcope.eu/communication/download). Heights equal published gross heated volume divided by footprint. Widths and locations are assumed. The envelope slots are the nearest bundled construction vintages. The standard GeoJSON path multiplies footprint by floors and estimates dwellings from 77 m2 each. It applies its standard window fraction. The bundled residential gains use Veneto settings. These assumptions and the Turin-Caselle weather file differ from the Italian national calculation.

The default changes only the simulation horizon to a full year and selects 1C or 2C. The national season runs October 15 through April 15 inclusive. The matched case additionally uses a temporary schedule workbook with all 72 residential infiltration cells set to 0.3 ACH as a proxy for TABULA's total natural ventilation. The original workbook is untouched. The temporary workbook is for this residential case only, since saving removes formula caches on unrelated non-residential sheets.

## Reproduce

From the repository root, save the [EnergyPlus Turin-Caselle IGDG file](https://energyplus-weather.s3.amazonaws.com/europe_wmo_region_6/ITA/ITA_Torino-Caselle.160590_IGDG/ITA_Torino-Caselle.160590_IGDG.epw) as torino.epw. Each run prints the output folder with config.json, normal City outputs and geojson_benchmark.csv.

```powershell
$env:PYTHONPATH = (Get-Location).Path
foreach ($model in '1C','2C') {
    foreach ($case in 'default','national','matched') {
        python examples/district/geojson_benchmark.py $model ./torino.epw --season $case
    }
}
```
