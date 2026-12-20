# Envelope transmission and heated floor area

[96 building-years](geojson-fabric-area.csv) from the [standard GeoJSON benchmark](geojson-benchmark.md), with six Turin archetypes per run. Each row uses the same City.simulate path. The matched runs use 183 heating days, 0.3 ACH and the [70% air volume estimate](geojson-air-volume.md). Defaults use 197 days, 1 ACH and full volume. Within each set, weather, schedules, airflow, geometry and glazing stay fixed.

## Annual useful heat in kWh per published net m2

The six buildings together have 9,917 m2 of published net area. The reference is 98.06 kWh/m2 per year. Sum positive hourly sensible loads across all buildings before dividing by area.

| Change | Matched 1C | Matched 2C | Default 1C | Default 2C |
|---|---:|---:|---:|---:|
| Base | 79.41 | 84.78 | 151.50 | 159.33 |
| Net area only | 82.26 | 87.78 | 154.55 | 162.52 |
| Transmission only | 106.51 | 115.31 | 180.05 | 192.09 |
| Both | 109.35 | 118.32 | 183.09 | 195.29 |

## Heated floor area

The optional GeoJSON property NetFloorArea gives whole-building heated floor area in m2. Use a finite positive number. Missing or null values retain footprint times floors. Mixed uses share the supplied area in proportion to floor count. Volume, partitions, slabs and envelope areas still use geometric dimensions. The regular dwelling estimate rounds each zone's area divided by 77 m2, with a minimum of one.

Changing only the reporting denominator from 11,505.62 to 9,917 m2 raises the matched base intensity from 68.45 to 79.41 in 1C and 73.07 to 84.78 in 2C, with identical total heat. Applying the same net area inside the simulation reduces estimated dwellings from 149 to 130. Fewer households reduce internal gains. The additional change on a fixed denominator is +2.85 and +3.00 respectively. Both houses still round to two units and their heating stays unchanged.

## Envelope transmission

The component columns in the CSV are sums of area times effective U in W/K, including the solver's ground adjustment. The target is the [earlier reconstruction](tabula-reproduction.md) with approximate bridges and sheltered boundaries. These coefficients are estimates. No annual heating results were used to set them.

| Building | GeoJSON W/K | Reconstructed W/K | Matched change 1C kWh/m2 | Matched change 2C kWh/m2 |
|---|---:|---:|---:|---:|
| SFH01 | 1029 | 725 | -106.49 | -137.27 |
| SFH03 | 689 | 630 | -26.09 | -32.14 |
| MFH04 | 2028 | 2463 | +30.44 | +35.53 |
| AB05 | 4066 | 6195 | +51.41 | +59.90 |
| AB06 | 3896 | 4700 | +14.42 | +15.90 |
| AB07 | 2700 | 4054 | +29.47 | +32.53 |

Total conductance rises from 14.41 to 18.77 kW/K. The apartment blocks dominate the aggregate. The two houses move in the opposite direction. A uniform multiplier would hide that difference.

For this six-vintage fixture, each building has its own envelope. A temporary workbook scales opaque U values proportionally to reach each total after subtracting unchanged window conductance. Layer resistance changes through conductivity or air-gap resistance. Thickness, density, specific heat and solar absorptance stay fixed. Changing resistance also affects dynamic heat transfer. This test cannot identify which physical assembly or missing boundary accounts for the difference. It does not recreate stairwells or validate a production U-value correction.

## Reproduce

Use the weather file from the [base benchmark](geojson-benchmark.md). The first output line gives the run directory. The script reads surface properties after simulation to write ua.csv. The base file supplies the coefficients for the temporary workbooks.

```powershell
$env:PYTHONPATH = (Get-Location).Path
foreach ($model in '1C','2C') {
    foreach ($season in 'matched','default') {
        $volume = if ($season -eq 'matched') { 'net70' } else { 'gross' }
        $options = @($model, './torino.epw', '--season', $season, '--air-volume', $volume)
        $base = python examples/district/geojson_benchmark.py @options
        $base
        $ua = Join-Path $base[0] 'ua.csv'
        foreach ($case in 'area','ua','both') {
            python examples/district/geojson_benchmark.py @options --sensitivity $case --baseline-ua $ua
        }
    }
}
```
