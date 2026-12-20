# Ground boundaries, thermal bridges and stairwells

The [192 building-years](geojson-boundaries.csv) cover six standalone GeoJSON archetypes, eight cases, two operating conditions and both dynamic models. The [standard City benchmark](geojson-benchmark.md) supplies the geometry, weather, envelopes and schedules. All changes enter through optional GeoJSON properties before simulation. Each row starts from the base case. The soil_raw row deliberately changes two inputs to check their interaction.

## Annual useful heating in kWh per published net m2

The six reference buildings total 9,917 m2 and 98.05 kWh/m2 per year. Matched runs use 183 days, 0.3 ACH and the estimated 70% volume. Defaults use 197 days, 1 ACH and full volume. Both use the original simulated 11,505.62 m2 and 149 dwellings. Each result sums positive hourly sensible loads across all six buildings and divides by 9,917 m2.

| Case | Matched 1C | Matched 2C | Default 1C | Default 2C |
|---|---:|---:|---:|---:|
| Base | 79.41 | 84.78 | 151.50 | 159.33 |
| Soil at 0.5 m | 78.21 | 83.54 | 150.77 | 158.62 |
| Soil at 2 m | 75.92 | 81.12 | 148.47 | 156.18 |
| Lower boundary factors only | 76.56 | 81.62 | 148.45 | 155.94 |
| Soil at 2 m with unreduced U | 81.63 | 87.59 | 154.85 | 163.49 |
| Bridges only | 86.79 | 92.45 | 159.24 | 167.33 |
| Stairwell at half temperature difference | 88.61 | 94.34 | 161.15 | 169.31 |
| Stairwell with extra resistance | 93.59 | 99.51 | 166.37 | 174.70 |

## Ground floor

Both models normally use outdoor air and 0.7 times the slab U. GroundDepth_m selects monthly EPW temperatures at an available depth. They are held constant within each month. The 1C model shifts the mass-node boundary by the floor share of opaque conductance. The 2C model replaces only the floor term of the equivalent outdoor temperature. This sensitivity applies soil temperatures to the whole lower boundary, including basement and exposed-floor proxies. The EPW profile is an estimate of soil temperature, not a measured under-slab temperature.

GroundFloorFactor replaces the 0.7 multiplier without changing construction layers. The factor-only test uses the [reference lower boundary shares](../examples/district/tabula_it.py) at outdoor temperature. Ground and basement segments use 0.5 and exposed floor uses 1. AB05 therefore uses 0.918 and all others 0.5. Total floor conductance falls from 2,640 to 2,190 W/K. The [earlier component test](geojson-components.md) also changed slab properties and basement resistance, reaching 1,218 W/K. Its larger heating reduction cannot be attributed to the boundary factor alone.

The soil_raw control sets GroundFloorFactor to 1 at 2 m. The resulting 3,772 W/K reverses the sign of the change relative to base. These runs do not establish which treatment is physically appropriate for a particular site.

## Thermal bridges

The [earlier reconstruction](tabula-reproduction.md) suggests an allowance of 0.05 W/(m2 K) for SFH01 and 0.10 elsewhere. Multiply by simulated opaque walls, roof and floor to obtain 1,041 W/K across all buildings. This is a sensitivity without junction lengths or measured linear transmittances. Check for allowances already included in construction U-values before applying it elsewhere.

## Stairwells

The last sheltered wall of each multifamily reference is treated as a proxy for an unheated stairwell. The primary test uses half the indoor-outdoor temperature difference, giving 1,300 W/K. The alternative uses area divided by (1/U + 0.3 m2 K/W), giving 2,004 W/K. These are mutually exclusive estimates. Both detached houses have zero added conductance and unchanged annual heating. The largest primary change is AB05 at +16.75 / +17.43 kWh/m2 for 1C / 2C.

Both bridge and stairwell cases use AdditionalHeatLoss_W_K, a whole-building sensible conductance shared by floor count. It connects zone air to outdoor temperature with no extra air exchange, glazing, solar gain or storage. It does not simulate a separate stairwell zone. These options were tested in hourly 1C and 2C runs only. The extra conductance and soil temperature are not included in the monthly quasi-steady method or the heating design power formula.

## Verification and reproduction

Both baselines matched the previous annual outputs. Geometry, volume, floor area, unit counts and wall, roof and window conductances matched within each operating condition. A regression test checks that an additional 30 W/K requires 450 W at a 15 K temperature difference in both models. See the [weather instructions](geojson-benchmark.md). Each run prints the output folder with the generated inputs, hourly results, areas.csv, ua.csv and geojson_benchmark.csv.

```powershell
$env:PYTHONPATH = (Get-Location).Path
foreach ($model in '1C','2C') {
    foreach ($season in 'matched','default') {
        $volume = if ($season -eq 'matched') { 'net70' } else { 'gross' }
        foreach ($case in 'base','soil','shallow','factor','soil_raw','bridges','stairs','stairs_r') {
            python examples/district/geojson_benchmark.py $model ./torino.epw --season $season --air-volume $volume --sensitivity $case
        }
    }
}
```
