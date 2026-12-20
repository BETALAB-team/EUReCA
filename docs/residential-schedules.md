# Representative Italian residential gains

The bundled [residential settings](../examples/district/inputs/Schedules_total.residential.json) select the household model by exact worksheet name. Keep the matching `<stem>.residential.json` beside a workbook to enable it. Omit it for workbook-only residential gains. The non-residential ISO presets have their own independent file. The Padua variant retains its original settings.

## Assumptions

* The district still uses one zone per use. Each zone multiplies the per-dwelling power by its existing dwelling count (in the GeoJSON example, floor area divided by 77 square metres, rounded with a minimum of one). The model leaves infiltration, ventilation, thermostats, humidity controls and domestic hot water unchanged.
* The default household has [2.2 residents based on ISTAT's 2024 national mean](https://www.istat.it/news-dati-alla-mano/litalia-e-un-paese-per-single/). [Hourly home and sleep fractions](../eureca/city/residential.py) are provisional engineering assumptions for weekdays, Saturdays and Sundays. Project holidays use Sunday. The assumed total metabolic rates are 75 W asleep and 120 W awake at home. The existing people model assigns 43% to latent heat. These curves have not been fitted to Italian time-use microdata.
* The regional ownership probabilities multiplied by the means of [EUReCA's consumption distributions](../eureca/building/occupant/electric_load_italian_distribution.py) give expected annual kWh per dwelling. The household file explicitly selects Veneto for this Venice example. Set the region there for other locations. Cooling splits are excluded and lights are separated. Fridges and freezers run at constant mean power. Other loads include standby and awake activity with meal peaks, informed by the [Italian household monitoring study](https://www.mdpi.com/2075-5309/10/12/217).
* Lights follow awake residents. Their relative weight falls linearly from 100% to 10% as solar elevation rises from 0 to 15 degrees. Loading without weather uses 07:00 to 18:00 as the daylight interval. This approximates daylight availability without modeling interior illuminance. Annual normalization preserves the regional totals. The existing electric load model releases all appliance and lighting power as sensible heat indoors. Heat lost through drains and exhaust remains a source of uncertainty.

## Controlled comparison

An hourly 2023 simulation used Venice-Tessera weather, four identical unshaded 21 by 18 m footprints, four floors each, 12 m height, unit wall and volume coefficients, the district 1981-1990 envelope, gas boiler with low-temperature radiators and split cooling. Each 1,512 square metre block had 20 apartments modeled as one residential zone. The four cases progressively replaced original workbook gains. Summing positive and absolute negative hourly zone sensible loads separately gives annual thermal demand in kWh per square metre. Values are from rounded hourly CSV output.

| Cumulative change | 1C heating | 2C heating | 1C cooling | 2C cooling |
|---|---:|---:|---:|---:|
| Workbook baseline | 121.46 | 126.48 | 5.41 | 5.22 |
| Occupants | 117.30 | 122.15 | 6.43 | 6.28 |
| Add appliances | 108.14 | 112.64 | 9.29 | 9.23 |
| Add lighting | 105.48 | 109.89 | 9.86 | 9.83 |

The incremental effects depend on the order of changes. This sensitivity case does not measure agreement with observed district consumption.
