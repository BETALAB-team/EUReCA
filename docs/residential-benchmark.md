# Residential heating sensitivity and Italian archetypes

[Run the benchmark](../examples/district/residential_benchmark.py) with the project environment from the repository root. Each run prints a temporary output directory containing comparison.csv and the hourly building results. The Turin test needs the [EnergyPlus Torino-Caselle IGDG weather file](https://energyplus-weather.s3.amazonaws.com/europe_wmo_region_6/ITA/ITA_Torino-Caselle.160590_IGDG/ITA_Torino-Caselle.160590_IGDG.epw).

```powershell
$env:PYTHONPATH = (Get-Location).Path
foreach ($model in '1C','2C') {
    python examples/district/residential_benchmark.py $model
    python examples/district/residential_benchmark.py $model --turin-epw ./torino.epw
}
```

All cases use the 2023 calendar, 8,760 typical-weather hours and the same [residential gains](residential-schedules.md) as commit 86e0a51. Heating and cooling are the positive and absolute negative hourly sensible zone loads summed separately, divided by net floor area in m2. DHW is useful water heating demand on the same basis. All three are in kWh/(m2 year). Peak heating is building kW. Temperature statistics use winter indoor air temperature. All U-values are in W/(m2 K), including EUReCA's ground correction. Energy totals use rounded hourly CSV values.

## Venice control

[All 18 runs](residential-sensitivity.csv) use the same 1,512 m2, 20-unit block. Heating windows apply every day during the configured heating season at 20 C. Off means no heat outside the window. An 18 C setback allows heat outside the window. No summer control changes. Infiltration cases retain continuous winter availability. ACH denotes constant air changes per hour. Mechanical ventilation is zero.

| Window | ACH | Heating 1C / 2C | Minimum C 1C / 2C | Hours below 18 C 1C / 2C |
|---|---:|---:|---:|---:|
| All day | 1 | 105.5 / 109.9 | 20 / 20 | 0 / 0 |
| 06-22 | 1 | 95.2 / 100.5 | 13.3 / 14.8 | 1106 / 1062 |
| 06-10 and 12-22 | 1 | 92.6 / 97.6 | 13.2 / 14.5 | 1393 / 1363 |
| 06-09 and 15-22 | 1 | 83.9 / 87.9 | 11.7 / 12.6 | 2149 / 2095 |
| 06-09 and 17-22 | 1 | 75.5 / 77.7 | 9.8 / 10.9 | 2703 / 2805 |
| 06-09 and 15-22 with setback | 1 | 94.7 / 98.6 | 18 / 18 | 0 / 0 |
| All day | 0.7 | 86.5 / 90.4 | 20 / 20 | 0 / 0 |
| All day | 0.5 | 74.0 / 77.4 | 20 / 20 | 0 / 0 |
| All day | 0.3 | 61.4 / 64.5 | 20 / 20 | 0 / 0 |

Hard shutoffs raise the peak to 100.35 kW in both models and can prevent immediate recovery to 20 C. The 10-hour hard shutoff leaves 522 / 518 enabled winter hours below 19.9 C. The annual savings include reduced comfort. Heating availability and infiltration effects cannot be added.

## Turin comparison

For the subsequent matched-area study and residual errors, see the [detailed TABULA comparison](tabula-reproduction.md).

[All 36 runs](residential-archetypes.csv) use the six original-state areas and heating benchmarks from [Politecnico di Torino, TABULA national energy balances, Italy, Table 48](https://www.episcope.eu/downloads/public/docs/report/TABULA_TR2_D8_NationalEnergyBalances.pdf#page=57). These are calculated useful heating needs, not measured bills. TABULA used Turin UNI 10349 climate, simplified gains, thermal bridges and 0.3/h natural ventilation. The closest air exchange comparison here uses 0.3/h infiltration to represent total outdoor air. It does not measure envelope leakage.

The test uses unshaded rectangles, 3 m per floor, 12.5% window-to-wall ratio, year-specific [district constructions](../examples/district/inputs/Materials.xlsx), one household per detached house and the existing 77 m2 dwelling estimate elsewhere. Proxy geometry, envelope vintage, weather series, thermal bridges and internal gains differ from TABULA. Veneto household electricity assumptions are held fixed across both experiments. All Turin runs maintain 20 C heating availability throughout winter.

| TABULA type and period | Area m2 | EUReCA envelope | Reference | 0.3 ACH 1C / 2C | 0.5 ACH 1C / 2C | 1 ACH 1C / 2C |
|---|---:|---|---:|---:|---:|---:|
| SFH01 through 1900 | 139 | Before 1930 | 335 | 354.9 / 410.5 | 370.6 / 427.2 | 410.0 / 469.0 |
| SFH03 1921-45 | 116 | 1930-1945 | 335 | 288.9 / 323.2 | 304.4 / 339.4 | 343.1 / 379.9 |
| MFH04 1946-60 | 827 | 1945-1960 | 170 | 125.8 / 135.3 | 140.7 / 150.8 | 178.1 / 189.6 |
| AB05 1961-75 | 2450 | 1961-1970 | 134 | 87.1 / 92.9 | 101.9 / 108.2 | 138.8 / 146.5 |
| AB06 1976-90 | 3506 | 1981-1990 | 67.6 | 58.5 / 61.1 | 73.1 / 76.3 | 109.7 / 114.0 |
| AB07 1991-2005 | 2879 | 1991-2000 | 62.9 | 53.3 / 55.3 | 67.8 / 70.4 | 104.4 / 108.0 |
| Area-weighted, one of each | 9917 | | 98.05 | 76.50 / 81.41 | 91.20 / 96.65 | 127.99 / 134.68 |

This mix is illustrative. A district estimate requires actual counts and areas by vintage. The mean absolute percentage differences across the six types are 18.3% / 16.5% at 0.3 ACH, 12.8% / 14.0% at 0.5 ACH and 26.9% / 35.8% at 1 ACH. Check the pre-1930 wall construction and the 1961-1970 block envelope and exposed areas before fitting a common infiltration rate.
