# Independent checks of the TABULA heating gap

The three substitutions together close **52.3% of the 1C gap and 30.5% of the 2C gap**. Unheated-space assumptions have the largest effect. The alternative boundary factors are uncertain, especially for MFH04. The individual changes below are sensitivities relative to the same control and should not be added.

| Experiment | 1C heating | 1C gap closed | 2C heating | 2C gap closed |
|---|---:|---:|---:|---:|
| Original national-season case | 114.24 | 0% | 120.61 | 0% |
| Unheated boundaries | 109.83 | 27.3% | 116.33 | 19.0% |
| Window solar | 112.64 | 9.9% | 120.58 | 0.1% |
| Internal gains | 111.78 | 15.2% | 118.04 | 11.4% |
| Combined rerun | 105.78 | 52.3% | 113.73 | 30.5% |

All values are area-weighted kWh/(m2 year). TABULA is 98.05. The remaining gaps are 7.73 and 15.68. These reductions measure sensitivity to the selected assumptions, not proof of error against measured consumption.

* Removing outdoor longwave exchange alone reduces heating by 2.87 / 2.60. The boundary factors account for the remainder of the boundary change. For MFH04, increased heat transfer through the attic and lower floor outweighs the reduced wall and sky losses.
* Winter window gains are 9.62 / 11.33 in the baseline. Consistent diffuse shading alone raises 2C heating by 1.65. The fixed optical correction then lowers it by 1.68, leaving a small net change. The 1C solar case and the 2C solar case both admit 11.42. Individual buildings can move in opposite directions.
* Annual mean sensible gains rise from 4.71 to 5.41 W/m2 in the internal case. Holding annual heat constant and flattening timing instead increases heating by 0.50 / 0.52. The difference is mainly intensity. The zero-gain controls raise heating by 8.68 / 10.94 for window solar and 20.80 / 21.61 for internal gains. They have some unmet heating hours (minimum 18.52 and 16.98 C respectively), so these extreme controls are capacity-limited.
* Only the diagnostic cases change. The production engine and residential inputs are untouched.

| Type | TABULA | 1C combined | 2C combined |
|---|---:|---:|---:|
| SFH01 | 335 | 310.58 | 343.14 |
| SFH03 | 335 | 320.77 | 353.17 |
| MFH04 | 170 | 178.21 | 195.91 |
| AB05 | 134 | 141.32 | 152.54 |
| AB06 | 67.6 | 75.53 | 79.84 |
| AB07 | 62.9 | 73.03 | 77.65 |

## Method and controls

Use the [previous benchmark](tabula-reproduction.md) with Turin-Caselle weather, one of each reference type, 9,917 m2 total net area, 20 C heating during the same 183 days, 0.3 ACH and unchanged thermal bridges. The reference is modeled useful heating from [Politecnico di Torino, pp. 86 and 89](https://episcope.eu/fileadmin/tabula/public/docs/scientific/IT_TABULA_ScientificReport_POLITO.pdf#page=86). All runs use 8,760 hourly steps. Heating is the sum of positive sensible loads per net m2. The reference does not include DHW or system losses.

* **Unheated boundaries.** In the original reconstruction an attic ceiling or sheltered wall absorbed no shortwave radiation but still exchanged longwave radiation with the sky and surroundings. The sky case removes this exposure at unchanged UA. After network assembly these opaque surfaces use the solver's non-radiating outdoor temperature path, retaining their construction and mass. The boundary case also replaces the added 0.3 m2 K/W resistance with temperature factors of 0.5 for sheltered walls and basements, 0.9 for uninsulated attics and 0.7 for the insulated AB07 attic. Ground and outdoor floors retain their previous treatment. These are illustrative categories from [ANIT's guidance on unheated spaces](https://www.anit.it/wp-content/uploads/groups-file-access/Manuale-ANIT-Isolamento-locali-non-riscaldati.pdf#page=15). The actual ventilation and temperatures of the buffer spaces are unknown.
* **Window solar.** The diffuse case applies the 0.8 obstruction factor to direct and diffuse radiation alike. The 1C solver already does this. The 2C solver applies it only to direct radiation. The solar case also uses a fixed 0.9 times normal g-value instead of incidence-dependent optics and 70-degree diffuse incidence. It keeps the 0.8 glazed fraction and uses the normal-incidence radiant/convective split for 2C. The benchmark reads the same backing fields as the solvers because the external shading getter returns the internal value. Neither production path was edited.
* **Internal gains.** The flat case retains the annual mean sensible power and mean convective fraction of each building. The internal case sets constant sensible watts per dwelling to 7.987 A - 0.0353 A squared up to 120 m2 and 450 W above that, with A the average dwelling area. This is a proxy for the national procedure from [ENEA, section 4.2.9](https://www.ricercasistemaelettrico.enea.it/archivio-documenti/send/153-report-2016-progetto-d-7/4047-sviluppo-di-una-procedura-semplificata-per-la-valutazione-del-potenziale-di-aggregabilita-di-utenze-residenziali.html#page=31). The exact inputs of the historical calculation are unavailable. A sensible-only adjustment keeps moisture, electricity and DHW unchanged.
* **Combined** uses boundary, solar and internal together. The two zero-gain controls remove window solar or sensible internal heat separately to measure their contribution. They are diagnostic extremes.

[All 120 results](tabula-diagnostics.csv) include heating-season solar and sensible internal heat inputs before utilization in kWh/m2, annual mean sensible W/m2, envelope UA in W/K, and heating reduction relative to each matching baseline. Positive reduction closes a positive gap. Every scenario has the same hourly electricity and hot-water loads as its control. Minor differences from rounding hourly loads and polygon areas are possible.

Run the following from the repository root with the [Turin EPW](https://energyplus-weather.s3.amazonaws.com/europe_wmo_region_6/ITA/ITA_Torino-Caselle.160590_IGDG/ITA_Torino-Caselle.160590_IGDG.epw) saved as torino.epw.

```powershell
$env:PYTHONPATH = (Get-Location).Path
foreach ($model in '1C','2C') {
    python examples/district/residential_benchmark.py $model --turin-epw ./torino.epw --tabula --national-season --diagnostics
}
```
