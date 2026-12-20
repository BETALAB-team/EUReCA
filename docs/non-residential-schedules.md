# Representative non-residential spaces for EUReCA

The bundled district uses one thermal zone per distinct use. Set `End Use` to one of the following names. For a mixed building, set `Lower End Use` and `Upper End Use` to the ground-floor and remaining-floor uses. An alias and its canonical name refer to the same zone.

| Use | Legacy alias | Annex D | Conditioning hours (local time, end exclusive) |
|---|---|---|---|
| office | services | Of-1 | Mon-Fri 07:00-21:00 |
| school | | Ed-1 | Teaching weekdays 08:00-16:00 |
| university | | Ed-5 | Teaching weekdays 08:00-18:00 |
| retail | shop | Sh-2 | Daily 09:00-22:00 |
| restaurant | food | Rs-1 | Daily 10:00-23:00 |
| hotel | | Ht-1 | Daily 19:00-10:00 across midnight |
| hospital | medical | Hp-1 | Continuous |
| clinic | | Hp-8 | Mon-Fri 08:00-18:00, Sat 08:00-16:00 |

## Selecting and adapting profiles

[Schedules_total.iso18523.json](../examples/district/inputs/Schedules_total.iso18523.json) selects the [Python profiles](../eureca/city/iso18523.py). The adjacent JSON takes precedence over daily worksheet values only for listed names and aliases. Copy both files to retain these profiles. A workbook without its matching `<stem>.iso18523.json` uses its own sheets, including custom schedules. To restore an individual worksheet, remove its name from the alias map or remove the profile and all its aliases. Unlisted uses keep their workbook settings unless enabled separately through the [residential gains configuration](residential-schedules.md).

* The reference year sets weekdays. Workbook holidays use the Sunday pattern. The editable inclusive breaks approximate the longer closures in Annex B calendars B and C. Local holidays and annual operating days can differ from the ISO example year.
* EUReCA applies simultaneous use to active gains and ventilation, retaining the minimum equipment load as standby. The occupied portion sets the whole zone to 22 C heating and 26 C cooling during the respective simulation seasons. Off hours disable conditioning. Infiltration remains 0.3 air changes per hour. AHU supply assumptions follow the district example. System settings come from GeneralData under the profile name, its legacy alias or the configured template, in that order.
* Daily hot water is distributed in proportion to hourly occupant gains and scaled by peak daily simultaneous use. Per-person references use design density. School includes lunch. Restaurant and clinic use area directly. Check the restaurant value of 48 L/(m2 day) before applying it to an entire building. The ward assumes 0.1 beds/m2 of modeled area, adjustable with `beds_per_m2`. Use `clinic` explicitly for outpatient care.
* These are representative examples. Validate local lighting power, actual hotel occupancy, restaurant kitchen loads, ward bed count and academic calendars before calibration.

## How to read the mapping

[ISO 18523-1:2016](https://www.iso.org/obp/ui/#iso:std:iso:18523:-1:ed-1:v1:en), Table 9 and clauses 6.2–6.3, identifies principal functions and asks users to check compatibility when simplifying spaces. Annex C identifies spaces. Annex D gives example daily profiles. The letters below point to Annex B example calendars. Page numbers are printed ISO pages in BS ISO 18523-1:2016.

Selections beyond the eight installed profiles remain proposals. The annexes are informative. A calendar letter alone does not determine opening hours. For example, both a continuously occupied ward and a daytime consultation room use A. Apply each space's own daily patterns and adapt holidays and closures to the project location. Annex D.1 describes 2011–2012 source data and cautions that the lighting assumptions predate widespread LED use.

## Current workbook labels

The first column covers every non-residential sheet in [Schedules_total.xlsx](../examples/district/inputs/Schedules_total.xlsx). The [Padua variant](../examples/district/variants/padua/Schedules_Padova_QGIS_Output.xlsx) uses title case and calls general retail `Commerce`. Keep legacy labels working. Do not silently reinterpret ambiguous records or overwrite a supplied profile.

| Existing use | Representative space | ISO code | Calendar | Annex D page | Application |
|---|---|---|---|---:|---|
| services | General office | Of-1 | A | 36 | Use for office-like services and administration. Identify customer-facing services separately where known. |
| school | Primary or lower-secondary classroom | Ed-1 | B | 115 | Default for general schools. Check the school lunch assumption before assigning DHW. |
| university | Lecture room | Ed-5 | C | 119 | Teaching buildings. Research laboratories need a separate use. |
| shop | Small retail sales floor | Sh-2 | A | 103 | Suitable for street retail and the Padua Commerce label when scale is unknown. |
| supermarket_from_lit | Grocery sales floor | Sh-3 | A | 104 | Compare with the existing literature profile. Account separately for refrigeration and heat rejection. |
| food | Restaurant dining area | Rs-1 | A | 137 | Use for food service. Check kitchen exhaust, cooking and hot water separately. Food retail belongs under shop or supermarket. |
| medical | Inpatient ward for the existing continuous profile | Hp-1 | A | 78 | Preserve the 24-hour interpretation only for inpatient care. Use Hp-8 for clinics. Require clarification for unknown facilities. |
| cultural | Museum exhibition space | Ms-1 | E | 156 | Provisional for galleries and museums only. Select an explicit use for libraries and performance venues. |
| worship | Main assembly space | Re-1 | F | 198 | Adapt to service days, event hours and intermittent heating. |
| industrial | Production area | — | — | — | No general manufacturing match. Keep explicit shift, process, ventilation and equipment inputs. |

## Additional uses and alternatives

Only the names in the first table are enabled as ISO presets. Separate names allow users to specify the actual function without adding a zone for every room.

| Proposed use | Space or source | ISO code | Calendar | Annex D page | Qualification |
|---|---|---|---|---:|---|
| office, public_services | Administrative office | Of-1 | A | 36 | Only for administrative functions. |
| office_high_load | Equipment-intensive office | Of-2 | A | 37 | Use where high equipment intensity is known. |
| hotel | Guest accommodation | Ht-1 | A | 51 | Adjust for occupied rooms. Treat independently operated restaurants and event halls as separate uses. |
| hospital | Inpatient ward | Hp-1 | A | 78 | Ward-dominated buildings. Specialist departments need their own data. |
| clinic | Outpatient consultation | Hp-8 | A | 85 | Prefer over ward for daytime healthcare. |
| high_school | Upper-secondary classroom | Ed-2 | B | 116 | School calendar, with different hot water assumptions from Ed-1. |
| university_lab | Teaching laboratory | Ed-10 | A | 124 | Verify extraction and process loads. |
| large_retail | Large sales floor | Sh-1 | A | 102 | Use explicit store type when available. |
| supermarket | Grocery sales floor | Sh-3 | A | 104 | Preserve the distinction from the existing literature profile. |
| cafeteria | Cafeteria seating | Rs-2 | A | 138 | Distinguish from a school canteen. |
| cafe | Coffee shop seating | Rs-3 | A | 139 | Use for cafés with limited food preparation. |
| bar | Bar service area | Rs-4 | A | 140 | Check evening operation. |
| library | Reading area | Lb-1 | E | 152 | Use for public reading spaces. |
| museum | Exhibition area | Ms-1 | E | 156 | Conservation HVAC needs separate controls. |
| gym | Fitness club exercise room | Sa-1 | E | 160 | Check shower use. |
| sports_hall | Recreational gymnasium | Sa-10 | D | 169 | Adapt event and spectator loads. |
| theatre | Theatre audience area | Th-1 | F | 188 | Check stage lighting separately. |
| cinema | Cinema audience area | Th-7 | A | 194 | Keep separate from theatre. |
| warehouse_unconditioned | Storage space | Fc-1 | A | 206 | The example has no space conditioning. Do not apply to a heated warehouse or factory. |
| parking_indoor | Enclosed garage attached to offices | Of-13 | A | 47 | Unconditioned example. Use the appropriate host building for attached parking. |

No dedicated nursery, elderly-care or heated warehouse profile was identified in Annex C. Ed-1 and Hp-1 can inform nursery and residential-care timing respectively, subject to local data. Do not copy their occupant densities, DHW or ventilation unchanged. A heated warehouse needs an explicit conditioning schedule. For a restaurant, Rs-12 (p. 148) describes an unconditioned kitchen example and does not by itself supply a cooking process load.

## Rules for one zone per use

1. Use the dominant space for timing. For a mixed building, select each use independently. Do not apply the ground-floor restaurant schedule to offices upstairs.
2. Keep occupancy, lighting, equipment, ventilation, HVAC availability and DHW as distinct channels. Convert ratios to absolute intensities exactly once. Total and sensible occupant gains must not be added together.
3. For support rooms within a use, sum each hour's power over rooms and divide by the conditioned use area. Apply the same conservation check to airflow and water volume using their own units. Do not average thermostat setpoints. Where occupied periods or control requirements conflict, flag the approximation.
4. Distinguish conditioned outdoor air from exhaust in unconditioned spaces. Convert ventilation in m³/(h·m²) to m³/(s·m²) by dividing by 3,600. Convert daily litres per person using the applicable population and a normalized draw profile before supplying L/(m²·h).
5. Preserve separate school and university closures. Keep local holidays in the workbook and term breaks in the JSON file.
6. Validate the first release against area-weighted annual gains, water volumes, occupied hours and weekend operation. Test the existing services, school, university and shop labels for distinct behavior. Compare restaurant and medical DHW against local data before replacing defaults.
