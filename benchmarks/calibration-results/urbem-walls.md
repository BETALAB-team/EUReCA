# URBEM interior wall mapping

The 132 populated wall pairs in the supplied URBEM Envelopes sheet reuse
the exterior construction ID. Each has a separate symmetric IntWall in
Constructions. The importer keeps the exterior assembly and resolves the
interior only for a repeated ID with the expected archetype-specific
wall_Asim name and exactly one matching wall_Sim of type IntWall.
Explicit references and missing or ambiguous matches retain their input
mapping. The workbook itself is unchanged.

## Annual load sensitivity

The baseline is 104e486, which already includes the ceiling correction.
Reproduce with the [same driver and settings](ceiling-battery.md#reproduction)
at both revisions. Compare the 93 entries under the JSON key "ceilings".
Each represents one 10 m by 10 m four-storey building in Venice with the
same schedules and systems. Totals are annual sensible loads in MWh.

| Model | Load | Before | After | Change | Per-building change range |
| --- | --- | ---: | ---: | ---: | ---: |
| 1C | Heating | 4872.193 | 4872.866 | +0.0138% | -0.0058% to +0.1455% |
| 1C | Cooling | 112.373 | 117.638 | +4.6854% | +3.3639% to +7.1665% |
| 2C | Heating | 4921.034 | 4920.926 | -0.0022% | -0.0063% to -0.0006% |
| 2C | Cooling | 244.037 | 243.562 | -0.1946% | -0.2732% to -0.1392% |

1C heating rose for 86 buildings and fell for seven. Cooling rose for all
93. Both 2C loads fell for all 93. This mapping has little effect on
aggregate heating in this controlled sample. The comparison measures
sensitivity only, without observed consumption.

All reported metrics for the separate five-building Denver example using
the standard Materials workbook were identical before and after in both models.
