"""Regression tests for the workbook calendar on the 365-day simulation grid."""
from datetime import date, timedelta
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from eureca.building import schedule
from eureca.city import end_uses


INPUTS = Path(__file__).resolve().parents[2] / "examples/district/inputs"


@pytest.mark.parametrize("year, steps", [(2023, 1), (2025, 2), (2018, 4)])
def test_workbook_calendar(monkeypatch, year, steps):
    # Use distinct daily profiles, independent of the bundled archetype values.
    sheets = pd.read_excel(INPUTS / "Schedules_total.xlsx",
                           sheet_name=["GeneralData", "services"], index_col=0)
    sheets["GeneralData"].iloc[0, -1] = "3, 364"
    sheet = sheets["services"]
    for column in ("Occupancy (Total)", "Appliances", "Lighting", "Infiltration FlowRate",
                   "Ventilation FlowRate", "Domestic Hot Water FlowRate"):
        sheet.loc[:, column] = [sheet[column].iloc[0], *np.repeat([1, 2, 3], 24)]
    monkeypatch.setattr(end_uses.pd, "read_excel", lambda *a, **kw: sheets)
    slots = 8760 * steps - steps + 1
    for module in (schedule, end_uses):
        monkeypatch.setattr(module.CONFIG, "simulation_reference_year", year)
        monkeypatch.setattr(module.CONFIG, "ts_per_hour", steps)
        monkeypatch.setattr(module.CONFIG, "number_of_time_steps_year", slots)
    use = end_uses.load_schedules("test.xlsx")["services"]
    days = [(date(year, 1, 1) + timedelta(days=i)).weekday() for i in range(365)]
    expected = np.repeat([3 if i in (3, 364) else (1, 1, 1, 1, 1, 2, 3)[day]
                          for i, day in enumerate(days)], 24 * steps)[:slots]
    for load in [*use.heat_gains.values(), use.infiltration["infiltration"],
                 use.air_handling_unit_system["ventilation_flow_rate"],
                 use.domestic_hot_water["domestic_hot_water"]]:
        np.testing.assert_array_equal(load.schedule.schedule, expected)


@pytest.mark.parametrize("cell, expected", [
    (np.nan, []), ("", []), (0, [0]), (14.0, [14]), ("0, 5, 364", [0, 5, 364]),
])
def test_excel_holiday_formats(cell, expected):
    assert end_uses._holiday_indices(cell) == expected


@pytest.mark.parametrize("cell", [-1, 365, 3.5, "1, Monday"])
def test_invalid_holidays(cell):
    with pytest.raises(ValueError, match="holiday"):
        end_uses._holiday_indices(cell)
