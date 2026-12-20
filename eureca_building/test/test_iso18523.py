"""Regression checks for the district's representative non-residential uses."""
import json
from pathlib import Path
import shutil

import numpy as np
import pytest

from eureca.city import end_uses, iso18523
from eureca.building import schedule


ROOT = Path(__file__).resolve().parents[2]
BOOK = ROOT / "examples/district/inputs/Schedules_total.xlsx"
SETTINGS = json.loads(BOOK.with_suffix(".iso18523.json").read_text())


@pytest.mark.parametrize("name, hours, water", [
    ("office", [14, 0, 0], [0.38, 0, 0]),
    ("school", [8, 0, 0], [3.5, 0, 0]),
    ("university", [10, 0, 0], [1.33, 0, 0]),
    ("retail", [13]*3, [0.76]*3),
    ("restaurant", [13]*3, [48]*3),
    ("hotel", [15]*3, [8.25, 13.2, 6.6]),
    ("hospital", [24]*3, [25.578]*3),
    ("clinic", [10, 8, 0], [3.3, 1.65, 0]),
])
def test_day_types(name, hours, water):
    daily = iso18523.daily_profiles(name, SETTINGS)
    assert daily.shape[0] == 72
    active = daily["HeatSP"].to_numpy() == 22
    np.testing.assert_array_equal(active, daily["CoolSP"] == 26)
    np.testing.assert_array_equal(active, daily["Ventilation FlowRate"] > 0)
    np.testing.assert_array_equal(active.reshape(3, 24).sum(axis=1), hours)
    flow = daily["Domestic Hot Water FlowRate"].to_numpy()
    np.testing.assert_allclose(flow.reshape(3, 24).sum(axis=1), water)


@pytest.mark.parametrize("steps", [1, 4])
def test_year(monkeypatch, steps):
    slots = 8759 * steps + 1
    for module in (schedule, end_uses):
        monkeypatch.setattr(module.CONFIG, "simulation_reference_year", 2023)
        monkeypatch.setattr(module.CONFIG, "ts_per_hour", steps)
        monkeypatch.setattr(module.CONFIG, "number_of_time_steps_year", slots)
    uses = end_uses.load_schedules(BOOK)
    for alias, name in SETTINGS["aliases"].items():
        assert uses[alias] is uses[name]
    for name in SETTINGS["profiles"]:
        use = uses[name]
        flow = use.air_handling_unit_system["ventilation_flow_rate"].schedule.schedule
        assert flow.size == slots
        assert np.isfinite(flow).all()
        assert np.all(use.air_handling_unit_system["ahu_availability"].schedule[flow == 0] == 0)
    office = uses["office"]
    # Sunday Jan 1 followed by two project holidays. First working day Jan 4.
    start = 72 * steps
    people = office.heat_gains["people"].schedule.schedule
    assert not people[:start + 8 * steps].any()
    assert people[start + 12 * steps] == pytest.approx(11.9 * 0.6)
    assert people.sum() / steps == pytest.approx(258 * 10.6 * 11.9)
    assert office.heat_gains["appliances"].schedule.schedule[0] == 3
    vent = office.air_handling_unit_system["ventilation_flow_rate"].schedule.schedule
    assert vent[start + 7 * steps] == pytest.approx(5 / 3600)
    # Monday, March 6 falls within the university break only.
    march = (64 * 24 + 10) * steps
    assert uses["school"].heat_gains["people"].schedule.schedule[march] == pytest.approx(41.65)
    assert uses["university"].heat_gains["people"].schedule.schedule[march] == 0
    dhw = uses["restaurant"].domestic_hot_water["domestic_hot_water"]
    assert dhw.schedule.schedule.sum() / steps == pytest.approx(365 * 48)


def test_workbook_compatibility(tmp_path):
    assert SETTINGS == json.loads((ROOT / "eureca_ubem/Input/Schedules_total.iso18523.json").read_text())
    original = end_uses.load_schedules(shutil.copy(BOOK, tmp_path))
    # Verify the non-residential presets independently of the household opt-in.
    shutil.copy(BOOK.with_suffix(".iso18523.json"), tmp_path)
    installed = end_uses.load_schedules(tmp_path / BOOK.name)
    assert "office" not in original
    assert not np.array_equal(original["services"].heat_gains["people"].schedule.schedule,
                              installed["services"].heat_gains["people"].schedule.schedule)
    before, after = original["residential"], installed["residential"]
    assert before.scalar_data == after.scalar_data
    for group in ("heat_gains", "infiltration", "domestic_hot_water", "air_handling_unit_system"):
        for key, value in getattr(before, group).items():
            if hasattr(value, "schedule"):
                other = getattr(after, group)[key]
                np.testing.assert_array_equal(getattr(value.schedule, "schedule", value.schedule),
                                              getattr(other.schedule, "schedule", other.schedule))
    for key in ("temperature_setpoint", "humidity_setpoint"):
        for band in ("schedule_lower", "schedule_upper"):
            np.testing.assert_array_equal(getattr(before.zone_system[key], band).schedule,
                                          getattr(after.zone_system[key], band).schedule)
