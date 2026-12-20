"""Residential templates are per dwelling. Zone totals scale exactly once."""
import json
from pathlib import Path
import shutil

import numpy as np
import pytest

from eureca.building import schedule
from eureca.city import end_uses, residential


ROOT = Path(__file__).resolve().parents[2]
BOOK = ROOT / "examples/district/inputs/Schedules_total.xlsx"
SETTINGS = json.loads(BOOK.with_suffix(".residential.json").read_text())


@pytest.mark.parametrize("steps", [1, 4])
def test_household_calendar_and_energy(monkeypatch, steps):
    slots = 8759 * steps + 1
    for module in (schedule, end_uses, residential):
        monkeypatch.setattr(module.CONFIG, "simulation_reference_year", 2023)
        monkeypatch.setattr(module.CONFIG, "ts_per_hour", steps)
        monkeypatch.setattr(module.CONFIG, "number_of_time_steps_year", slots)
    elevation = np.zeros(slots)
    elevation[10 * steps:11 * steps] = 30
    use = end_uses.load_schedules(BOOK, solar_elevation=elevation)["residential"]
    app, people, lighting = use.zone_gains(3)
    for gain in (app, people, lighting):
        assert gain.unit == "W"
        assert gain.nominal_value == 3
        assert np.all(gain.schedule.schedule >= 0)
    # 2023 starts on Sunday. Monday and Tuesday are project holidays.
    p = people.schedule.schedule[::steps]
    assert p[10] == p[34] == p[58] > p[82]
    assert p[6 * 24 + 10] != p[10]
    assert p[2] == pytest.approx(2.2 * (0.93 * 75 + 0.04 * 120))
    assert lighting.schedule.schedule[10 * steps] == pytest.approx(lighting.schedule.schedule[34 * steps] / 10)
    assert app.schedule.schedule[20 * steps] > app.schedule.schedule[2 * steps] > 0
    for gain, expected in ((app, 1723.64), (lighting, 397.87)):
        for area in (100, 400):
            assert gain.get_electric_load(area).sum() / (1000 * steps) == pytest.approx(3 * expected, abs=0.02)
    assert all(g.nominal_value == 1 for g in use.zone_gains(1))
    assert all(g.nominal_value == 1 for g in use.heat_gains.values())


def test_opt_in_changes_only_household_gains(tmp_path):
    assert SETTINGS == json.loads((ROOT / "eureca_ubem/Input/Schedules_total.residential.json").read_text())
    path = shutil.copy(BOOK, tmp_path)
    shutil.copy(BOOK.with_suffix(".iso18523.json"), tmp_path)
    old = end_uses.load_schedules(path)
    new = end_uses.load_schedules(BOOK)
    assert new.keys() == old.keys()
    for name, use in new.items():
        assert use.gains_per_dwelling == (name == "residential")
        assert old[name].scalar_data == use.scalar_data
        for key, gain in use.heat_gains.items():
            same = np.array_equal(old[name].heat_gains[key].schedule.schedule, gain.schedule.schedule)
            assert same == (name != "residential")
    for group in ("infiltration", "domestic_hot_water", "air_handling_unit_system"):
        for key, load in getattr(old["residential"], group).items():
            if hasattr(load, "schedule"):
                other = getattr(new["residential"], group)[key]
                np.testing.assert_array_equal(getattr(load.schedule, "schedule", load.schedule),
                                              getattr(other.schedule, "schedule", other.schedule))
    for key in ("temperature_setpoint", "humidity_setpoint"):
        for band in ("schedule_lower", "schedule_upper"):
            np.testing.assert_array_equal(getattr(old["residential"].zone_system[key], band).schedule,
                                          getattr(new["residential"].zone_system[key], band).schedule)
