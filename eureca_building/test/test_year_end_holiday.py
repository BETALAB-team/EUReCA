"""Verify holiday profiles on the retained annual schedule grid."""

from types import SimpleNamespace

import numpy as np
import pytest

from eureca.building import schedule


@pytest.mark.parametrize("steps_per_hour", [1, 2, 4])
@pytest.mark.parametrize("starting_day", [0, 6])
def test_final_day_holiday_preserves_other_slots(monkeypatch, steps_per_hour, starting_day):
    day_slots = 24 * steps_per_hour
    annual_slots = 365 * day_slots - (steps_per_hour - 1)
    monkeypatch.setattr(
        schedule, "CONFIG",
        SimpleNamespace(ts_per_hour=steps_per_hour, number_of_time_steps_year=annual_slots),
    )
    holiday = np.arange(day_slots) + 10
    holidays = (1, 2, 364)
    actual = schedule.Schedule.from_daily_schedule(
        "holiday", "mass_flow_rate",
        np.full(day_slots, 1), np.full(day_slots, 2), np.full(day_slots, 3), holiday,
        starting_day=starting_day, holidays=holidays,
    )
    expected = []
    for slot in range(annual_slots):
        day, day_slot = divmod(slot, day_slots)
        weekday = (starting_day + day) % 7
        expected.append(holiday[day_slot] if day in holidays else max(1, weekday - 3))

    np.testing.assert_array_equal(actual.schedule, expected)


@pytest.mark.parametrize("steps_per_hour", [2, 4])
def test_final_day_still_accepts_an_already_clipped_profile(monkeypatch, steps_per_hour):
    day_slots = 24 * steps_per_hour
    omitted = steps_per_hour - 1
    monkeypatch.setattr(
        schedule, "CONFIG",
        SimpleNamespace(ts_per_hour=steps_per_hour, number_of_time_steps_year=365 * day_slots - omitted),
    )
    regular_day = np.zeros(day_slots)
    holiday = np.arange(day_slots - omitted)
    actual = schedule.Schedule.from_daily_schedule(
        "clipped holiday", "mass_flow_rate", regular_day, regular_day, regular_day,
        holiday, holidays=(364,),
    )
    np.testing.assert_array_equal(actual.schedule[-len(holiday):], holiday)

    # A short holiday profile on an ordinary day still has a length mismatch.
    with pytest.raises(ValueError, match="broadcast"):
        schedule.Schedule.from_daily_schedule(
            "short ordinary holiday", "mass_flow_rate", regular_day, regular_day, regular_day,
            holiday, holidays=(1,),
        )
