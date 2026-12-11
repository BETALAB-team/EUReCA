"""Verify that each sampled draw contributes volume to its assigned slot."""

import math
from types import SimpleNamespace

import numpy as np
import pytest

from eureca.building.occupant import domestic_hot_water as dhw


@pytest.fixture(params=[1, 2, 4], ids=["hourly", "half-hourly", "quarter-hourly"])
def grid(request, monkeypatch):
    steps = request.param
    config = SimpleNamespace(
        time_step=3600 // steps,
        number_of_time_steps_year=8760 * steps - (steps - 1),
    )
    monkeypatch.setattr(dhw, "CONFIG", config)
    return steps, config


def _force_draws(monkeypatch, slots, liters):
    category = {
        "percentage_to_total_consumption": 1.0,
        "average_time": 5.0,
        "mean": 16.0,
        "std": 2.0,
        "volume_pdf": "normal",
        "temporal_distribution": np.full(24, 1 / 24),
    }
    monkeypatch.setitem(dhw.domestic_hot_water_prop, "DHWcalc_uses", {"fixture": category})

    def event_slots(count, distribution, days):
        assert count == len(slots) and days == 365
        return np.tile(slots, (days, 1))

    def event_volumes(mean, std, size):
        assert tuple(size) == (365, len(liters))
        return np.tile(liters, (size[0], 1))

    monkeypatch.setattr(dhw, "_event_distribution", event_slots)
    monkeypatch.setattr(np.random, "normal", event_volumes)


def _daily_volume(steps, draws):
    expected = np.zeros(24 * steps)
    for five_minute_slot, liters in draws:
        expected[five_minute_slot // (12 // steps)] += liters
    return np.tile(expected, 365)


def test_same_slot_draws_are_additive_in_either_order(grid, monkeypatch):
    steps, _ = grid
    # 50 L/day allocated in the raw ratio (4 + 5):6 gives 30 L and 20 L.
    expected = _daily_volume(steps, [(84, 30), (90, 20)])
    _force_draws(monkeypatch, [84, 84, 90], [4, 5, 6])
    direct = dhw.dhw_calc_calculation(0.050, 1)
    _force_draws(monkeypatch, [84, 84, 90], [5, 4, 6])
    reversed_pair = dhw.dhw_calc_calculation(0.050, 1)
    np.testing.assert_array_equal(direct, expected)
    np.testing.assert_array_equal(reversed_pair, direct)


def test_distinct_draw_slots_keep_the_exact_volume_split(grid, monkeypatch):
    steps, _ = grid
    _force_draws(monkeypatch, [84, 85, 90], [5, 5, 10])
    # The distinct five-minute slots can share a coarser output bin.
    expected = _daily_volume(steps, [(84, 12.5), (85, 12.5), (90, 25)])
    np.testing.assert_array_equal(dhw.dhw_calc_calculation(0.050, 1), expected)


def test_collision_heat_balance_and_retained_tail(grid, monkeypatch):
    steps, config = grid
    _force_draws(monkeypatch, [84, 84, 287], [4, 5, 6])
    liters = dhw.dhw_calc_calculation(0.050, 1)
    expected_full = _daily_volume(steps, [(84, 30), (287, 20)])
    np.testing.assert_array_equal(liters, expected_full)
    assert math.fsum(liters) == 365 * 50

    weather = SimpleNamespace(general_data={"average_out_air_db_temperature": 10.0})
    source = dhw.DomesticHotWater("small dwelling", "DHW calc")
    flow, power = source.get_dhw_yearly_mass_flow_rate(30.0, 1, weather)
    retained_liters = 365 * 50 - (20 if steps > 1 else 0)
    assert math.fsum(flow) * config.time_step * 1000 == pytest.approx(retained_liters)
    assert math.fsum(power) * config.time_step / 3_600_000 == pytest.approx(
        retained_liters * 4.182 * (45 - 10) / 3600
    )
