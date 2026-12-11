"""Verify deterministic DHW volume and heat allocation on the retained grid."""

import math
from types import SimpleNamespace

import pytest

from eureca.building.occupant import domestic_hot_water as dhw


@pytest.mark.parametrize("steps_per_hour", [1, 2, 4])
@pytest.mark.parametrize(
    "method, occupants, liters_per_day",
    [("UNI-TS 11300-2", None, 100), ("Number of occupants", 2, 80),
     ("Number of occupants", 0, 0)],
)
def test_deterministic_dhw_volume_and_heat_balance(
    monkeypatch, steps_per_hour, method, occupants, liters_per_day
):
    seconds = 3600 // steps_per_hour
    slots_per_day = 24 * steps_per_hour
    omitted_slots = steps_per_hour - 1
    annual_slots = 365 * slots_per_day - omitted_slots
    monkeypatch.setattr(
        dhw, "CONFIG",
        SimpleNamespace(
            time_step=seconds,
            number_of_time_steps_year=annual_slots,
            start_time_step=slots_per_day,
            final_time_step=2 * slots_per_day,
        ),
    )
    weather = SimpleNamespace(general_data={"average_out_air_db_temperature": 10.0})
    generator = dhw.DomesticHotWater("volume balance", method, n_of_occupants=occupants)
    flow, power = generator.get_dhw_yearly_mass_flow_rate(60.0, 2, weather)

    # Each complete day has 24 hourly weight-hours. The last hour's weight
    # is 0.498, and only its first slot is retained at subhourly resolutions.
    daily_weight = 24 * steps_per_hour
    retained_weight = 365 * daily_weight - omitted_slots * 0.498
    annual_volume = 365 * liters_per_day / 1000
    joules_per_m3 = 1000 * 4182 * (45 - 10)

    assert len(flow) == len(power) == annual_slots
    assert math.fsum(flow) * seconds == pytest.approx(annual_volume, rel=1e-14)
    assert math.fsum(power) * seconds == pytest.approx(annual_volume * joules_per_m3, rel=1e-14)

    for window, weight in (
        (slice(slots_per_day, 2 * slots_per_day), daily_weight),
        (slice(-1, None), 0.498),
    ):
        expected_volume = annual_volume * weight / retained_weight
        assert math.fsum(flow[window]) * seconds == pytest.approx(expected_volume, rel=1e-14)
        assert math.fsum(power[window]) * seconds == pytest.approx(
            expected_volume * joules_per_m3, rel=1e-14
        )
