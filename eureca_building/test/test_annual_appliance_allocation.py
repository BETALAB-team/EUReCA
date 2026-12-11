"""Verify the district appliance allocation before downstream HVAC setup."""

import math
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from eureca.building import schedule
from eureca.building.occupant.internal_load import ElectricLoad
from eureca.city import city


class _AllocationComplete(Exception):
    """Stop the fixture after the real district allocation assigns the load."""


def _allocate(monkeypatch, steps, profile, target_kwh):
    annual_slots = 8760 * steps - (steps - 1)
    config = SimpleNamespace(ts_per_hour=steps, number_of_time_steps_year=annual_slots)
    monkeypatch.setattr(city, "CONFIG", config)
    monkeypatch.setattr(schedule, "CONFIG", config)
    profile_schedule = schedule.Schedule("appliances", "dimensionless", profile)
    appliance = ElectricLoad("appliances", 1.0, "W/m2", profile_schedule)
    archetype = SimpleNamespace(
        scalar_data={"Appliances calculation": "Italian Residential Building Stock"},
        heat_gains={"appliances": appliance, "people": None},
    )

    assigned = []

    def finish_allocation():
        raise _AllocationComplete

    zone = SimpleNamespace(
        number_of_units=3,
        add_internal_load=lambda *loads: assigned.extend(loads),
        extract_convective_radiative_latent_electric_load=finish_allocation,
    )
    district = city.City.__new__(city.City)
    district.buildings_info = {"fixture": {"End Use": "residential"}}
    district.buildings_objects = {"fixture": SimpleNamespace(_thermal_zones_list=[zone])}
    district.end_uses_dict = {"residential": archetype}

    def sample(count, region):
        assert count == 1
        assert region == "Campania"
        return pd.DataFrame({"Tot": [target_kwh]})

    monkeypatch.setattr(city, "get_italian_random_el_loads", sample)
    try:
        district.loads_calculation(region="Campania")
    except _AllocationComplete:
        assert assigned[0] is not appliance
        assert appliance.unit == "W/m2"
        return assigned[0].get_electric_load()
    pytest.fail("District did not assign the appliance load")


@pytest.mark.parametrize("steps", [1, 2, 4])
def test_positive_annual_target_conserves_energy(monkeypatch, steps):
    target_kwh = 1234.5
    day = np.repeat([1.0, 0.5], 12 * steps)
    retained = 8760 * steps - (steps - 1)
    profile = np.tile(day, 365)[:retained]
    power = _allocate(monkeypatch, steps, profile, target_kwh)

    # Each complete day supplies 18 weighted hours. The omitted slots had
    # weight 0.5 and duration 1/steps hour.
    weighted_hours = 365 * 18 - 0.5 * (steps - 1) / steps
    annual_kwh = target_kwh * 3
    assert math.fsum(power) / (steps * 1000) == pytest.approx(annual_kwh, rel=1e-14)
    assert math.fsum(power[:len(day)]) / (steps * 1000) == pytest.approx(
        annual_kwh * 18 / weighted_hours, rel=1e-14
    )


@pytest.mark.parametrize("steps", [1, 2, 4])
@pytest.mark.parametrize("weight", [0.0, 1.0])
def test_zero_target_has_exactly_zero_power(monkeypatch, steps, weight):
    profile = np.full(8760 * steps - (steps - 1), weight)
    power = _allocate(monkeypatch, steps, profile, target_kwh=0.0)
    np.testing.assert_array_equal(power, np.zeros_like(profile))


@pytest.mark.parametrize("steps", [1, 2, 4])
def test_positive_target_requires_nonzero_weight(monkeypatch, steps):
    profile = np.zeros(8760 * steps - (steps - 1))
    with pytest.raises(ValueError, match="Building fixture.*positive annual appliance target.*zero energy weight"):
        _allocate(monkeypatch, steps, profile, target_kwh=1234.5)
