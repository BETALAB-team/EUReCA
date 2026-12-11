"""Verify that tank sizing initializes the stored energy and percentage consistently."""

from types import SimpleNamespace

import numpy as np
import pytest

from eureca.building.system import systems


@pytest.fixture(params=[1, 2, 4], ids=["hourly", "half-hourly", "quarter-hourly"])
def sized_tank(request, monkeypatch):
    steps = request.param
    config = SimpleNamespace(ts_per_hour=steps, time_step=3600 // steps)
    monkeypatch.setattr(systems, "CONFIG", config)
    tank = SimpleNamespace()
    weather = SimpleNamespace(general_data={"average_out_air_db_temperature": 10.0})
    flow = np.full(8760 * steps - (steps - 1), 0.00005)
    systems.System.set_dhw_design_capacity_tank(tank, flow, weather)
    return tank, steps


def test_half_full_initial_charge_and_first_loss(sized_tank):
    tank, steps = sized_tank
    design_wh = 0.3 * 1000 * 4182 * 15 / 3600
    starting_wh = design_wh / 2
    assert tank.dhw_tank_design_charge == pytest.approx(design_wh)
    assert tank.dhw_tank_current_charge == pytest.approx(starting_wh)
    assert tank.dhw_tank_current_charge_perc == pytest.approx(50)

    systems.System.dhw_tank_solver(tank, 0.0, None, 0)
    expected_loss = starting_wh * 0.02 / steps
    assert tank.storage_tank_loss == pytest.approx(expected_loss)
    assert tank.dhw_tank_current_charge == pytest.approx(starting_wh - expected_loss)
    assert tank.dhw_capacity_to_tank == 0


def test_existing_one_percent_loss_floor(sized_tank):
    tank, steps = sized_tank
    design_wh = tank.dhw_tank_design_charge
    tank.dhw_tank_current_charge = design_wh * 0.005
    tank.dhw_tank_current_charge_perc = 0.5

    systems.System.dhw_tank_solver(tank, 0.0, None, 0)
    assert tank.storage_tank_loss == pytest.approx(design_wh * 0.01 * 0.02 / steps)


def test_idle_tank_carries_consistent_state_from_warmup_into_reporting(sized_tank):
    tank, steps = sized_tank
    starting_wh = 2613.75
    warmup_slots = 50 * (48 * steps) // 365
    retain_per_step = 1 - 0.02 / steps
    for t in range(365 - warmup_slots, 365):
        systems.System.dhw_tank_solver(tank, 0.0, None, t)
        assert tank.dhw_capacity_to_tank == 0
    entry_wh = starting_wh * retain_per_step ** warmup_slots
    assert tank.dhw_tank_current_charge == pytest.approx(entry_wh)

    systems.System.dhw_tank_solver(tank, 0.0, None, 365)
    assert tank.storage_tank_loss == pytest.approx(entry_wh * 0.02 / steps)
    assert tank.dhw_tank_current_charge == pytest.approx(entry_wh * retain_per_step)


def test_first_loss_can_trigger_the_existing_minimum_charge_rule(sized_tank):
    tank, steps = sized_tank
    starting_wh, minimum_wh, design_wh = 2613.75, 1742.5, 5227.5
    loss_at_half_charge = starting_wh * 0.02 / steps
    loss_at_floor = design_wh * 0.01 * 0.02 / steps
    # The draw puts the provisional energy on opposite sides of the minimum
    # depending on which loss applies. Only the half-full state is consistent.
    requested_wh = starting_wh - minimum_wh - (loss_at_half_charge + loss_at_floor) / 2
    provisional_wh = starting_wh - requested_wh - loss_at_half_charge
    expected_charge = min(design_wh - provisional_wh, tank.dhw_design_load / steps)

    systems.System.dhw_tank_solver(tank, requested_wh * steps, None, 0)
    assert tank.charging_mode == 1
    assert tank.storage_tank_loss == pytest.approx(loss_at_half_charge)
    assert tank.dhw_capacity_to_tank == pytest.approx(expected_charge)
    assert tank.dhw_tank_current_charge == pytest.approx(provisional_wh + expected_charge)
