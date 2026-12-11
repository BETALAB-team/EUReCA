"""Verify the timestep energy handoff between a DHW tank and equipment."""

import math
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from eureca.building.system import systems


@pytest.fixture(params=[1, 2, 4], ids=["hourly", "half-hourly", "quarter-hourly"])
def steps(request, monkeypatch):
    count = request.param
    monkeypatch.setattr(
        systems, "CONFIG", SimpleNamespace(ts_per_hour=count, time_step=3600 // count)
    )
    return count


def _set_tank(obj, steps, initial=1000.0, minimum=1000.0, solar_w=0.0, loss_rate=0.0):
    obj.dhw_tank_current_charge = initial
    obj.dhw_tank_current_charge_perc = 100 * initial / 4000
    obj.dhw_tank_minimum_charge = minimum
    obj.dhw_tank_maximum_charge = 6000.0
    obj.dhw_tank_design_charge = 4000.0
    obj.dhw_design_load = 2000.0
    obj.losses_discharging_rate = loss_rate
    obj.solar_gain = pd.Series(np.full(steps, solar_w))


@pytest.mark.parametrize(
    "initial, minimum, solar, demand, rate, final_oracle",
    [
        (2000.0, 0.0, 0.0, 0.0, 0.02, None),
        (6000.0, 1000.0, 1200.0, 300.0, 0.0, 6000.0),
        (1000.0, 1000.0, 0.0, 6000.0, 0.0, -3000.0),
    ],
)
def test_storage_boundary_balance(steps, initial, minimum, solar, demand, rate, final_oracle):
    tank = SimpleNamespace()
    _set_tank(tank, steps, initial, minimum, solar, rate)
    balance = initial
    for t in range(steps):
        losses = max(40, balance) * rate / steps
        balance += (solar - demand) / steps - losses
        charge = min(4000 - balance, 2000 / steps) if balance < minimum else 0
        spill = max(0, balance + charge - 6000)
        balance += charge - spill
        systems.System.dhw_tank_solver(tank, demand, None, t)
        assert tank.storage_tank_loss == pytest.approx(losses)
        assert tank.dhw_capacity_to_tank == pytest.approx(charge)
        assert tank.tank_discharge == pytest.approx(spill)
        assert tank.dhw_tank_current_charge == pytest.approx(balance)

    if final_oracle is None:
        final_oracle = initial * (1 - rate / steps) ** steps
    assert tank.dhw_tank_current_charge == pytest.approx(final_oracle)


def _dispatch_case(kind, carrier):
    if kind == "EN15316":
        obj = systems.Heating_EN15316.__new__(systems.Heating_EN15316)
        obj.generation_type = carrier
        obj.total_efficiency = 0.8
        obj.generation_auxiliary_electric_load = 0
        return obj, 0.8, 0.8
    if kind == "Staffell":
        obj = systems.HP_Staffell.__new__(systems.HP_Staffell)
        obj.generation_type = "A-W HP Staffel"
        obj.total_efficiency = 0.8
        obj.COP_fun = lambda temperature: 2.0
        return obj, 1.6, 1.6
    if kind == "parameters":
        obj = systems.HeatingFromParams.__new__(systems.HeatingFromParams)
        obj.fuel_type = obj.dhw_fuel_type = carrier
        obj.total_efficiency = 0.8
        obj.dhw_total_efficiency = 0.5
        obj.COP, obj.dhw_COP = 2.0, 3.0
        if carrier == "Electric":
            return obj, 1.6, 1.5
        return obj, 0.8, 0.5

    boiler_class = getattr(systems, kind)
    obj = boiler_class.__new__(boiler_class)
    obj.ID = 0
    obj.system_info = {
        "eta_nom [%]": [100], "eta_int [%]": [100],
        "f_cor_Pn [-]": [0], "f_cor_Pint [-]": [0],
        "T_gn_w [°C]": [40], "T_gn_Pint [°C]": [40],
    }
    obj.theta_gn_test_Pn = obj.theta_gn_test_Pint = 40
    obj.theta_a_gn = obj.theta_a_test = 10
    obj.phi_gn_I_P0 = 0
    obj.design_power, obj.Pint, obj.FC_Pint = 10_000, 5000, 0.5
    obj.W_aux_P0 = obj.W_aux_Pint = obj.W_aux_Pn = 0
    obj.PCI_natural_gas = 9970
    return obj, 1.0, 1.0


@pytest.mark.parametrize(
    "kind, carrier, consumption_attr, to_wh",
    [
        ("CondensingBoiler", "Gas", "gas_consumption", 9970),
        ("TraditionalBoiler", "Gas", "gas_consumption", 9970),
        ("EN15316", "Gas", "gas_consumption", 9970),
        ("EN15316", "District Heating", "DH_consumption", 1),
        ("EN15316", "Electric Heater", "electric_consumption", 1),
        ("Staffell", "Electric", "electric_consumption", 1),
        ("parameters", "Natural Gas", "gas_consumption", 9970),
        ("parameters", "Electric", "electric_consumption", 1),
        ("parameters", "DH", "DH_consumption", 1),
    ],
)
@pytest.mark.parametrize("dhw_power", [0.0, 2000.0], ids=["zero-charge", "charging"])
def test_dispatch_uses_storage_charge_once(steps, kind, carrier, consumption_attr, to_wh, dhw_power):
    equipment, space_ratio, dhw_ratio = _dispatch_case(kind, carrier)
    _set_tank(equipment, steps)
    weather = SimpleNamespace(
        hourly_data={"out_air_db_temperature": np.full(steps, 10.0)},
        general_data={"average_out_air_db_temperature": 10.0},
    )
    used_wh = []
    for t in range(steps):
        equipment.solve_system(600.0, dhw_power, weather, t, 20.0, 0.5)
        assert equipment.dhw_capacity_to_tank == pytest.approx(dhw_power / steps)
        assert equipment.dhw_tank_current_charge == pytest.approx(1000)
        used_wh.append(getattr(equipment, consumption_attr) * to_wh)

    expected_wh = 600 / space_ratio + dhw_power / dhw_ratio
    assert math.fsum(used_wh) == pytest.approx(expected_wh, rel=1e-14)
    if dhw_power == 0:
        np.testing.assert_array_equal(used_wh, np.full(steps, expected_wh / steps))
