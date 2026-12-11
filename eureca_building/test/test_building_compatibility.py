"""Characterize Building orchestration and assembly at c93b27e.

Controlled zone and equipment responses isolate the building layer. These
traces record current behavior and do not independently validate HVAC models.
"""

from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from eureca.building.system import systems
from eureca_building import building, systems as legacy_systems
from eureca_building.thermal_zone import ThermalZone
from eureca_building.weather import WeatherFile


ZONE_METRICS = (
    "TZ Ta [°C]", "TZ To [°C]", "TZ Tmr [°C]", "TZ RH [-]",
    "TZ sensible load [kW]", "TZ latent load [kW]", "TZ AHU pre heater load [kW]",
    "TZ AHU post heater load [kW]", "TZ AHU electric load [kW]",
    "TZ DHW volume flow rate [L/s]", "TZ DHW demand [kW]",
)

BUILDING_METRICS = (
    "DHW tank charging mode [-]", "DHW tank charge [kWh]", "DHW tank charge [-]",
    "DHW tank charging rate [kW]", "Solar Thermal Production [kWh]",
    "Non-Renewable DHW [kWh]", "Heating system gas consumption [Sm3]",
    "Heating system oil consumption [L]", "Heating system gasoline consumption [L]",
    "Heating system coal consumption [kg]", "Heating system wood consumption [kg]",
    "Heating system pellet consumption [kg]", "Heating system LPG consumption [kg]",
    "Heating system DH consumption [kWh]", "Heating system electric consumption [kWh]",
    "Cooling system electric consumption [kWh]", "AHU electric consumption [kWh]",
    "Appliances electric consumption [kWh]", "Electric consumption [kWh]",
    "Primary Energy [kWh]", "Primary Non-Renewable Energy [kWh]", "CO2 Emission [kg CO2]",
)


class RecordingSystem(systems.IdealLoad):
    """Keep the real System interface with deterministic consumption."""

    def __init__(self, *, heating_system_key=None, cooling_system_key=None):
        super().__init__()
        self.key = heating_system_key or cooling_system_key
        self.calls = []
        self.charging_mode = 0.0
        self.dhw_tank_current_charge_perc = 0.0
        self.dhw_tank_current_charge = 0.0
        self.dhw_capacity_to_tank = 0.0

    def solve_system(self, load, *inputs):
        self.calls.append((load, *inputs))
        self.electric_consumption = abs(load)


def scripted_zone(name, zone_calls, *, temperature_increment, humidity, sensible, latent,
                  preheat, postheat, fan, appliances, dhw, water):
    zone = ThermalZone(name, [], net_floor_area=20.0, volume=60.0)
    zone.electric_load = np.array(appliances)
    zone.domestic_hot_water_demand = np.array(dhw)
    zone.domestic_hot_water_volume_flow_rate = np.array(water)
    # This fixture supplies zone outputs instead of running the zone or AHU solver.
    zone._air_handling_unit = SimpleNamespace(preh_deu_Dem=0.0, posth_Dem=0.0)

    def solve(step, weather, model):
        zone_calls.append((name, step, model, weather, zone.Ta0, zone.xm0))
        zone.Ta0 += temperature_increment
        zone.xm0 += 0.001
        zone.zone_air_temperature = zone.Ta0
        zone.zone_operative_temperature = zone.Ta0 - 0.25
        zone.zone_mean_radiant_temperature = zone.Ta0 - 0.5
        zone.zone_air_rel_humidity = humidity
        zone.sensible_zone_load = sensible[step]
        zone.latent_zone_load = latent[step]
        zone.air_handling_unit.preh_deu_Dem = preheat[step]
        zone.air_handling_unit.posth_Dem = postheat[step]
        zone.AHU_electric_consumption = fan[step]

    zone.solve_timestep = solve
    return zone


@pytest.fixture
def configured_building(monkeypatch):
    monkeypatch.setattr(building, "CONFIG", SimpleNamespace(
        ts_per_hour=1, time_step=3600, start_date=pd.Timestamp("2023-01-16 06:00"),
        start_time_step=0, final_time_step=3, number_of_time_steps=3,
    ))
    monkeypatch.setitem(systems.hvac_heating_systems_classes, "test heater", RecordingSystem)
    monkeypatch.setitem(legacy_systems.hvac_cooling_systems_classes, "test cooler", RecordingSystem)
    calls = []
    zones = [
        scripted_zone(
            "Zed", calls, temperature_increment=2, humidity=0.5, sensible=[1000, -300, 0],
            latent=[100, -20, 0], preheat=[50, -12, 0], postheat=[20, 10, 0],
            fan=[10, 20, 0], appliances=[100, 150, 200], dhw=[100, 150, 0], water=[0.0001, 0.0002, 0.0],
        ),
        scripted_zone(
            "Alpha", calls, temperature_increment=1, humidity=0.75, sensible=[-200, 800, 0],
            latent=[-30, 50, 0], preheat=[-40, 25, 0], postheat=[5, 15, 0],
            fan=[30, 40, 0], appliances=[300, 250, 100], dhw=[200, 300, 0], water=[0.0003, 0.0004, 0.0],
        ),
    ]
    instance = building.Building("fixture", zones, model="1C")
    instance.set_hvac_system("test heater", "test cooler")
    return instance, zones, calls, WeatherFile.__new__(WeatherFile)


def test_multizone_dispatch_and_result_assembly(configured_building):
    instance, zones, calls, weather = configured_building
    assert building.System is systems.System is legacy_systems.System
    assert building.ThermalZone is ThermalZone
    assert building.hvac_heating_systems_classes is systems.hvac_heating_systems_classes
    assert building.hvac_cooling_systems_classes is legacy_systems.hvac_cooling_systems_classes
    assert instance._thermal_zones_list is not zones
    assert all(assigned is original for assigned, original in zip(instance._thermal_zones_list, zones))
    heater, cooler = instance.heating_system, instance.cooling_system
    assert type(heater) is type(cooler) is RecordingSystem
    assert (heater.key, cooler.key) == ("test heater", "test cooler")
    assert all(zone.heating_sigma is heater.sigma and zone.cooling_sigma is cooler.sigma for zone in zones)

    # Deliberately dirty the state before simulate() calls the real zone reset.
    for zone in zones:
        zone.Ta0 = 99
        zone.xm0 = 0.02
    frame = instance.simulate(weather, t_start=0, t_stop=3, preprocessing_ts=0)

    assert calls == [
        ("Zed", 0, "1C", weather, 15.0, 0.0105), ("Alpha", 0, "1C", weather, 15.0, 0.0105),
        ("Zed", 1, "1C", weather, 17.0, 0.0115), ("Alpha", 1, "1C", weather, 16.0, 0.0115),
        ("Zed", 2, "1C", weather, 19.0, 0.0125), ("Alpha", 2, "1C", weather, 17.0, 0.0125),
    ]
    # Keep opposite-signed zone loads on their respective equipment.
    assert heater.calls == [
        (1175.0, 300.0, weather, 0, 16.5, 0.625),
        (900.0, 450.0, weather, 1, 18.0, 0.625),
        (0.0, 0.0, weather, 2, 19.5, 0.625),
    ]
    assert cooler.calls == [
        (-270.0, weather, 0, 16.5, 0.625),
        (-332.0, weather, 1, 18.0, 0.625),
        (0.0, weather, 2, 19.5, 0.625),
    ]

    expected_prefix = [(name, "Bd fixture") for name in BUILDING_METRICS] + [
        (metric, zone) for metric in ZONE_METRICS for zone in ("Zed", "Alpha")
    ]
    expected_tail = [
        (name, "Bd fixture") for name in (
            "PV production [kWh]", "Battery State [%]", "Given to Batteries [kWh]",
            "Taken from the Batteries [kWh]", "Given to Grid [kWh]", "Taken from the Gird [kWh]",
            "directly from the PV [kWh]", "PV System self consumption",
        )
    ]
    fuels = ("Gas", "Oil", "Wood", "Coal", "Solar")
    for kind in ("Non-Renewable", "Renewable"):
        expected_tail.extend((f"{fuel} Primary {kind} Energy [kWh]", "Bd fixture") for fuel in fuels)
        grid_owner = "Bd fixture" if kind == "Non-Renewable" else ""
        expected_tail.append((f"Grid Electricity Primary {kind} Energy [kWh]", grid_owner))
    for scope in (1, 2, 3):
        expected_tail.extend((f"{fuel} CO2 Emission Scope {scope} [kg CO2]", "Bd fixture") for fuel in fuels)
        expected_tail.append((f"Grid  CO2 Emission Scope {scope} [kg CO2]", ""))
    assert frame.columns.tolist() == expected_prefix + expected_tail
    pd.testing.assert_index_equal(frame.index, pd.date_range("2023-01-16 06:00", periods=3, freq="h"))
    np.testing.assert_array_equal(frame["TZ Ta [°C]"], [[17, 16], [19, 17], [21, 18]])
    np.testing.assert_allclose(frame["TZ sensible load [kW]"], [[1.0, -0.2], [-0.3, 0.8], [0, 0]])
    np.testing.assert_allclose(frame["TZ latent load [kW]"], [[0.1, -0.03], [-0.02, 0.05], [0, 0]])
    np.testing.assert_allclose(frame["TZ DHW demand [kW]"], [[0.1, 0.2], [0.15, 0.3], [0, 0]])
    np.testing.assert_allclose(frame["TZ DHW volume flow rate [L/s]"], [[0.1, 0.3], [0.2, 0.4], [0, 0]])
    for metric, expected in {
        "Heating system electric consumption [kWh]": [1.175, 0.9, 0.0],
        "Cooling system electric consumption [kWh]": [0.27, 0.332, 0.0],
        "Appliances electric consumption [kWh]": [0.4, 0.4, 0.3],
        "AHU electric consumption [kWh]": [0.04, 0.06, 0.0],
        "Electric consumption [kWh]": [1.885, 1.692, 0.3],
        "Taken from the Gird [kWh]": [1.885, 1.692, 0.3],
    }.items():
        np.testing.assert_allclose(frame[metric, "Bd fixture"], expected)

    replay = instance.simulate(weather, t_start=0, t_stop=3, preprocessing_ts=0)
    pd.testing.assert_frame_equal(replay, frame, check_exact=True)


@pytest.mark.parametrize("steps_per_hour", [1, 2, 4], ids=["hourly", "half-hourly", "quarter-hourly"])
def test_dhw_charging_rate_uses_the_current_reporting_interval(configured_building, steps_per_hour):
    instance, _, _, weather = configured_building
    config = building.CONFIG
    config.ts_per_hour = steps_per_hour
    config.time_step = 3600 // steps_per_hour
    config.start_time_step = 1
    config.number_of_time_steps = 2
    heater = instance.heating_system
    solve = heater.solve_system
    slot_hours = config.time_step / 3600
    # Distinct warm-up and reporting powers make a one-slot shift visible.
    charge_watts = [8000.0, 3000.0, 0.0]

    def solve_with_charge(load, dhw, weather, step, temperature, humidity):
        solve(load, dhw, weather, step, temperature, humidity)
        heater.dhw_capacity_to_tank = charge_watts[step] * slot_hours
        heater.solar_gain_out = 100.0

    heater.solve_system = solve_with_charge
    frame = instance.simulate(weather, t_start=1, t_stop=3, preprocessing_ts=1)

    assert [call[3] for call in heater.calls] == [0, 1, 2]
    pd.testing.assert_index_equal(
        frame.index, pd.date_range(config.start_date, periods=2, freq=f"{config.time_step}s")
    )
    rate = frame["DHW tank charging rate [kW]", "Bd fixture"].to_numpy()
    energy = frame["Non-Renewable DHW [kWh]", "Bd fixture"].to_numpy()
    np.testing.assert_array_equal(rate, [3.0, 0.0])
    np.testing.assert_array_equal(energy, [3.0 * slot_hours, 0.0])
    np.testing.assert_array_equal(rate * slot_hours, energy)
    np.testing.assert_array_equal(frame["Solar Thermal Production [kWh]", "Bd fixture"], [0.1, 0.1])


def test_empty_and_invalid_building_inputs(configured_building):
    _, zones, _, weather = configured_building
    with pytest.raises(TypeError, match="non ThermalZone object"):
        building.Building("invalid zones", [zones[0], object()])
    with pytest.raises(TypeError, match="model must be 1C or 2C"):
        building.Building("invalid model", zones, model="invalid")

    empty = building.Building("empty", [])
    frame = empty._assemble_timestep_results({"metric": np.array([[1.0], [2.0], [3.0]])})
    assert frame.columns.tolist() == [("metric", "Bd empty")]
    np.testing.assert_array_equal(frame["metric", "Bd empty"], [1, 2, 3])
    with pytest.raises(ZeroDivisionError):
        empty.solve_timestep(0, weather)
