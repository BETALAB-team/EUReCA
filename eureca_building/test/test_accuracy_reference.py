"""Independent reference checks and known discrepancies awaiting fixes."""

from types import SimpleNamespace

import numpy as np
import pytest

from eureca.building import thermal_zone
from eureca.building.system import systems
from eureca_building.test.test_building_compatibility import configured_building
from eureca_building.test.test_thermal_zone_state import zone_inputs


def test_closed_zone_vapour_mass_balance(monkeypatch):
    duration = 3600
    volume = 48.0
    dry_air_mass = volume * 1.2
    source = 1e-5
    initial_ratio = 0.0105
    monkeypatch.setattr(thermal_zone, "CONFIG", SimpleNamespace(time_step=duration))
    zone = thermal_zone.ThermalZone("closed zone", [], net_floor_area=16.0, volume=volume)
    zone.reset_init_values(X=initial_ratio)

    final_ratio, _, latent_load = zone.latent_balance(
        "phiset", [0.0, 0.0], 0.0, 0.0, source, 20.0, 101325.0,
    )

    assert dry_air_mass * (final_ratio - initial_ratio) == pytest.approx(source * duration, abs=1e-13)
    assert latent_load == 0.0


@pytest.mark.parametrize("model", ["1C", "2C"])
def test_natural_ventilation_report_units(zone_inputs, model):
    zone, weather, *_ = zone_inputs
    zone.natural_ventilation = SimpleNamespace(
        get_timestep_ventilation_mass_flow=lambda step, *_: [0.02, 0.0][step],
    )
    for step in range(2):
        zone.solve_timestep(step, weather, model)
    airflow = zone.nat_vent_info["airflow_rate"]
    np.testing.assert_array_equal(airflow["L/s"][:2], [20.0, 0.0])
    np.testing.assert_array_equal(airflow["m3/s"][:2], [0.02, 0.0])
    np.testing.assert_array_equal(airflow["m3/h"][:2], [72.0, 0.0])
    np.testing.assert_allclose(airflow["vol/h"][:2], [1.5, 0.0], rtol=1e-14)
    np.testing.assert_array_equal(airflow["kg/s"][:2], [0.024, 0.0])
    np.testing.assert_array_equal(zone.nat_vent_air_flow_rate[:2], airflow["kg/s"][:2])


@pytest.mark.parametrize(
    "latent, heating, cooling",
    [((100, 50), 150, 0), ((-20, -30), 0, -50), ((100, -30), 100, -30), ((0, 0), 0, 0)],
)
def test_building_dispatch_counts_latent_load_once(configured_building, latent, heating, cooling):
    building, zones, _, weather = configured_building

    def zone_solver(zone, load):
        original = zone.solve_timestep

        def solve(*args, **kwargs):
            original(*args, **kwargs)
            zone.latent_zone_load = load
            zone.sensible_zone_load = 0.0
            zone.air_handling_unit.preh_deu_Dem = 0.0
            zone.air_handling_unit.posth_Dem = 0.0

        return solve

    for zone, load in zip(zones, latent):
        zone.solve_timestep = zone_solver(zone, load)
    building.solve_timestep(0, weather)
    assert building.heating_system.calls == [(heating, 300.0, weather, 0, 16.5, 0.625)]
    assert building.cooling_system.calls == [(cooling, weather, 0, 16.5, 0.625)]


def test_fixed_efficiency_cooling_uses_timestep_energy(configured_building, monkeypatch):
    building, _, _, weather = configured_building
    monkeypatch.setattr(systems, "CONFIG", SimpleNamespace(ts_per_hour=4))
    cooler = systems.Cooling_EN15316(cooling_system_key="A-A split")
    cooler.total_efficiency = 3.0
    building.cooling_system = cooler

    building.solve_timestep(0, weather)

    # 270 W cooling for 15 minutes at efficiency 3 requires 22.5 Wh.
    # Double-counting the 30 W latent component would require 25 Wh.
    assert cooler.electric_consumption == 22.5
