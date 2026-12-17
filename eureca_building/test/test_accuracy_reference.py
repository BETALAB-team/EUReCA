"""Independent reference checks and known discrepancies awaiting fixes."""

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from eureca.building import schedule, thermal_zone
from eureca.building.geometry import surface
from eureca.building.occupant.internal_load import ElectricLoad
from eureca.building.physics import _auxiliary_function_for_monthly_calc as monthly
from eureca.building.physics.construction_dataset import ConstructionDataset
from eureca.building.schedule import Schedule
from eureca.building.setpoints import SetpointDualBand
from eureca.building.system.air_handling_unit import HeatRecoveryUnit
from eureca.building.system import systems
from eureca.building.ventilation import MechanicalVentilation
from eureca.building.weather import WeatherFile
from eureca_building.test.test_building_compatibility import configured_building
from eureca_building.test.test_thermal_zone_state import zone_inputs


EXAMPLES = Path(__file__).resolve().parents[1] / "example_scripts"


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


@pytest.fixture
def vdi_day_one(monkeypatch):
    """Set up the large-zone Test 4 inputs without running the legacy annual script."""
    hours = 24 * 365  # The schedule and gain interfaces expect annual arrays.
    config = SimpleNamespace(
        ts_per_hour=1, time_step=3600, number_of_time_steps_year=hours,
        number_of_time_steps=24, start_time_step=0, azimuth_subdivisions=8,
        height_subdivisions=4,
    )
    for module in (schedule, surface, thermal_zone, monthly):
        monkeypatch.setattr(module, "CONFIG", config)

    dataset = ConstructionDataset.read_excel(EXAMPLES / "materials_and_construction_test_VDI.xlsx")
    assemblies = dataset.constructions_dict
    wall = surface.Surface(
        "South wall", ((0, 0, 0), (10.5, 0, 0), (10.5, 0, 1), (0, 0, 1)),
        wwr=7 / 10.5, construction=assemblies[6], window=dataset.windows_dict[3],
    )
    masses = [
        surface.SurfaceInternalMass(name, area, kind, construction=assemblies[index])
        for name, area, kind, index in (
            ("Wall", 38.5, "IntWall", 8), ("Door", 2.0, "IntWall", 7),
            ("Ceiling", 17.5, "IntCeiling", 10), ("Floor", 17.5, "IntFloor", 9),
        )
    ]
    zone = thermal_zone.ThermalZone("VDI Test 4", [wall, *masses], net_floor_area=17.5, volume=52.5)
    zone._ISO13790_params()
    zone._VDI6007_params()

    weather = WeatherFile.__new__(WeatherFile)
    weather.hourly_data = {
        "out_air_db_temperature": np.full(hours, 22.0),
        "out_air_specific_humidity": np.full(hours, 0.008),
        "out_air_pressure": np.full(hours, 101325.0),
    }
    weather.general_data = {"average_dt_air_sky": 0.0}
    weather.hourly_data_irradiances = {0: {90: {
        component: np.zeros(hours) for component in ("global", "direct", "AOI")
    }}}
    radiant_pulse = Schedule("Radiant gains", "percent", np.tile([0] * 6 + [1] * 12 + [0] * 6, 365))
    zone.add_internal_load(ElectricLoad(
        "Radiant gains", unit="W", nominal_value=1000, schedule=radiant_pulse,
        fraction_radiant=1.0, fraction_convective=0.0,
    ))
    zone.calculate_zone_loads_ISO13790(weather)
    zone.calculate_zone_loads_VDI6007(weather)
    zone._air_thermal_capacity = 0.0
    zone.theta_eq_tot = np.full(hours, 22.0)

    def band(kind, unit, low, high):
        return SetpointDualBand(
            kind, kind,
            Schedule.from_constant_value("Lower limit", unit, low),
            Schedule.from_constant_value("Upper limit", unit, high),
        )

    zone.add_temperature_setpoint(band("temperature", "temperature", 10.0, 60.0))
    zone.add_humidity_setpoint(band("relative_humidity", "dimensionless", 0.01, 0.99))
    zone.calc_infiltration(weather)
    ventilation = MechanicalVentilation(
        "No ventilation", "kg/s", 0.0, Schedule.from_constant_value("Off", "dimensionless", 0.0),
    )
    HeatRecoveryUnit("Inactive heat recovery", ventilation, 0.0, 0.0, weather, zone)
    return zone, weather


def test_vdi_test4_first_day_temperature(vdi_day_one, record_property):
    """Compare end-of-hour air temperatures to the workbook's day-one reference.

    The 0.15 °C absolute tolerance follows the published Modelica Buildings
    TestCase4 comparison. Its model reports hourly means. This check compares
    EUReCA's hourly timestep outputs with the day-one reference timestamps.
    https://simulationresearch.lbl.gov/modelica/releases/v8.1.2/help/Buildings_ThermalZones_ReducedOrder_Validation_VDI6007.html
    """
    zone, weather = vdi_day_one
    sheet = pd.read_excel(EXAMPLES / "validation_Test_VDI.xlsx", sheet_name="Test4")
    reference = sheet.iloc[3:27]["Unnamed: 6"].to_numpy(dtype=float)

    for model in ("1C", "2C"):
        zone.reset_init_values_VDI()
        temperatures = np.array([zone.solve_timestep(step, weather, model)[0][0] for step in range(24)])
        residual = temperatures - reference
        record_property(f"{model}_rmse_c", float(np.sqrt(np.mean(residual**2))))
        record_property(f"{model}_max_abs_c", float(np.max(np.abs(residual))))
        if model == "2C":
            np.testing.assert_allclose(temperatures, reference, rtol=0, atol=0.15)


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
