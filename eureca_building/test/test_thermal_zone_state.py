"""Characterize short ThermalZone traces at 48129ab.

The fixture supplies prepared gains directly and uses the real envelope
parameter calculations, timestep solvers, and heat recovery unit. The traces
check compatibility, not independent validation of the 1C or 2C models.
"""

from types import SimpleNamespace

import numpy as np
import pytest

from eureca.building import schedule
from eureca.building.schedule import Schedule
from eureca.building.setpoints import Setpoint, SetpointDualBand
from eureca.building.system.air_handling_unit import AirHandlingUnit, HeatRecoveryUnit
from eureca_building import surface, thermal_zone
from eureca_building.construction import Construction
from eureca_building.ventilation import Infiltration, MechanicalVentilation
from eureca_building.weather import WeatherFile


@pytest.fixture
def zone_inputs(monkeypatch):
    settings = SimpleNamespace(
        time_step=3600, ts_per_hour=1, number_of_time_steps_year=4,
        number_of_time_steps=4, start_time_step=0, azimuth_subdivisions=8,
        height_subdivisions=4,
    )
    for module in (schedule, surface, thermal_zone):
        monkeypatch.setattr(module, "CONFIG", settings)

    assembly = Construction.from_U_value("test assembly", 0.7)
    envelope = surface.Surface(
        "exterior wall", ((0, 0, 0), (0, 4, 0), (0, 4, 3), (0, 0, 3)),
        construction=assembly,
    )
    internal_mass = surface.SurfaceInternalMass("partition", 20.0, "IntWall", construction=assembly)
    zone = thermal_zone.ThermalZone("test zone", [envelope, internal_mass], net_floor_area=16.0, volume=48.0)
    zone._ISO13790_params()
    zone._VDI6007_params()
    temperature = SetpointDualBand(
        "temperature", "temperature",
        Schedule("heating", "temperature", [20, 10, 10, 10]),
        Schedule("cooling", "temperature", [26, 35, 18, 35]),
    )
    humidity = SetpointDualBand(
        "humidity", "relative_humidity",
        Schedule("humidify", "percent", [0.6, 0, 0, 0]),
        Schedule("dehumidify", "percent", [0.85, 1, 0.6, 1]),
    )
    zone.add_temperature_setpoint(temperature)
    zone.add_humidity_setpoint(humidity)

    weather = WeatherFile.__new__(WeatherFile)
    weather.hourly_data = {
        "out_air_db_temperature": np.array([5.0, 20.0, 35.0, 18.0]),
        "out_air_specific_humidity": np.array([0.003, 0.008, 0.016, 0.008]),
        "out_air_pressure": np.full(4, 101325.0),
    }
    flow_schedule = Schedule("ventilation", "dimensionless", [1.0, 0.5, 1.0, 0.0])
    infiltration = Infiltration("outdoor air", "kg/s", 0.01, flow_schedule)
    zone.add_infiltration(infiltration)
    zone.calc_infiltration(weather)
    mechanical = MechanicalVentilation("supply air", "kg/s", 0.02, flow_schedule)
    hru = HeatRecoveryUnit("heat recovery", mechanical, 0.5, 0.25, weather, zone)

    zone.latent_load = np.full(4, 0.00001)
    zone.phi_ia, zone.phi_st, zone.phi_m = (np.full(4, gain) for gain in (40.0, 20.0, 30.0))
    zone.Q_il_kon_I, zone.Q_il_str_aw, zone.Q_il_str_iw = (np.full(4, gain) for gain in (40.0, 20.0, 30.0))
    zone.theta_eq_tot = weather.hourly_data["out_air_db_temperature"].copy()
    return zone, weather, hru, infiltration, temperature, humidity


def collect_trace(zone, weather, model):
    trace = []
    for step in range(4):
        temperatures, rh, masses, sensible, latent = zone.solve_timestep(step, weather, model)
        assert temperatures == [
            zone.zone_air_temperature, zone.zone_operative_temperature, zone.zone_mean_radiant_temperature,
        ]
        assert zone.Ta0 == temperatures[0]
        assert masses is zone.Tm0 and isinstance(masses, list)
        assert rh == zone.zone_air_rel_humidity
        assert zone.xm0 == zone.zone_air_spec_humidity
        assert (sensible, latent) == (zone.sensible_zone_load, zone.latent_zone_load)
        assert zone.sensible_AHU_load == zone.latent_AHU_load == 0.0
        assert zone.AHU_electric_consumption == zone.air_handling_unit.electric_consumption_W[step]
        trace.append([*temperatures, *masses, rh, zone.xm0, sensible, latent])
    return np.array(trace)


def test_zone_initial_state_and_shared_class_references(zone_inputs):
    zone, weather, hru, infiltration, temperature, humidity = zone_inputs

    assert thermal_zone.Surface is surface.Surface
    assert thermal_zone.SurfaceInternalMass is surface.SurfaceInternalMass
    assert thermal_zone.Setpoint is Setpoint
    assert thermal_zone.AirHandlingUnit is AirHandlingUnit
    assert thermal_zone.HeatRecoveryUnit is HeatRecoveryUnit
    assert thermal_zone.Infiltration is Infiltration
    assert thermal_zone.WeatherFile is WeatherFile
    assert zone.air_handling_unit is hru
    assert zone.infiltration_list[0] is infiltration
    assert zone.temperature_setpoint is temperature
    assert zone.humidity_setpoint is humidity
    assert (zone.Ta0, zone.zone_air_temperature, zone.xm0, zone.zone_air_spec_humidity) == (
        15.0, 15.0, 0.0105, 0.0105,
    )
    assert isinstance(zone.Tm0, np.ndarray)
    np.testing.assert_array_equal(zone.Tm0, [15.0, 15.0])
    np.testing.assert_array_equal(zone.infiltration_air_flow_rate, [0.01, 0.005, 0.01, 0.0])
    np.testing.assert_allclose(zone.infiltration_vapour_flow_rate, [0.00003, 0.00004, 0.00016, 0.0])
    with pytest.raises(TypeError, match="model input is not a '1C' or '2C'"):
        zone.solve_timestep(0, weather, "invalid")
    np.testing.assert_array_equal(zone.Tm0, [15.0, 15.0])


# In timestep order: heating and humidification, free-floating, cooling and
# dehumidification, then free-floating. Columns are air/operative/radiant
# temperature, two mass slots, RH, specific humidity, sensible and latent load.
EXPECTED_TRACES = {
    "1C": [
        [20.0, 18.45222526139, 16.90445052277, 15.66218176492, 15.66218176492,
         0.60, 0.008728237309302, 731.74866228582, 243.69324884453],
        [17.59860700284, 17.08029548603, 16.56198396922, 16.10029721472, 16.10029721472,
         0.6994108701562, 0.008757173878132, 0.0, 0.0],
        [18.0, 17.57743437270, 17.15486874540, 16.76578052251, 16.76578052251,
         0.60, 0.007691766531601, -276.26129156662, -608.54123630459],
        [17.63755871082, 17.43013542900, 17.22271214718, 16.99675383458, 16.99675383458,
         0.6630701464644, 0.008316766531601, 0.0, 0.0],
    ],
    "2C": [
        [20.0, 18.55453532830, 17.10907065660, 15.01500493841, 15.23767888919,
         0.60, 0.008728237309302, 639.77629527007, 243.69324884453],
        [17.67163057735, 17.02244393324, 16.37325728913, 15.23238972828, 15.36561617706,
         0.6961979374401, 0.008757173878132, 0.0, 0.0],
        [18.0, 17.33407338464, 16.66814676928, 15.73190413176, 15.50754894990,
         0.60, 0.007691766531601, -256.39027587698, -608.54123630459],
        [17.02324056811, 16.70131839849, 16.37939622887, 15.83942976899, 15.60126419319,
         0.6893217851035, 0.008316766531601, 0.0, 0.0],
    ],
}


@pytest.mark.parametrize("model", ["1C", "2C"])
def test_timestep_trace_and_reset_scope(zone_inputs, model):
    zone, weather, hru, _, _, _ = zone_inputs
    trace = collect_trace(zone, weather, model)
    np.testing.assert_allclose(trace, EXPECTED_TRACES[model], rtol=1e-10, atol=1e-12)
    np.testing.assert_array_equal(zone.nat_vent_air_flow_rate, np.zeros(4))

    zone.reset_init_values()
    assert (zone.Ta0, zone.zone_air_temperature, zone.xm0, zone.zone_air_spec_humidity) == (
        15.0, 15.0, 0.0105, 0.0105,
    )
    assert isinstance(zone.Tm0, np.ndarray)
    np.testing.assert_array_equal(zone.Tm0, [15.0, 15.0])
    np.testing.assert_array_equal(collect_trace(zone, weather, model), trace)

    zone.solve_timestep(0, weather, model)
    previous_report = (zone.zone_air_rel_humidity, zone.sensible_zone_load, zone.latent_zone_load)
    assert previous_report[1] > 0 and previous_report[2] > 0
    zone.reset_init_values_VDI()
    assert (zone.Ta0, zone.zone_air_temperature, zone.xm0, zone.zone_air_spec_humidity) == (
        22.0, 22.0, 0.0105, 0.0105,
    )
    np.testing.assert_array_equal(zone.Tm0, [22.0, 22.0])
    # Resetting integration state leaves the last reported humidity and loads.
    assert (zone.zone_air_rel_humidity, zone.sensible_zone_load, zone.latent_zone_load) == previous_report
    assert zone.air_handling_unit is hru
