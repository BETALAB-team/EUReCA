"""Characterize ventilation at ea3fd48 with deterministic local inputs.

The traces record current implementation behavior, including legacy errors.
They do not independently validate airflow or vapour transport models.
"""

from types import SimpleNamespace

import numpy as np
import pytest

from eureca.building.exceptions import InvalidScheduleType
from eureca.building.schedule import Schedule
from eureca_building import surface
from eureca_building.ventilation import Infiltration, MechanicalVentilation, NaturalVentilation
from eureca_building.weather import WeatherFile


@pytest.fixture
def schedule():
    annual = Schedule.from_constant_value("opening or flow fraction", "dimensionless", 0.5)
    annual.schedule[:6] = [0.0, 0.5, 1.0, 0.75, 1.0, 0.5]
    return annual


@pytest.fixture
def weather(schedule):
    data = WeatherFile.__new__(WeatherFile)
    count = len(schedule.schedule)
    data.hourly_data = {
        "wind_direction": np.resize([0.0, 90.0, 180.0, 270.0, 90.0, 180.0], count),
        "wind_speed": np.resize([0.0, 1.0, 2.0, 3.0, 5.0, 1.0], count),
        "out_air_db_temperature": np.resize([14.0, 20.0, 28.0, 15.0, 20.0, np.nan], count),
        "out_air_specific_humidity": np.resize([0.004, 0.006, 0.008, 0.010, 0.0, 0.012], count),
    }
    return data


@pytest.fixture
def openings(monkeypatch):
    monkeypatch.setattr(surface, "CONFIG", SimpleNamespace(azimuth_subdivisions=8, height_subdivisions=4))
    west = ((0, 0, 0), (0, 4, 0), (0, 4, 3), (0, 0, 3))
    east = tuple((x + 4, y, z) for x, y, z in reversed(west))
    return [
        surface.Surface("west", west, wwr=0.5, n_window_layers=2),
        surface.Surface("east", east, wwr=0.25, n_window_layers=2),
    ]


@pytest.mark.parametrize("ventilation_class", [MechanicalVentilation, Infiltration])
@pytest.mark.parametrize(
    "unit, nominal_mass_flow",
    [("Vol/h", 0.12), ("kg/s", 2.0), ("kg/(m2 s)", 40.0), ("m3/s", 2.4), ("m3/(m2 s)", 48.0)],
)
def test_scheduled_air_and_vapour_traces(ventilation_class, unit, nominal_mass_flow, schedule, weather):
    vent = ventilation_class("scheduled", unit, "2", schedule)
    air, vapour = vent.get_flow_rate(weather, area=20.0, volume=180.0)

    assert vent.schedule is schedule
    assert vent.nominal_value == 2.0
    assert vent.nominal_value_absolute == pytest.approx(nominal_mass_flow)
    assert air.shape == vapour.shape == schedule.schedule.shape
    np.testing.assert_allclose(air[:6], nominal_mass_flow * np.array([0, 0.5, 1, 0.75, 1, 0.5]))
    np.testing.assert_allclose(vapour[:6], nominal_mass_flow * np.array([0, 0.003, 0.008, 0.0075, 0, 0.006]))
    np.testing.assert_array_equal(air, vent.get_air_flow_rate(area=20.0, volume=180.0))
    np.testing.assert_array_equal(vapour, vent.get_vapour_flow_rate(weather, area=20.0, volume=180.0))
    vent.nominal_value = 0.0
    air, vapour = vent.get_flow_rate(weather, area=20.0, volume=180.0)
    assert not np.any(air) and not np.any(vapour)


@pytest.mark.parametrize("ventilation_class", [MechanicalVentilation, Infiltration])
def test_scheduled_input_errors_and_missing_dimensions(ventilation_class, schedule, weather):
    vent = ventilation_class("absolute", "kg/s", 2.0, schedule)
    # Current conversion evaluates the area and volume branches even for kg/s.
    with pytest.raises(AttributeError, match="provide a volume or an area"):
        vent.get_air_flow_rate()
    with pytest.raises(AttributeError, match="provide a volume or an area"):
        vent.get_vapour_flow_rate(weather, area=20.0)
    np.testing.assert_allclose(vent.get_air_flow_rate(area=0.0, volume=0.0)[:3], [0, 1, 2])
    with pytest.raises(ValueError, match="unit must be chosen"):
        vent.unit = "%"
    with pytest.raises(ValueError, match="nominal value not float"):
        vent.nominal_value = "bad"
    with pytest.raises(ValueError, match="schedule type not Schedule"):
        vent.schedule = None
    with pytest.raises(InvalidScheduleType, match="must be 'Dimensionless'"):
        vent.schedule = Schedule.from_constant_value("temperature", "temperature", 20.0)
    with pytest.raises(ValueError, match="negative values"):
        vent.schedule = Schedule.from_constant_value("negative", "dimensionless", -0.5)


def test_natural_ventilation_traces_and_pressure_state(schedule, weather, openings):
    vent = NaturalVentilation("natural", "%", 80.0, schedule, surfaces_with_opening=openings, weather=weather)
    assert vent.surfaces_with_opening is openings
    assert vent.nominal_value_absolute == 0.8
    np.testing.assert_allclose(vent.windows_opening[:6], [0.0, 0.4, 0.8, 0.6, 0.8, 0.4])
    np.testing.assert_array_equal(openings[0].angle_of_incidence[:5], [90, 180, 90, 0, 180])
    np.testing.assert_array_equal(openings[1].angle_of_incidence[:5], [90, 0, 90, 180, 0])
    np.testing.assert_allclose(openings[0]._c_coeff[:4], [0, -0.366002599, -1.779551779, 5.458290662])
    np.testing.assert_allclose(openings[1]._c_coeff[:4], [0, 0.606476740, -1.779551779, -3.294023391])

    # The timestep method returns volumetric inflow, including the small
    # temperature-difference branch when indoor and outdoor values coincide.
    trace = [vent.get_timestep_ventilation_mass_flow(step, 20.0, weather) for step in range(5)]
    np.testing.assert_allclose(
        trace, [0.0, 0.6350466201926555, 0.0, 2.857176069978782, 6.350642453353657],
        atol=1e-10, rtol=1e-8,
    )
    previous = openings[0]._c_coeff
    weather.hourly_data["wind_speed"] *= 2.0
    vent.define_pressure_coef(weather, openings)
    assert openings[0]._c_coeff is not previous
    np.testing.assert_allclose(openings[0]._c_coeff, previous * 4.0)


def test_natural_opening_cache_and_flow_cap(schedule, weather, openings):
    vent = NaturalVentilation(
        "capped", "-", 0.8, schedule, surfaces_with_opening=openings, weather=weather, vol_flow_limit="0.5",
    )
    assert vent.vol_flow_limit == 0.5
    assert vent.get_timestep_ventilation_mass_flow(1, 20.0, weather) == 0.5
    assert vent.get_timestep_ventilation_mass_flow(0, 20.0, weather) == 0.0
    schedule.schedule[1] = 0.0
    assert vent.windows_opening[1] == 0.4
    assert vent._get_windows_opening() is vent.windows_opening
    assert vent.get_timestep_ventilation_mass_flow(1, 20.0, weather) == 0.0


def test_natural_warnings_and_unsupported_paths(schedule, weather, openings):
    vent = NaturalVentilation("natural", "-", 0.8, schedule, surfaces_with_opening=openings, weather=weather)
    with pytest.warns(RuntimeWarning, match="iteration is not making good progress"):
        result = vent.get_timestep_ventilation_mass_flow(5, 20.0, weather)
    assert np.isnan(result)
    for method in (vent.get_air_flow_rate, vent.get_vapour_flow_rate, vent.get_flow_rate):
        with pytest.raises(NotImplementedError):
            method()
    with pytest.raises(ValueError, match="opening schedule type has some values above 1"):
        vent.schedule = Schedule.from_constant_value("over-open", "dimensionless", 1.01)
    with pytest.raises(ValueError, match="unit must be chosen"):
        vent.unit = "kg/s"
    with pytest.raises(ValueError, match="weather parameter is not of WeatherFile class"):
        vent.define_pressure_coef(None, openings)
    with pytest.raises(TypeError, match="must be full of Surfaces objects"):
        vent.define_pressure_coef(weather, [object()])
    vent.define_pressure_coef(weather, [])
    with pytest.raises(IndexError):
        vent.get_timestep_ventilation_mass_flow(1, 20.0, weather)
