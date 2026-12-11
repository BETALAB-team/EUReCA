"""Characterize WeatherFile at ea4cb07 using offline inputs.

The expected values record the current EPW, psychrometric, and irradiance
implementation. They are not independent validation of the weather models.
"""

import logging
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock

import numpy as np
import pandas as pd
import pytest

from eureca.building.physics import _auxiliary_function_for_monthly_calc as monthly
from eureca_building import weather


EPW = Path(__file__).resolve().parents[1] / "example_scripts" / "ITA_Venezia-Tessera.161050_IGDG.epw"
DENVER_EPW = EPW.with_name("USA_CO_Denver-Stapleton.724690_TMY.epw")
WEATHER_KEYS = (
    "time_index", "wind_speed", "wind_direction", "out_air_db_temperature",
    "out_air_dp_temperature", "out_air_relative_humidity", "out_air_pressure",
    "opaque_sky_coverage", "out_air_saturation_pressure", "out_air_specific_humidity",
)


@pytest.fixture(autouse=True)
def prevent_network(monkeypatch):
    monkeypatch.setattr(weather.requests, "get", Mock(side_effect=AssertionError("network disabled")))


@pytest.fixture
def set_resolution(monkeypatch):
    def configure(steps):
        config = SimpleNamespace(
            time_step=3600 // steps,
            heating_season_start_time_step=7000 * steps,
            heating_season_end_time_step=2000 * steps,
            cooling_season_start_time_step=4000 * steps,
            cooling_season_end_time_step=6000 * steps,
        )
        monkeypatch.setattr(weather, "CONFIG", config)
        monkeypatch.setattr(monthly, "CONFIG", config)

    return configure


@pytest.mark.parametrize(
    "steps, heating_mean, cooling_mean, sky_delta, monthly_temperatures, midpoint_temperature",
    [
        (1, 5.576675531914894, 23.0611, 10.08141048953887,
         [2.638440860215054, 23.824193548387097, 3.9963709677419357], 7.0),
        (2, 5.576519483973932, 23.060587499999997, 12.957349551725578,
         [2.637701612903226, 23.824596774193548, 3.9984868863483523], 7.1),
        (4, 5.576441444437055, 23.06033125, 20.63311265567263,
         [2.6373319892473117, 23.824798387096777, 3.9995459132189706], 7.15),
    ],
)
def test_epw_annual_arrays_and_seasons(
    set_resolution, caplog, steps, heating_mean, cooling_mean, sky_delta,
    monthly_temperatures, midpoint_temperature,
):
    set_resolution(steps)
    with caplog.at_level(logging.WARNING):
        data = weather.WeatherFile(str(EPW), year=2023, time_steps=steps, irradiances_calculation=False)
    assert [record.getMessage() for record in caplog.records] == [
        "WeatherFile, input relative humidity is out of range [-0.001, 1] [-]",
    ]

    assert tuple(data.hourly_data) == WEATHER_KEYS
    expected_index = pd.date_range(
        "2023-01-01", "2023-12-31 23:00", freq=f"{60 // steps}min", tz="UTC+01:00",
    )
    pd.testing.assert_index_equal(data.hourly_data["time_index"], expected_index)
    assert data._epw_general_data["city"] == "Venezia-Tessera"
    assert data.general_data["number_of_time_steps"] == 8760 * steps - (steps - 1)
    assert data.general_data["time_steps_per_hour"] == steps
    assert all(len(values) == len(expected_index) for values in data.hourly_data.values())
    assert not hasattr(data, "hourly_data_irradiances")

    hourly = data.hourly_data
    assert hourly["out_air_db_temperature"][1] == pytest.approx(midpoint_temperature)
    assert hourly["opaque_sky_coverage"][:2].tolist() == [5, 1]
    assert hourly["out_air_saturation_pressure"][0] == pytest.approx(1015.1719265303329)
    assert hourly["out_air_specific_humidity"][0] == pytest.approx(0.006302405647795218)
    coldest = np.argmin(hourly["out_air_db_temperature"])
    assert hourly["out_air_db_temperature"][coldest] == -5.8
    assert hourly["out_air_saturation_pressure"][coldest] == pytest.approx(374.55318884363214)
    assert data.general_data["yearly_solar_irradiation"] == 1102152.0
    assert data.general_data["average_dt_air_sky"] == pytest.approx(sky_delta)
    assert data.general_data["average_out_air_db_temperature_heating_season"] == pytest.approx(heating_mean)
    assert data.general_data["average_out_air_db_temperature_cooling_season"] == pytest.approx(cooling_mean)
    assert tuple(data.monthly_data) == (
        "out_air_specific_humidity", "out_air_relative_humidity", "out_air_db_temperature",
    )
    assert tuple(data.monthly_stats) == ("min", "mean", "max", "sum")
    assert data.monthly_stats["sum"].index.to_list() == ["ghi", "dni", "dhi"]
    assert data.monthly_stats["mean"].columns.to_list() == list(range(1, 13))
    np.testing.assert_allclose(data.monthly_data["out_air_db_temperature"][[0, 6, 11]], monthly_temperatures)


def test_resampling_wraps_wind_direction_and_backfills_other_columns():
    hourly = pd.DataFrame(
        {
            "ghi": [0, 100], "temp_air": [-2, 2], "temp_dew": [-4, 0],
            "relative_humidity": [40, 60], "wind_speed": [2, 4],
            "wind_direction": [350, 10], "atmospheric_pressure": [101000, 102000],
        },
        index=pd.date_range("2023-01-01", periods=2, freq="h"),
    )
    result = weather._resample_epw_weather(hourly, 2)

    assert list(result.columns) == [
        "temp_air", "temp_dew", "relative_humidity", "wind_speed",
        "wind_direction", "atmospheric_pressure", "ghi",
    ]
    pd.testing.assert_index_equal(result.index, pd.date_range("2023-01-01", periods=3, freq="30min"))
    np.testing.assert_allclose(result.to_numpy(), [
        [-2, -4, 40, 2, 350, 101000, 0],
        [0, -2, 50, 3, 0, 102000, 100],
        [2, 0, 60, 4, 10, 102000, 100],
    ], atol=1e-10)


def test_subhourly_irradiance_preserves_orientation_and_component_order(set_resolution, caplog):
    set_resolution(2)
    data = weather.WeatherFile(str(EPW), year=2023, time_steps=2,
                               azimuth_subdivisions=4, height_subdivisions=2)
    assert tuple(data.hourly_data)[len(WEATHER_KEYS):] == (
        "solar_position_apparent_zenith", "solar_position_zenith",
        "solar_position_apparent_elevation", "solar_position_elevation",
        "solar_position_azimuth", "solar_position_equation_of_time",
    )
    irradiance = data.hourly_data_irradiances
    assert list(irradiance) == [-180, -90, 0, 90]
    assert list(irradiance[-90]) == [90, 45]
    assert list(irradiance[0]) == [90, 45, 0]
    assert list(irradiance[0][0]) == ["global", "direct", "AOI"]
    samples = [0, 24, 25, 8760]
    np.testing.assert_allclose(
        irradiance[0][0]["global"][samples], [0, 53.46354411810064, 48.096741105773766, 910.9516308569641],
        rtol=1e-6,
    )
    np.testing.assert_allclose(
        irradiance[-90][45]["direct"][samples], [0, 1.1947685102492573, 0.6401636859328925, 567.2488593846466],
        rtol=1e-6,
    )
    assert irradiance[0][0]["AOI"][0] == 90.0
    assert data.hourly_data["solar_position_azimuth"][25] == pytest.approx(3.930668725755396)
    with caplog.at_level(logging.WARNING):
        out_of_range = weather._get_irradiance(data, 91, 181)
    assert "surface orientation is correct" in caplog.messages[-1]
    assert list(out_of_range) == ["GHI", "POA", "POA_B", "POA_D", "AOI", "solar zenith"]
    pd.testing.assert_index_equal(out_of_range.index, data.hourly_data["time_index"])


def test_irradiance_inputs_are_reused_only_within_one_setup(set_resolution, monkeypatch):
    set_resolution(1)
    venice = weather.WeatherFile(str(EPW), year=2023, irradiances_calculation=False)
    set_resolution(2)
    denver = weather.WeatherFile(str(DENVER_EPW), year=2022, time_steps=2, irradiances_calculation=False)
    extra_radiation = Mock(wraps=weather.pvlib.irradiance.get_extra_radiation)
    monkeypatch.setattr(weather.pvlib.irradiance, "get_extra_radiation", extra_radiation)

    cases = (
        (venice, (-180, -90, 0, 90), (90, 45)),
        (denver, (-180, -120, -60, 0, 60, 120), (90, 60, 30)),
        (venice, (-180, 0), (90,)),
    )
    for data, azimuths, tilts in cases:
        data.general_data.update(azimuth_subdivisions=len(azimuths), height_subdivisions=len(tilts))
        extra_radiation.reset_mock()
        with monkeypatch.context() as setup:
            airmass = Mock(wraps=data._site.get_airmass)
            setup.setattr(data._site, "get_airmass", airmass)
            data.irradiances_calculation()
            assert extra_radiation.call_count == airmass.call_count == 1
            pd.testing.assert_index_equal(extra_radiation.call_args.args[0], data.hourly_data["time_index"])
            assert airmass.call_args.kwargs["solar_position"] is data._solar_position

        irradiance = data.hourly_data_irradiances
        assert tuple(irradiance) == azimuths
        for azimuth, orientations in irradiance.items():
            assert tuple(orientations) == (tilts + (0,) if azimuth == 0 else tilts)
            for tilt, components in orientations.items():
                # Direct calls recompute the inputs for each individual orientation.
                reference = weather._get_irradiance(data, tilt, azimuth)
                for component, field in (("global", "POA"), ("direct", "POA_B"), ("AOI", "AOI")):
                    np.testing.assert_array_equal(components[component], reference[field].to_numpy())


def test_pvgis_uses_offline_epw_payload(set_resolution, monkeypatch):
    set_resolution(1)
    payload = EPW.read_bytes().replace(b"LOCATION,Venezia-Tessera,-,ITA", b"LOCATION,unknown,-,unknown", 1)
    fetch = Mock(return_value=SimpleNamespace(content=payload))
    monkeypatch.setattr(weather.requests, "get", fetch)
    fetched = weather.WeatherFile.from_pvgis(
        45.5, 12.33, country="ITA", city="Venezia-Tessera", year=2023, irradiances_calculation=False,
    )
    local = weather.WeatherFile(str(EPW), irradiances_calculation=False)

    fetch.assert_called_once_with("https://re.jrc.ec.europa.eu/api/v5_2/tmy?lat=45.5000&lon=12.3300&outputformat=epw")
    assert fetched._epw_general_data == local._epw_general_data
    # This retrieval path currently retains the EPW year despite the supplied year.
    assert fetched.hourly_data["time_index"][0].year == 2005
    pd.testing.assert_frame_equal(fetched._epw_hourly_data, local._epw_hourly_data, check_exact=True)


def test_epw_input_errors_keep_existing_exception_contract(tmp_path):
    for argument, value in (("time_steps", 2.0), ("azimuth_subdivisions", "4"), ("height_subdivisions", None)):
        with pytest.raises(TypeError, match=argument):
            weather.WeatherFile(str(EPW), **{argument: value})
    # OSError is handled as a buffer fallback even when the path is missing.
    with pytest.raises(AttributeError, match="has no attribute 'readline'"):
        weather.WeatherFile(str(tmp_path / "missing.epw"))
