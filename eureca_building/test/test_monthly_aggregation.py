"""Verify explicit monthly aggregation against calendar and energy balances."""

import calendar
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from eureca.building import weather
from eureca.building.physics import _auxiliary_function_for_monthly_calc as monthly


@pytest.mark.parametrize("year", [2023, 2024])
@pytest.mark.parametrize("step_seconds", [1800, 900])
def test_complete_subhourly_year(year, step_seconds):
    month_hours = [24 * calendar.monthrange(year, month)[1] for month in range(1, 13)]
    counts = np.asarray(month_hours) * (3600 // step_seconds)
    power_by_month = np.arange(1, 13) * 100
    power = np.repeat(power_by_month, counts)
    timestamps = pd.date_range(f"{year}-01-01", periods=len(power), freq=f"{step_seconds}s")

    def aggregate(method, **kwargs):
        return monthly.get_monthly_value_from_annual_vector(
            power, method, timestamps=timestamps, **kwargs
        )

    np.testing.assert_array_equal(aggregate("sum"), power_by_month * counts)
    np.testing.assert_array_equal(aggregate("mean"), power_by_month)
    np.testing.assert_array_equal(
        aggregate("integral", time_step_seconds=step_seconds),
        power_by_month * month_hours * 3600,
    )


def test_partial_leap_day_and_missing_month(monkeypatch):
    monkeypatch.setattr(monthly, "CONFIG", SimpleNamespace(time_step=3600))
    timestamps = pd.DatetimeIndex(
        ["2024-02-29 23:45", "2024-03-01 00:00", "2024-03-01 00:15", "2024-05-01"],
        tz="UTC+01:00",
    )
    power = pd.Series([200.0, 400.0, 600.0, np.nan])

    def aggregate(method, **kwargs):
        return monthly.get_monthly_value_from_annual_vector(
            power, method, timestamps=timestamps, **kwargs
        )

    np.testing.assert_array_equal(aggregate("sum"), [200, 1000, 0, 0])
    np.testing.assert_array_equal(aggregate("mean"), [200, 500, np.nan, np.nan])
    np.testing.assert_array_equal(
        aggregate("integral", time_step_seconds=900), [180_000, 900_000, 0, 0]
    )


@pytest.mark.parametrize(
    "dates, seconds, match",
    [
        (["2024-01-01"], None, "positive integer"),
        (["2024-01-01"], 0, "positive integer"),
        (["2024-01-01"], True, "positive integer"),
        (["2024-01-01", "2024-01-01"], 900, "strictly increasing"),
        (["2024-03-01", "2024-02-29"], 900, "strictly increasing"),
        (["2024-01-01", None], 900, "NaT"),
        ([], 900, "nonempty"),
        (["2024-01-01 00:00", "2024-01-01 00:10"], 900, "cadence"),
        (["2024-02-29 23:50"], 900, "within a calendar month"),
    ],
)
def test_invalid_intervals(dates, seconds, match):
    with pytest.raises(ValueError, match=match):
        monthly.get_monthly_value_from_annual_vector(
            np.ones(len(dates)), "integral",
            timestamps=pd.DatetimeIndex(dates), time_step_seconds=seconds,
        )


def test_explicit_timestamp_shape_and_legacy_length(monkeypatch):
    timestamps = pd.date_range("2024-01-01", periods=2, freq="h")
    with pytest.raises(TypeError, match="DatetimeIndex"):
        monthly.get_monthly_value_from_annual_vector([1], timestamps=[timestamps[0]])
    with pytest.raises(ValueError, match="Length"):
        monthly.get_monthly_value_from_annual_vector([1], timestamps=timestamps)
    monkeypatch.setattr(monthly, "CONFIG", SimpleNamespace(time_step=900))
    with pytest.raises(ValueError, match="35037"):
        monthly.get_monthly_value_from_annual_vector(np.ones(35040))
    with pytest.raises(KeyError, match="median"):
        monthly.get_monthly_value_from_annual_vector([1, 2], "median", timestamps=timestamps)


@pytest.mark.parametrize("year", [2023, 2025])
@pytest.mark.parametrize("steps", [1, 2, 4])
def test_explicit_weather_means_equal_legacy(monkeypatch, year, steps):
    config = SimpleNamespace(
        time_step=3600 // steps,
        heating_season_start_time_step=7000 * steps,
        heating_season_end_time_step=2000 * steps,
        cooling_season_start_time_step=4000 * steps,
        cooling_season_end_time_step=6000 * steps,
    )
    monkeypatch.setattr(monthly, "CONFIG", config)
    monkeypatch.setattr(weather, "CONFIG", config)
    epw = Path(__file__).resolve().parents[1] / "example_scripts" / "ITA_Venezia-Tessera.161050_IGDG.epw"
    data = weather.WeatherFile(str(epw), year=year, time_steps=steps, irradiances_calculation=False)
    for field, legacy in data.monthly_data.items():
        explicit = monthly.get_monthly_value_from_annual_vector(
            data.hourly_data[field], "mean", timestamps=data.hourly_data["time_index"]
        )
        np.testing.assert_array_equal(explicit, legacy)
