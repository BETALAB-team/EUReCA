"""Aggregate annual simulation data into monthly values."""

__author__ = "Enrico Prataviera"
__credits__ = ["Enrico Prataviera"]
__license__ = "MIT"
__version__ = "0.1"
__maintainer__ = "Enrico Prataviera"

from functools import lru_cache
from numbers import Integral

import numpy as np

import pandas as pd

from eureca_building.config import CONFIG


@lru_cache(maxsize=8)
def _legacy_months(seconds):
    """Integer month labels shared by annual vectors on the same legacy grid."""
    return pd.date_range("2023-01-01", "2023-12-31 23:00", freq=f"{seconds}s").month.to_numpy()


def get_monthly_value_from_annual_vector(
    array, method="sum", *, timestamps=None, time_step_seconds=None
):
    """Return monthly values from legacy annual or explicitly dated samples.

    Parameters
    ----------
    array : numpy.array
        Samples at the configured simulation time step.
    method : str, default 'sum'
        Sum or average samples with 'sum' or 'mean'. Use 'integral' to
        multiply each monthly sum by the time step in seconds.
    timestamps : pandas.DatetimeIndex, optional
        Unique, increasing sample timestamps in the reporting time zone.
        Values are paired with timestamps by position. Without timestamps,
        use the legacy annual grid and configured time step.
    time_step_seconds : int, optional
        Required for an explicit integral. Each sample represents an interval
        of this duration starting at its timestamp. Gaps contribute no samples.
        Intervals must lie within one calendar month and share the same cadence.

    Returns
    -------
    numpy.array
        The aggregated monthly values in chronological order. With explicit
        timestamps, months span the first through the last sample. Missing
        months have zero sums and integrals and NaN means.
    """
    if timestamps is None:
        if time_step_seconds is not None:
            raise ValueError("time_step_seconds requires explicit timestamps")
        if (method == "integral" and isinstance(array, np.ndarray)
                and array.ndim == 1 and array.dtype == np.float64):
            months = _legacy_months(CONFIG.time_step)
            if len(months) == len(array):
                return pd.Series(array).groupby(months).sum().to_numpy() * CONFIG.time_step
        timestamps = pd.date_range(
            start="01/01/2023 00:00",
            end="31/12/2023 23:00",
            freq=f"{CONFIG.time_step}s",
        )
        samples = pd.Series(array, index=timestamps)
        time_step_seconds = CONFIG.time_step
    else:
        samples = _dated_samples(array, timestamps)
        if time_step_seconds is not None or method == "integral":
            _validate_intervals(timestamps, time_step_seconds)

    try:
        monthly_values = _aggregate_monthly(samples, "1ME", method, time_step_seconds)
    except ValueError:
        # Older pandas versions use M for month-end resampling.
        monthly_values = _aggregate_monthly(samples, "1M", method, time_step_seconds)
    return monthly_values.values


def _dated_samples(array, timestamps):
    if not isinstance(timestamps, pd.DatetimeIndex):
        raise TypeError("timestamps must be a pandas DatetimeIndex")
    if timestamps.empty or timestamps.hasnans:
        raise ValueError("timestamps must be nonempty and contain no NaT values")
    if not timestamps.is_monotonic_increasing or not timestamps.is_unique:
        raise ValueError("timestamps must be strictly increasing")
    return pd.Series(pd.Series(array).array, index=timestamps)


def _validate_intervals(timestamps, time_step_seconds):
    if (
        not isinstance(time_step_seconds, Integral)
        or isinstance(time_step_seconds, bool)
        or time_step_seconds <= 0
    ):
        raise ValueError("time_step_seconds must be a positive integer")
    duration = pd.Timedelta(seconds=int(time_step_seconds))
    gaps = timestamps[1:] - timestamps[:-1]
    if ((gaps % duration) != pd.Timedelta(0)).any():
        raise ValueError("timestamps must follow the stated interval cadence")
    last_instants = timestamps + (duration - pd.Timedelta(nanoseconds=1))
    if ((last_instants.month != timestamps.month) | (last_instants.year != timestamps.year)).any():
        raise ValueError("sample intervals must fit within a calendar month")


def _aggregate_monthly(samples, frequency, method, time_step_seconds):
    monthly_samples = samples.resample(frequency)
    monthly_sum = monthly_samples.sum()
    return {
        "sum": monthly_sum,
        "integral": monthly_sum * time_step_seconds if time_step_seconds is not None else None,
        "mean": monthly_samples.mean(),
    }[method]
