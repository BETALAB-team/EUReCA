"""Aggregate annual simulation data into monthly values."""

__author__ = "Enrico Prataviera"
__credits__ = ["Enrico Prataviera"]
__license__ = "MIT"
__version__ = "0.1"
__maintainer__ = "Enrico Prataviera"

import pandas as pd

from eureca_building.config import CONFIG


def get_monthly_value_from_annual_vector(array, method="sum"):
    """Return one value per calendar month for an annual simulation array.

    Parameters
    ----------
    array : numpy.array
        Samples at the configured simulation time step.
    method : str, default 'sum'
        Sum or average samples with 'sum' or 'mean'. Use 'integral' to
        multiply each monthly sum by the time step in seconds.

    Returns
    -------
    numpy.array
        The aggregated monthly values.
    """
    timestamps = pd.date_range(
        start="01/01/2023 00:00",
        end="31/12/2023 23:00",
        freq=f"{CONFIG.time_step}s",
    )
    annual_samples = pd.Series(array, index=timestamps)
    try:
        monthly_values = _aggregate_monthly(annual_samples, "1ME", method)
    except ValueError:
        # Older pandas versions use M for month-end resampling.
        monthly_values = _aggregate_monthly(annual_samples, "1M", method)
    return monthly_values.values


def _aggregate_monthly(annual_samples, frequency, method):
    monthly_samples = annual_samples.resample(frequency)
    monthly_sum = monthly_samples.sum()
    return {
        "sum": monthly_sum,
        "integral": monthly_sum * CONFIG.time_step,
        "mean": monthly_samples.mean(),
    }[method]
