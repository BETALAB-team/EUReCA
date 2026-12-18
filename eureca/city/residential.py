"""Deterministic residential gains per dwelling on the EUReCA annual grid."""
from datetime import date

import numpy as np

from eureca.building.occupant.electric_load_italian_distribution import electric_load_italian_dict
from eureca_building.config import CONFIG


# Representative assumptions, not measured diaries. Entries give the fraction
# of residents at home (including sleepers) and asleep, in local standard time.
# Rows are weekdays, Saturdays and Sundays/project holidays.
_HOME = np.array([
    [98,98,98,98,98,97,94,83,60,44,40,41,49,56,48,44,50,59,71,84,91,93,95,97],
    [96,97,97,98,98,98,97,95,90,78,66,63,70,78,73,65,58,56,60,68,76,79,84,91],
    [94,96,97,98,98,98,97,96,93,87,79,76,81,86,83,75,70,68,73,81,89,93,96,97],
]) / 100
_ASLEEP = np.array([
    [88,94,96,96,95,87,64,28,10,4,2,1,1,3,6,4,2,1,1,2,4,12,38,70],
    [80,89,94,96,96,93,83,64,39,19,8,3,2,4,8,6,3,2,1,2,3,8,22,51],
    [77,88,93,96,96,94,86,70,44,22,9,4,2,4,8,7,4,2,1,2,4,12,38,71],
]) / 100


def electricity_targets(region):
    """Expected kWh/dwelling/year, using regional ownership without random draws."""
    rates = electric_load_italian_dict["Appliances_penetration"].loc[region]
    annual = {name: rate * electric_load_italian_dict[f"PDF {name}"].mean()
              for name, rate in rates.items() if name != "Cooling split"}
    lighting = annual.pop("Light")
    refrigeration = annual.pop("Refrigerator") + annual.pop("Freezer")
    return refrigeration, sum(annual.values()), lighting


def dwelling_gains(settings, holidays, solar_elevation=None):
    """Return total metabolic heat and electrical inputs in W per dwelling."""
    steps = CONFIG.ts_per_hour
    slots = CONFIG.number_of_time_steps_year
    weekday = (date(CONFIG.simulation_reference_year, 1, 1).weekday() + np.arange(365)) % 7
    day_type = np.maximum(weekday - 4, 0)
    day_type[holidays] = 2
    hour = np.arange(slots) // steps % 24
    day = day_type[np.arange(slots) // (24 * steps)]
    asleep = _ASLEEP[day, hour]
    awake = _HOME[day, hour] - asleep
    residents = settings["residents_per_dwelling"]
    sleeping_w = settings["sleeping_w_per_person"]
    awake_w = settings["awake_w_per_person"]
    if not all(np.isfinite(v) and v >= 0 for v in (residents, sleeping_w, awake_w)):
        raise ValueError("Residential population and metabolic rates must be finite and nonnegative")
    people = residents * (asleep * sleeping_w + awake * awake_w)

    cold, other, light = electricity_targets(settings["region"])

    def watts(weights, kwh):
        return weights * (1000 * steps * kwh / weights.sum())

    # Constant cold appliances, standby and activity with three meal peaks.
    meals = np.ones(24)
    meals[7:9] = 1.5
    meals[12:14] = 1.7
    meals[19:22] = 2
    appliances = watts(np.ones(slots), cold) + watts(0.15 + awake * meals[hour], other)
    # Approximate daylight dimming, with a fallback for workbook-only callers.
    if solar_elevation is None:
        daylight = ((hour >= 7) & (hour < 18)).astype(float)
    else:
        daylight = np.clip(np.asarray(solar_elevation) / 15, 0, 1)
    lighting = watts(awake * (1 - 0.9 * daylight), light)
    return {"people": people, "appliances": appliances, "lighting": lighting}
