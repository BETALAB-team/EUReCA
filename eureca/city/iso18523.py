"""One representative space per use, based on ISO 18523-1:2016 Annex D."""

from datetime import datetime

import numpy as np
import pandas as pd


def _hours(start, stop, value=1.0):
    """Fraction for a half-open interval within a day."""
    result = np.zeros(24)
    result[start:stop] = value
    return result


def _day(operation, lights, people, equipment, diversity=1.0):
    # Scale the active share of the zone. Standby continues in unused rooms.
    standby = equipment.min()
    return np.column_stack((
        operation * diversity, lights * diversity, people * diversity,
        standby + (equipment - standby) * diversity,
    ))


def _patterns(name):
    """Return weekday, Saturday and Sunday/holiday patterns."""
    closed = np.zeros((24, 4))
    if name == "office":  # Of-1
        lights = _hours(8, 21)
        lights[[12, 20]] = [0.5, 0.8]
        people = _hours(8, 21)
        people[[12, 18, 19, 20]] = [0.6, 0.5, 0.3, 0.2]
        equipment = 0.25 + _hours(8, 19, 0.75) + _hours(19, 21, 0.25)
        equipment[12] = 0.8
        closed[:, 3] = 0.25
        return _day(_hours(7, 21), lights, people, equipment), closed, closed
    if name in ("school", "university"):  # Ed-1, Ed-5
        teaching = _hours(8, 16 if name == "school" else 18)
        return _day(teaching, teaching, teaching, teaching, 0.7), closed, closed
    if name == "retail":  # Sh-2
        lights = _hours(9, 22)
        lights[9] = 0.5
        weekday = _hours(10, 12, 0.2) + _hours(12, 18, 0.3) + _hours(18, 21, 0.1)
        weekend = _hours(11, 14, 0.5) + _hours(14, 18)
        weekend[[10, 18, 19, 20]] = [0.1, 0.5, 0.3, 0.1]
        return [_day(_hours(9, 22), lights, p, lights) for p in (weekday, weekend, weekend)]
    if name == "restaurant":  # Rs-1
        operation = _hours(10, 23)
        lunch = _hours(11, 13, 0.8) + _hours(13, 18, 0.4)
        meals = [lunch + _hours(18, 22, dinner) for dinner in (0.8, 1, 1)]
        return [_day(operation, operation, p, p) for p in meals]
    if name == "hotel":  # Ht-1
        operation = 1 - _hours(10, 19)
        lights = _hours(0, 1) + _hours(8, 10, 0.5) + _hours(19, 24)
        equipment = 0.2 + 0.3 * lights
        equipment[8:10] = 0.5
        equipment[19:23] = 1
        changeover = np.ones(24)
        changeover[[9, 19]] = 0.5
        return [_day(operation, lights, operation * occupancy, equipment, changeover * share)
                for occupancy, share in ((0.8, 0.5), (1, 0.8), (1, 0.4))]
    if name == "hospital":  # Hp-1
        lights = _hours(7, 21)
        return [_day(np.ones(24), lights, np.ones(24), 0.1 + 0.9 * lights, 0.9)] * 3
    if name == "clinic":  # Hp-8
        days = []
        for stop, share in ((18, 1), (16, 0.5)):
            operation = _hours(8, stop)
            equipment = _hours(9, stop - 1)
            people = equipment.copy()
            people[12:stop - 1] = 0.5
            days.append(_day(operation, operation, people, equipment, share))
        return *days, closed
    raise ValueError(f"Unknown ISO 18523-1 profile {name!r}")


# Lighting, total occupant heat and appliances [W/m2], outdoor air [m3/(h m2)],
# daily hot water [L/m2] at full use. Convert per-person values here only.
_REFERENCE = {
    "office":     (12, 11.9, 12, 5, 3.8 * 0.1),
    "school":     (20, 59.5, 0.5, 12.5, 10 * 0.5),
    "university": (20, 59.5, 2, 10, 3.8 * 0.5),
    "retail":     (30, 23.8, 40, 7.5, 3.8 * 0.2),
    "restaurant": (30, 72.5, 40, 12.5, 48),
    "hotel":      (15, 6.4, 4, 4, 165 * 0.1),
    "hospital":   (12, 7.4, 3, 4, None),
    "clinic":     (20, 23.8, 15, 5, 3.3),
}


def daily_profiles(name, settings):
    light, heat, power, air, litres = _REFERENCE[name]
    if name == "hospital":
        beds = settings["beds_per_m2"]
        if not np.isfinite(beds) or beds < 0:
            raise ValueError("beds_per_m2 must be finite and non-negative")
        litres = 284.2 * beds

    days = _patterns(name)
    operation, lights, people, equipment = np.vstack(days).T
    # Allocate the daily draw by occupant gains. Apply diversity once per day.
    water = np.zeros((3, 24))
    for draw, day in zip(water, days):
        weights = day[:, 2]
        if weights.sum():
            draw[:] = litres * day[:, 0].max() * weights / weights.sum()

    active = operation > 0
    return pd.DataFrame({
        "Lighting": light * lights,
        "Occupancy (Total)": heat * people,
        "Appliances": power * equipment,
        "Ventilation FlowRate": air * operation / 3600,
        "Domestic Hot Water FlowRate": water.ravel(),
        "HeatSP": np.where(active, 22, -100),
        "CoolSP": np.where(active, 26, 150),
        "HumSP": np.where(active, 40, 0),
        "DehumSP": np.where(active, 50, 100),
        # District assumptions for infiltration and AHU supply conditions.
        "Infiltration FlowRate": 0.3,
        "Ventilation Supply Temperature heating mode": 22,
        "Ventilation Supply Temperature cooling mode": 23,
        "Ventilation Supply specific humidity heating mode": 0.0105,
        "Ventilation Supply specific humidity cooling mode": 0.0115,
    })


def holidays_for(name, settings, holidays):
    """Inclusive breaks on the engine's 365-day grid, plus project holidays."""
    result = set(holidays)
    for start, end in settings.get("breaks", {}).get(name, []):
        first, last = [datetime.strptime(s, "%m-%d").timetuple().tm_yday for s in (start, end)]
        if last < first:
            raise ValueError("Split breaks at December 31")
        result.update(range(first - 1, last))
    return sorted(result)
