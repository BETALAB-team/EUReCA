"""Build and validate schedules at the simulation time step."""

__author__ = "Enrico Prataviera"
__credits__ = ["Enrico Prataviera"]
__license__ = "MIT"
__version__ = "0.1"
__maintainer__ = "Enrico Prataviera"

import logging

import numpy as np

from eureca_building.schedule_properties import schedule_types
from eureca_building.config import CONFIG
from eureca_building.exceptions import (
    InvalidScheduleType,
    ScheduleOutsideBoundaryCondition,
    InvalidScheduleDimension,
    ScheduleLengthNotConsistent,
)


class Schedule:
    """A time series such as a temperature setpoint or an availability profile."""

    def __init__(
            self,
            name: str,
            schedule_type: str,
            schedule: np.array,
            lower_limit=None,
            upper_limit=None,
    ):
        """Validate an annual sequence of schedule values.

        Parameters
        ----------
        name : str
            Name used to identify the schedule.
        schedule_type : str
            One of the unit types in schedule_types.
        schedule : numpy.array
            One-dimensional values with CONFIG.number_of_time_steps_year samples.
        upper_limit : float, default None
            Inclusive upper bound on schedule values.
        lower_limit : float, default None
            Inclusive lower bound on schedule values.
        """
        self.name = str(name)
        self.schedule_type = schedule_type
        self._lower_limit = lower_limit
        self._upper_limit = upper_limit
        self.schedule = schedule

    @property
    def schedule_type(self):
        return self._schedule_type

    @schedule_type.setter
    def schedule_type(self, value):
        if not isinstance(value, str):
            raise TypeError(f"Schedule {self.name}, type is not a str: {value}")
        if value not in schedule_types["unit_type"]:
            raise InvalidScheduleType(
                f"Schedule {self.name}, type not in: {schedule_types['unit_type']}\n{value}"
            )
        self._schedule_type = value

    @property
    def _lower_limit(self):
        return self.__lower_limit

    @_lower_limit.setter
    def _lower_limit(self, value):
        if value is not None:
            if not isinstance(value, float) and not isinstance(value, int):
                raise TypeError(f"Schedule {self.name}, lower limit is not a number: {value}")
            self.__lower_limit = value
        else:
            self.__lower_limit = -1e20
        if self.schedule_type == "Percent":
            if value is not None:
                logging.warning(
                    f"""
Schedule {self.name}, the schedule is a percentage schedule but a lower limit was set.
Lower limit set to 0."""
                )
            self.__lower_limit = 0.

    @property
    def _upper_limit(self):
        return self.__upper_limit

    @_upper_limit.setter
    def _upper_limit(self, value):
        if value is not None:
            if not isinstance(value, float) and not isinstance(value, int):
                raise TypeError(f"Schedule {self.name}, upper limit is not a number: {value}")
            self.__upper_limit = value
        else:
            self.__upper_limit = 1e20
        if self.schedule_type == "Percent":
            if value is not None:
                logging.warning(
                    f"""
Schedule {self.name}, the schedule is a percentage schedule but a upper limit was set.
Lower limit set to 1."""
                )
            self.__upper_limit = 1.

    @property
    def schedule(self):
        return self._schedule

    @schedule.setter
    def schedule(self, _value):
        try:
            value = np.array(_value, dtype=float)
        except ValueError:
            raise ValueError(f"Schedule {self.name}, non-numeric values in the schedule")
        if value.ndim > 1:
            raise InvalidScheduleDimension(f"Schedule {self.name}, schedule dimension higher than 1: {value.ndim}")
        if np.any(np.greater(value, self._upper_limit)):
            raise ScheduleOutsideBoundaryCondition(
                f"Schedule {self.name}, there is a value above the upper limit: upper limit {self._upper_limit}"
            )
        if np.any(np.less(value, self._lower_limit)):
            raise ScheduleOutsideBoundaryCondition(
                f"Schedule {self.name}, there is a value below the lower limit: lower limit {self._lower_limit}"
            )
        if len(value) != CONFIG.number_of_time_steps_year:
            raise ScheduleLengthNotConsistent(
                f"""
Schedule {self.name}: the length of the schedule is not consistent 
with the number of time steps provided. 
Schedule length : {len(value)}
Number of time steps: {CONFIG.number_of_time_steps_year}
                """
            )

        self._schedule = value

    @classmethod
    def from_daily_schedule(
            cls,
            name: str,
            schedule_type: str,
            schedule_week_day: np.array,
            schedule_saturday: np.array,
            schedule_sunday: np.array,
            schedule_holiday: np.array,
            lower_limit=None,
            upper_limit=None,
            starting_day: int = 0,
            holidays: tuple = (),
    ):
        """Repeat weekday and weekend profiles and substitute holiday profiles.

        Parameters
        ----------
        name : str
            Name used to identify the schedule.
        schedule_type : str
            One of the unit types in schedule_types.
        schedule_week_day : numpy.array
            Profile for Monday through Friday.
        schedule_saturday : numpy.array
            Profile for Saturday.
        schedule_sunday : numpy.array
            Profile for Sunday.
        schedule_holiday : numpy.array
            Replacement profile for a holiday. Each daily profile contains
            24 times the configured number of time steps per hour.
        upper_limit : float, default None
            Inclusive upper bound on schedule values.
        lower_limit : float, default None
            Inclusive lower bound on schedule values.
        holidays : iterable of int
            Zero-based calendar day indices for holiday profiles.
        starting_day : int
            Weekday on which the year starts, with Monday as 0 and Sunday as 6.

        Returns
        -------
        eureca_building.schedule.Schedule
        """
        try:
            holidays = tuple(holidays)
        except ValueError:
            raise TypeError(
                f"Schedule {name}, holidays is not a tuple: holidays = {holidays}"
            )
        for day in holidays:
            if not isinstance(day, int) or not 0 <= day <= 364:
                raise TypeError(
                    f"Schedule {name}, holidays list must contain only integers from 0 to 364: holidays = {holidays}"
                )

        if not isinstance(starting_day, int) or not 0 <= starting_day <= 6:
            raise TypeError(
                f"Schedule {name}, starting day must be an int between 0 and 6: starting day = {starting_day}"
            )
        weekly_profile = np.hstack(
            [np.tile(schedule_week_day, 5), schedule_saturday, schedule_sunday]
        )
        repeated_weeks = np.tile(weekly_profile, 54)
        first_sample = starting_day * 24 * CONFIG.ts_per_hour
        end_sample = (starting_day * 24 + 8760) * CONFIG.ts_per_hour
        annual_values = repeated_weeks[first_sample:end_sample]
        if CONFIG.ts_per_hour > 1:
            annual_values = annual_values[:1 - CONFIG.ts_per_hour]
        for day in holidays:
            day_start = day * 24 * CONFIG.ts_per_hour
            day_end = (day + 1) * 24 * CONFIG.ts_per_hour
            holiday_slots = annual_values[day_start:day_end]
            if (
                day == 364
                and day_end > len(annual_values)
                and np.shape(schedule_holiday) == (day_end - day_start,)
            ):
                # The annual subhourly grid retains only the first slot of its last hour.
                holiday_slots[:] = np.asarray(schedule_holiday)[:len(holiday_slots)]
            else:
                holiday_slots[:] = schedule_holiday

        return cls(
            name=name,
            schedule_type=schedule_type,
            schedule=annual_values,
            upper_limit=upper_limit,
            lower_limit=lower_limit,
        )

    @classmethod
    def from_constant_value(
            cls,
            name: str,
            schedule_type: str,
            value: float,
            lower_limit=None,
            upper_limit=None,
    ):
        """Fill the annual schedule with one value.

        Parameters
        ----------
        name : str
            Name used to identify the schedule.
        schedule_type : str
            One of the unit types in schedule_types.
        value : float
            Value repeated at every simulation time step.
        upper_limit : float, default None
            Inclusive upper bound on schedule values.
        lower_limit : float, default None
            Inclusive lower bound on schedule values.

        Returns
        -------
        eureca_building.schedule.Schedule
        """

        annual_values = np.array([value] * 24 * 365 * CONFIG.ts_per_hour)
        if CONFIG.ts_per_hour > 1:
            annual_values = annual_values[:1 - CONFIG.ts_per_hour]
        return cls(
            name=name,
            schedule_type=schedule_type,
            schedule=annual_values,
            upper_limit=upper_limit,
            lower_limit=lower_limit,
        )
