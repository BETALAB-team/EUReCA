"""Setpoints for thermal zone temperature and relative humidity."""

__author__ = "Enrico Prataviera"
__credits__ = ["Enrico Prataviera"]
__license__ = "MIT"
__version__ = "0.1"
__maintainer__ = "Enrico Prataviera"

import logging

import numpy as np

from eureca_building.schedule_properties import setpoint_prop
from eureca_building.schedule import Schedule
from eureca_building.fluids_properties import vapour_properties

from eureca_building.exceptions import (
    SetpointTypeNotAllowed,
)


class Setpoint:
    """A named thermal zone control target."""

    def __init__(
        self,
        name: str,
        setpoint_type: str,
        tag: str = None,
    ):
        """Initialize a setpoint.

        Parameters
        ----------
        name : str
            Name used to identify the setpoint.
        setpoint_type : str
            Control variable, such as temperature or relative humidity.
        tag : str, default None
            Optional label for the setpoint.
        """
        self.name = name
        self.setpoint_type = setpoint_type
        self.tag = tag

    @property
    def setpoint_type(self):
        return self._setpoint_type

    @setpoint_type.setter
    def setpoint_type(self, value):
        try:
            value = str(value)
        except ValueError:
            raise ValueError(f"Setpoint {self.name}, schedule_type is not a str: {value}")
        if value not in setpoint_prop:
            raise SetpointTypeNotAllowed(
                f"Setpoint {self.name}, {value} schedule_type not allowed. Chose from: {setpoint_prop.keys()}")
        self._setpoint_type = value

class SetpointDualBand(Setpoint):
    """A control band defined by lower and upper schedules."""

    def __init__(
        self,
        name: str,
        setpoint_type: str,
        schedule_lower: Schedule,
        schedule_upper: Schedule,
        tag: str = None,
    ):
        """Initialize a band with strictly ordered bounds at each time step.

        Parameters
        ----------
        name : str
            Name used to identify the setpoint.
        setpoint_type : str
            Control variable, such as temperature or relative humidity.
        schedule_lower : eureca_building.schedule.Schedule
            Lower bound for each time step.
        schedule_upper : eureca_building.schedule.Schedule
            Upper bound for each time step.
        tag : str, default None
            Optional label for the setpoint.
        """
        super().__init__(name, setpoint_type, tag)
        self.schedule_lower = schedule_lower
        self.schedule_upper = schedule_upper
        lower_values = self.schedule_lower.schedule
        upper_values = self.schedule_upper.schedule
        if np.any(np.greater_equal(lower_values, upper_values)):
            raise ValueError(f"Setpoint {self.name}, lower schedule higher than upper schedule.")

    @property
    def schedule_lower(self):
        return self._schedule_lower

    @schedule_lower.setter
    def schedule_lower(self, value):
        if not isinstance(value, Schedule):
            raise ValueError(f"Setpoint {self.name}, lower schedule type not Schedule: {type(value)}")
        properties = setpoint_prop[self.setpoint_type]
        lower_limit = properties["limit"][0]
        if np.any(np.less(value.schedule, lower_limit)):
            logging.warning(
                f"Setpoint {self.name}, lower schedule goes below "
                f"{lower_limit} {properties['unit']}"
            )
        self._schedule_lower = value

    @property
    def schedule_upper(self):
        return self._schedule_upper

    @schedule_upper.setter
    def schedule_upper(self, value):
        if not isinstance(value, Schedule):
            raise ValueError(f"Setpoint {self.name}, lower schedule type not Schedule: {type(value)}")
        properties = setpoint_prop[self.setpoint_type]
        upper_limit = properties["limit"][1]
        if np.any(np.greater(value.schedule, upper_limit)):
            logging.warning(
                f"Setpoint {self.name}, lower schedule goes above "
                f"{upper_limit} {properties['unit']}"
            )
        self._schedule_upper = value
