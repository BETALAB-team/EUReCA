"""Compatibility import for the solar thermal collector module."""

import sys

from eureca.building.system import solar_thermal_system as _implementation

sys.modules[__name__] = _implementation
