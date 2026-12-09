"""Compatibility import for building photovoltaic and battery systems."""

import sys

from eureca.building.system import pv_system as _implementation

sys.modules[__name__] = _implementation
