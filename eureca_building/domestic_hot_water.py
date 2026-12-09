"""Compatibility import for occupant domestic hot water demand."""

import sys

from eureca.building.occupant import domestic_hot_water as _implementation

sys.modules[__name__] = _implementation
