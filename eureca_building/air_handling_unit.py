"""Compatibility import for building air handling and heat recovery units."""

import sys

from eureca.building.system import air_handling_unit as _implementation

sys.modules[__name__] = _implementation
