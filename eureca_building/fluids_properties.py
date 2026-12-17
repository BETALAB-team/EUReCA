"""Compatibility import for fluid and fuel properties."""

import sys

from eureca.building.physics import fluids_properties as _implementation

sys.modules[__name__] = _implementation
