"""Compatibility import for building physics units and validation limits."""

import sys

from eureca.building.physics import units as _implementation

sys.modules[__name__] = _implementation
