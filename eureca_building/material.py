"""Compatibility import for building material properties."""

import sys

from eureca.building.physics import material as _implementation

sys.modules[__name__] = _implementation
