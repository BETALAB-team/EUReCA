"""Compatibility import for building surfaces."""

import sys

from eureca.building.geometry import surface as _implementation

sys.modules[__name__] = _implementation
