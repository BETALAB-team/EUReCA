"""Compatibility import for the polygon geometry helpers."""

import sys

from eureca.building.geometry import polygons as _implementation

sys.modules[__name__] = _implementation
