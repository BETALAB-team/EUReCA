"""Compatibility import for the internal load module."""

import sys

from eureca.building.occupant import internal_load as _implementation

sys.modules[__name__] = _implementation
