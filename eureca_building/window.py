"""Compatibility import for glazing thermal and solar properties."""

import sys

from eureca.building.physics import window as _implementation

sys.modules[__name__] = _implementation
