"""Compatibility import for building constructions."""

import sys

from eureca.building.physics import construction as _implementation

sys.modules[__name__] = _implementation
