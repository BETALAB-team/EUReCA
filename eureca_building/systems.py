"""Compatibility import for the building systems module."""

import sys

from eureca.building.system import systems as _implementation

sys.modules[__name__] = _implementation
