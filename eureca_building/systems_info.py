"""Compatibility import for the system performance tables."""

import sys

from eureca.building.system import systems_info as _implementation

sys.modules[__name__] = _implementation
