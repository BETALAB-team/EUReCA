"""Compatibility import for building thermal zones."""

import sys

from eureca.building import thermal_zone as _implementation

sys.modules[__name__] = _implementation
