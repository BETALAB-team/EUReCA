"""Compatibility import for building setpoints."""

import sys

from eureca.building import setpoints as _implementation

sys.modules[__name__] = _implementation
