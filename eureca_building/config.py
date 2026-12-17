"""Compatibility import for simulation configuration."""

import sys

from eureca import config as _implementation

sys.modules[__name__] = _implementation
