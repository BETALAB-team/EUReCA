"""Compatibility import for simulation logging."""

import sys

from eureca import logs as _implementation

sys.modules[__name__] = _implementation
