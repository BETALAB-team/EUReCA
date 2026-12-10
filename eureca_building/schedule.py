"""Compatibility import for building schedules."""

import sys

from eureca.building import schedule as _implementation

sys.modules[__name__] = _implementation
