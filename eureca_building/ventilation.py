"""Compatibility import for building ventilation."""

import sys

from eureca.building import ventilation as _implementation

sys.modules[__name__] = _implementation
