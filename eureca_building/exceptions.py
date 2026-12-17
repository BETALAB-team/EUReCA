"""Compatibility import for building exceptions."""

import sys

from eureca.building import exceptions as _implementation

sys.modules[__name__] = _implementation
