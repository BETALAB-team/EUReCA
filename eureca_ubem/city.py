"""Compatibility import for the city simulation module."""

import sys

from eureca.city import city as _implementation

sys.modules[__name__] = _implementation
