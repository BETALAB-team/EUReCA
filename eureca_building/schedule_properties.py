"""Compatibility import for shared building schedule properties."""

import sys

from eureca.building import schedule_properties as _implementation

sys.modules[__name__] = _implementation
