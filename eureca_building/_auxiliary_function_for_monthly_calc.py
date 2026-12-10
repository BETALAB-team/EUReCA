"""Compatibility import for monthly building physics aggregation."""

import sys

from eureca.building.physics import _auxiliary_function_for_monthly_calc as _implementation

sys.modules[__name__] = _implementation
