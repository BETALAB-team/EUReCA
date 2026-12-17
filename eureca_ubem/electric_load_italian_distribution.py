"""Compatibility import for Italian household appliance loads."""

import sys

from eureca.building.occupant import electric_load_italian_distribution as _implementation

sys.modules[__name__] = _implementation
