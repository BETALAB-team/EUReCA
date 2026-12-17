"""Compatibility import for the construction workbook loader."""

import sys

from eureca.building.physics import construction_dataset as _implementation

sys.modules[__name__] = _implementation
