"""Compatibility import for the VDI 6007 calculation helpers."""

import sys

from eureca.building.physics import vdi6007 as _implementation

sys.modules[__name__] = _implementation
