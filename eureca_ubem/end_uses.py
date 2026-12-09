"""Compatibility import for district end-use archetypes."""

import sys

from eureca.city import end_uses as _implementation

sys.modules[__name__] = _implementation
