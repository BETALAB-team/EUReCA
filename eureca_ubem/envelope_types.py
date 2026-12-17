"""Compatibility import for district envelope archetypes."""

import sys

from eureca.city import envelope_types as _implementation

sys.modules[__name__] = _implementation
