"""Compatibility import for the district energy and emissions summary."""

import sys

from eureca.city import _district_summary as _implementation

sys.modules[__name__] = _implementation
