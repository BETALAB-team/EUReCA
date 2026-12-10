"""Compatibility import for the Building model."""

import sys

from eureca.building import building as _implementation

sys.modules[__name__] = _implementation
