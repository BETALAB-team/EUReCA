"""Compatibility import for the city HVAC template loader."""

import sys

if __name__ == "__main__":
    from runpy import run_module

    run_module("eureca.city.systems_templates", run_name="__main__")
else:
    from eureca.city import systems_templates as _implementation

    sys.modules[__name__] = _implementation
