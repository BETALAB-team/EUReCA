"""Compatibility import and module entry point for building weather."""

if __name__ == "__main__":
    from runpy import run_module

    run_module("eureca.building.weather", run_name="__main__", alter_sys=True)
else:
    import sys

    from eureca.building import weather as _implementation

    sys.modules[__name__] = _implementation
