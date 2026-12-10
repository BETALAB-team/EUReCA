"""Compatibility entry point for the legacy district simulation integration."""

if __name__ == "eureca_ubem.Input.simulation":
    import sys

    from eureca.city import simulation as _implementation

    sys.modules[__name__] = _implementation
else:
    from pathlib import Path
    from runpy import run_module, run_path

    # Direct checkout execution has to work before the project is on sys.path.
    _project_root = Path(__file__).absolute().parent.parent.parent
    _checkout_launcher = _project_root / "eureca" / "city" / "simulation.py"
    _launcher_globals = {"_legacy_script_file": __file__}
    if _checkout_launcher.is_file():
        _result = run_path(str(_checkout_launcher), init_globals=_launcher_globals, run_name=__name__)
    else:
        _result = run_module("eureca.city.simulation", init_globals=_launcher_globals, run_name=__name__)
    globals().update({name: value for name, value in _result.items() if not name.startswith("__")})
