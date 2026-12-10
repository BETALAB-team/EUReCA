"""Characterize configuration lookup and import-time state at f919f5d."""

import os
from pathlib import Path
import subprocess
import sys

import pytest


ROOT = Path(__file__).resolve().parents[2]
CONFIG_FIXTURE = ROOT / "eureca_building" / "config.json"


def run_in_fresh_process(tmp_path, script, *args):
    subprocess.run(
        [sys.executable, "-c", script, str(ROOT), str(CONFIG_FIXTURE), *args],
        cwd=tmp_path,
        env=dict(os.environ, MPLBACKEND="Agg"),
        check=True,
    )


def test_default_config_lookup_uses_working_directory(tmp_path):
    run_in_fresh_process(
        tmp_path,
        """
from pathlib import Path
from shutil import copyfile
import sys

sys.path.insert(0, sys.argv[1])
from eureca_building import config

initial = config.CONFIG
assert initial.name == "Project1"
assert not hasattr(config, "model")
expected_path = Path("eureca_building") / "config.json"
assert Path(config.DEFAULTCONFIG_FILE) == expected_path

# These fallbacks use the working directory rather than the module directory.
for argument in (None, "missing.json"):
    try:
        config.load_config(argument)
    except FileNotFoundError as error:
        assert str(error) == f"Config file {config.DEFAULTCONFIG_FILE} not found"
    else:
        raise AssertionError("Default lookup should fail in an empty working directory")
    assert config.CONFIG is initial
assert not Path("output").exists()

expected_path.parent.mkdir()
copyfile(sys.argv[2], expected_path)
loaded = config.load_config()
assert config.CONFIG is loaded and loaded is not initial
assert loaded.name == "example_model"
assert getattr(config, "model") is loaded["model"]
assert Path("output").is_dir()
""",
    )


@pytest.mark.parametrize("load_before_imports", [True, False])
def test_config_import_order_and_successive_loads(tmp_path, load_before_imports):
    run_in_fresh_process(
        tmp_path,
        """
import importlib
from inspect import signature
import json
from pathlib import Path
import sys

sys.path.insert(0, sys.argv[1])
load_before_imports = sys.argv[3] == "True"
legacy_name, canonical_name = "eureca_building.config", "eureca.config"
names = (legacy_name, canonical_name) if load_before_imports else (canonical_name, legacy_name)
assert all(name not in sys.modules for name in names)
config, alias = map(importlib.import_module, names)
assert config is alias
assert importlib.import_module("eureca_building").config is config
assert importlib.import_module("eureca").config is config
assert config.load_config.__globals__ is vars(alias)

initial = config.CONFIG

def settings(name, steps, start, output_format):
    values = json.loads(Path(sys.argv[2]).read_text(encoding="utf-8"))
    values["model"].update(name=name, **{"Output path": name})
    values["simulation settings"].update({
        "time steps per hour": str(steps),
        "start date": start,
        "Output file format": output_format,
    })
    return values

first_settings = settings("first-output", 2, "01-02 00:00", "csv")
first_settings["first-only"] = {"marker": "retained"}

if not load_before_imports:
    # City imports logging, which opens its file in the current output path.
    Path(initial.output_path).mkdir()
    importlib.import_module("eureca.city.city")

first = config.load_config(first_settings)
assert config.CONFIG is first and first is not initial
old_model = config.model
old_section = getattr(config, "first-only")
assert old_model is first["model"]

city = importlib.import_module("eureca.city.city")
building = importlib.import_module("eureca_building.building")
weather = importlib.import_module("eureca_building.weather")
schedule = importlib.import_module("eureca.building.schedule")
logs = importlib.import_module("eureca_building.logs")
city_defaults = signature(city.City).parameters
building_defaults = signature(building.Building.simulate).parameters
captured = first if load_before_imports else initial

assert city.CONFIG is building.CONFIG is weather.CONFIG is schedule.CONFIG is logs.CONFIG is captured
assert city_defaults["output_folder"].default == captured.output_path
assert signature(city.City.simulate).parameters["output_type"].default == captured.output_file_format
assert building_defaults["t_start"].default == captured.start_time_step
assert building_defaults["t_stop"].default == captured.final_time_step
assert Path(captured.output_path, "logging.log").is_file()

second_path = Path("second.json")
second_path.write_text(
    json.dumps(settings("second-output", 4, "01-03 00:00", "parquet")),
    encoding="utf-8",
)
second = alias.load_config(str(second_path))
assert config.CONFIG is alias.CONFIG is second and second is not first
assert second.ts_per_hour == 4 and first.ts_per_hour == 2 and initial.ts_per_hour == 1
assert config.model is alias.model is second["model"]
assert config.model["name"] == "second-output"
assert old_model["name"] == "first-output"
assert getattr(config, "simulation settings") is second["simulation settings"]
assert "first-only" not in second
assert getattr(config, "first-only") is getattr(alias, "first-only") is old_section
assert old_section["marker"] == "retained"
assert not hasattr(config, "ts_per_hour")

assert city.CONFIG is building.CONFIG is weather.CONFIG is schedule.CONFIG is logs.CONFIG is captured
assert signature(city.City).parameters["output_folder"].default == captured.output_path
assert signature(city.City.simulate).parameters["output_type"].default == captured.output_file_format
assert signature(building.Building.simulate).parameters["t_start"].default == captured.start_time_step
assert not Path(second.output_path, "logging.log").exists()
""",
        str(load_before_imports),
    )
