import importlib
from pathlib import Path
import subprocess
import sys

import pytest


ROOT = Path(__file__).resolve().parents[2]


def test_schedule_properties_share_mutable_state_with_direct_consumers():
    properties = importlib.import_module("eureca.building.schedule_properties")
    assert importlib.import_module("eureca_building.schedule_properties") is properties
    bindings = (
        ("schedule_types", ("unit_type",), "eureca.building.schedule"),
        ("setpoint_prop", ("temperature", "limit"), "eureca.building.setpoints"),
        ("internal_loads_prop", ("people", "fraction_latent"), "eureca.building.occupant.internal_load"),
        ("ventilation_prop", ("mechanical", "unit"), "eureca_building.ventilation",
         "eureca.building.system.air_handling_unit"),
        ("domestic_hot_water_prop", ("DHWcalc_uses", "small_drawoff", "temporal_distribution"),
         "eureca.building.occupant.domestic_hot_water"),
    )
    for symbol, path, *consumer_names in bindings:
        shared = getattr(properties, symbol)
        views = [getattr(importlib.import_module(name), symbol) for name in consumer_names]
        assert all(view is shared for view in views)
        for key in path:
            shared = shared[key]
            views = [view[key] for view in views]
            assert all(view is shared for view in views)

        original = shared[0]
        replacement = "compatibility fixture" if isinstance(original, str) else original + 0.125
        try:
            shared[0] = replacement
            assert all(view[0] == replacement for view in views)
        finally:
            shared[0] = original
        assert all(view[0] == original for view in views)


@pytest.mark.parametrize("legacy_first", [False, True])
def test_legacy_and_domain_imports_share_modules(tmp_path, legacy_first):
    script = """
import importlib
from io import BytesIO
import pickle
import sys

from eureca_building.config import CONFIG

CONFIG.output_path = sys.argv[1]
legacy_exceptions_name = "eureca_building.exceptions"
canonical_exceptions_name = "eureca.building.exceptions"
exception_imports = (legacy_exceptions_name, canonical_exceptions_name)
if sys.argv[2] != "True":
    exception_imports = exception_imports[::-1]
assert all(name not in sys.modules for name in exception_imports)
first, second = map(importlib.import_module, exception_imports)
assert first is second
legacy_exceptions = importlib.import_module(legacy_exceptions_name)
canonical_exceptions = importlib.import_module(canonical_exceptions_name)
assert importlib.import_module("eureca_building").exceptions is canonical_exceptions
for name, exception_type in vars(canonical_exceptions).items():
    if not isinstance(exception_type, type) or not issubclass(exception_type, Exception):
        continue
    assert getattr(legacy_exceptions, name) is exception_type
    old_reference = f"c{legacy_exceptions_name}\\n{name}\\n.".encode("ascii")
    assert pickle.loads(old_reference) is exception_type
    if issubclass(exception_type, canonical_exceptions.PropertyOutsideBoundaries):
        instance = exception_type("wall", "thickness", [0.0, 1.0], "m", 2.0)
    else:
        instance = exception_type("example")
    try:
        raise instance
    except getattr(legacy_exceptions, name) as caught:
        assert caught is instance
    restored = pickle.loads(pickle.dumps(instance))
    assert type(restored) is exception_type
    assert restored.args == instance.args
    assert vars(restored) == vars(instance)
assert canonical_exceptions.MaterialPropertyOutsideBoundaries.__bases__ == (
    canonical_exceptions.PropertyOutsideBoundaries,
)
try:
    raise canonical_exceptions.MaterialPropertyOutsideBoundaries("wall", "thickness")
except legacy_exceptions.PropertyOutsideBoundaries as caught:
    assert caught.args == ("wall", "thickness", None, None, None)

pairs = [
    (
        "eureca_building._auxiliary_function_for_monthly_calc",
        "eureca.building.physics._auxiliary_function_for_monthly_calc",
        "get_monthly_value_from_annual_vector",
    ),
    (
        "eureca_building.schedule_properties",
        "eureca.building.schedule_properties",
        "schedule_types",
    ),
    ("eureca_building.schedule", "eureca.building.schedule", "Schedule"),
    ("eureca_building.units", "eureca.building.physics.units", "units"),
    ("eureca_building.fluids_properties", "eureca.building.physics.fluids_properties", "air_properties"),
    ("eureca_building.setpoints", "eureca.building.setpoints", "SetpointDualBand"),
    ("eureca_building._geometry_auxiliary_functions", "eureca.building.geometry.polygons", "polygon_area"),
    ("eureca_building._VDI6007_auxiliary_functions", "eureca.building.physics.vdi6007", "tri2star"),
    ("eureca_building.material", "eureca.building.physics.material", "Material"),
    ("eureca_building.window", "eureca.building.physics.window", "SimpleWindow"),
    ("eureca_building.construction", "eureca.building.physics.construction", "Construction"),
    ("eureca_building.construction_dataset", "eureca.building.physics.construction_dataset", "ConstructionDataset"),
    ("eureca_building.surface", "eureca.building.geometry.surface", "Surface"),
    ("eureca_building.weather", "eureca.building.weather", "WeatherFile"),
    ("eureca_building.ventilation", "eureca.building.ventilation", "NaturalVentilation"),
    ("eureca_building.air_handling_unit", "eureca.building.system.air_handling_unit", "AirHandlingUnit"),
    ("eureca_building.pv_system", "eureca.building.system.pv_system", "PV_system"),
    ("eureca_building.domestic_hot_water", "eureca.building.occupant.domestic_hot_water", "DomesticHotWater"),
    ("eureca_building.internal_load", "eureca.building.occupant.internal_load", "People"),
    ("eureca_building.thermal_zone", "eureca.building.thermal_zone", "ThermalZone"),
    ("eureca_building.systems_info", "eureca.building.system.systems_info", "systems_info"),
    ("eureca_building.solar_thermal_system", "eureca.building.system.solar_thermal_system", "SolarThermal_Collector"),
    ("eureca_building.systems", "eureca.building.system.systems", "System"),
    ("eureca_building.building", "eureca.building.building", "Building"),
    ("eureca_ubem.systems_templates", "eureca.city.systems_templates", "load_system_templates"),
    ("eureca_ubem.envelope_types", "eureca.city.envelope_types", "EnvelopeType"),
    ("eureca_ubem.end_uses", "eureca.city.end_uses", "EndUse"),
    ("eureca_ubem.city", "eureca.city.city", "City"),
]
for legacy, canonical, class_name in pairs:
    first, second = (legacy, canonical) if sys.argv[2] == "True" else (canonical, legacy)
    assert first not in sys.modules and second not in sys.modules
    original = importlib.import_module(first)
    assert importlib.import_module(second) is original
    assert getattr(importlib.import_module(legacy.rpartition(".")[0]), legacy.rpartition(".")[2]) is original
    expected = getattr(original, class_name)
    if callable(expected):
        assert pickle.loads(pickle.dumps(expected)) is expected
    # Protocol 0 GLOBAL uses the legacy import string stored in older pickles.
    old_reference = f"c{legacy}\\n{class_name}\\n.".encode("ascii")
    assert pickle.Unpickler(BytesIO(old_reference)).load() is expected

monthly = importlib.import_module("eureca.building.physics._auxiliary_function_for_monthly_calc")
assert monthly.CONFIG is CONFIG
for consumer in ("building", "thermal_zone", "weather"):
    module = importlib.import_module(f"eureca_building.{consumer}")
    assert module.get_monthly_value_from_annual_vector is monthly.get_monthly_value_from_annual_vector

schedule = importlib.import_module("eureca.building.schedule")
schedule_properties = importlib.import_module("eureca_building.schedule_properties")
assert schedule.CONFIG is CONFIG
assert schedule.schedule_types is schedule_properties.schedule_types
assert schedule.schedule_types["unit_type"] is schedule_properties.schedule_types["unit_type"]
for consumer in (
    "eureca.city.end_uses",
    "eureca.building.occupant.domestic_hot_water",
    "eureca.building.occupant.internal_load",
    "eureca.building.system.air_handling_unit",
    "eureca_building.setpoints",
    "eureca_building.ventilation",
):
    assert importlib.import_module(consumer).Schedule is schedule.Schedule

setpoints = importlib.import_module("eureca.building.setpoints")
assert setpoints.Schedule is schedule.Schedule
assert setpoints.setpoint_prop is schedule_properties.setpoint_prop
assert setpoints.vapour_properties is importlib.import_module("eureca.building.physics.fluids_properties").vapour_properties
assert importlib.import_module("eureca_building.thermal_zone").Setpoint is setpoints.Setpoint
assert importlib.import_module("eureca.city.end_uses").SetpointDualBand is setpoints.SetpointDualBand
assert pickle.loads(b"ceureca_building.setpoints\\nSetpoint\\n.") is setpoints.Setpoint

legacy_systems = importlib.import_module("eureca_building.systems")
canonical_systems = importlib.import_module("eureca.building.system.systems")
assert legacy_systems.hvac_heating_systems_classes is canonical_systems.hvac_heating_systems_classes
building = importlib.import_module("eureca.building.building")
assert building.CONFIG is CONFIG
assert building.System is canonical_systems.System
assert building.hvac_heating_systems_classes is canonical_systems.hvac_heating_systems_classes
assert building.hvac_cooling_systems_classes is canonical_systems.hvac_cooling_systems_classes
assert importlib.import_module("eureca.city.city").Building is building.Building
assert canonical_systems.systems_info is importlib.import_module("eureca_building.systems_info").systems_info
assert canonical_systems.SolarThermal_Collector is importlib.import_module(
    "eureca_building.solar_thermal_system"
).SolarThermal_Collector
assert importlib.import_module("eureca.city.city").CONFIG is CONFIG
polygons = importlib.import_module("eureca.building.geometry.polygons")
assert importlib.import_module("eureca_building.surface").polygon_area is polygons.polygon_area
assert importlib.import_module("eureca.city.city").normal_versor_2 is polygons.normal_versor_2
vdi6007 = importlib.import_module("eureca.building.physics.vdi6007")
zone = importlib.import_module("eureca.building.thermal_zone")
assert zone.CONFIG is CONFIG
assert importlib.import_module("eureca_building.building").ThermalZone is zone.ThermalZone
assert importlib.import_module("eureca.city.city").ThermalZone is zone.ThermalZone
for name in ("impedence_parallel", "tri2star", "long_wave_radiation", "loadHK"):
    assert getattr(zone, name) is getattr(vdi6007, name)
dhw = importlib.import_module("eureca.building.occupant.domestic_hot_water")
assert dhw.CONFIG is CONFIG
assert zone.DomesticHotWater is dhw.DomesticHotWater
assert importlib.import_module("eureca_ubem.end_uses").DomesticHotWater is dhw.DomesticHotWater
material = importlib.import_module("eureca.building.physics.material")
construction = importlib.import_module("eureca.building.physics.construction")
legacy_construction = importlib.import_module("eureca_building.construction")
assert importlib.import_module("eureca_building.surface").Construction is construction.Construction
assert legacy_construction.Construction.tot_heat_trans_coef is construction.Construction.tot_heat_trans_coef
assert construction.Material is material.Material
assert construction.AirGapMaterial is material.AirGapMaterial
assert pickle.loads(b"ceureca_building.material\\nAirGapMaterial\\n.") is material.AirGapMaterial
window = importlib.import_module("eureca.building.physics.window")
surface = importlib.import_module("eureca.building.geometry.surface")
assert surface.CONFIG is CONFIG
assert surface.SimpleWindow is window.SimpleWindow
assert zone.Surface is importlib.import_module("eureca_building.ventilation").Surface is surface.Surface
assert zone.SurfaceInternalMass is surface.SurfaceInternalMass
city = importlib.import_module("eureca.city.city")
assert city.Surface is surface.Surface and city.SurfaceInternalMass is surface.SurfaceInternalMass
assert pickle.loads(b"ceureca_building.surface\\nSurfaceInternalMass\\n.") is surface.SurfaceInternalMass
dataset = importlib.import_module("eureca.building.physics.construction_dataset")
assert dataset.SimpleWindow is window.SimpleWindow
assert dataset.Material is material.Material
assert dataset.AirGapMaterial is material.AirGapMaterial
assert dataset.Construction is construction.Construction
assert importlib.import_module("eureca_ubem.envelope_types").ConstructionDataset is dataset.ConstructionDataset
ahu = importlib.import_module("eureca.building.system.air_handling_unit")
assert zone.AirHandlingUnit is ahu.AirHandlingUnit
assert zone.HeatRecoveryUnit is ahu.HeatRecoveryUnit
assert importlib.import_module("eureca.city.city").AirHandlingUnit is ahu.AirHandlingUnit
assert pickle.loads(b"ceureca_building.air_handling_unit\\nHeatRecoveryUnit\\n.") is ahu.HeatRecoveryUnit
fluids = importlib.import_module("eureca.building.physics.fluids_properties")
ventilation = importlib.import_module("eureca.building.ventilation")
assert ventilation.Schedule is schedule.Schedule
assert ventilation.ventilation_prop is schedule_properties.ventilation_prop is ahu.ventilation_prop
assert ventilation.Surface is surface.Surface
assert zone.NaturalVentilation is ventilation.NaturalVentilation
assert zone.Infiltration is ventilation.Infiltration
assert ahu.MechanicalVentilation is ventilation.MechanicalVentilation
end_use = importlib.import_module("eureca.city.end_uses")
assert end_use.Infiltration is ventilation.Infiltration
assert end_use.MechanicalVentilation is ventilation.MechanicalVentilation
for class_name in ("Ventilation", "Infiltration", "MechanicalVentilation"):
    old_reference = f"ceureca_building.ventilation\\n{class_name}\\n.".encode("ascii")
    assert pickle.loads(old_reference) is getattr(ventilation, class_name)
assert ventilation.air_properties is zone.air_properties is ahu.air_properties is fluids.air_properties
assert dhw.water_properties is canonical_systems.water_properties is fluids.water_properties
assert zone.vapour_properties is ahu.vapour_properties is fluids.vapour_properties
assert canonical_systems.fuels_pci is fluids.fuels_pci
legacy_fluids = importlib.import_module("eureca_building.fluids_properties")
from unittest.mock import patch
with patch.dict(legacy_fluids.air_properties, {"density": 1.25}):
    assert ventilation.air_properties["density"] == fluids.air_properties["density"] == 1.25
building_units = importlib.import_module("eureca.building.physics.units")
legacy_units = importlib.import_module("eureca_building.units")
assert construction.units is material.units is window.units is building_units.units
assert material.material_limits is building_units.material_limits
assert window.window_material_limits is building_units.window_material_limits
with patch.dict(legacy_units.units, {"length": "[test length]"}):
    assert material.units["length"] == construction.units["length"] == "[test length]"
with patch.dict(legacy_units.material_limits, {"thickness": [0., .2]}):
    assert material.material_limits["thickness"] == [0., .2]
with patch.dict(legacy_units.window_material_limits, {"window_u_value": [.2, 4.]}):
    assert window.window_material_limits["window_u_value"] == [.2, 4.]
weather = importlib.import_module("eureca.building.weather")
assert weather.CONFIG is CONFIG
assert weather.get_monthly_value_from_annual_vector is monthly.get_monthly_value_from_annual_vector
for consumer in (
    "eureca_building.building",
    "eureca_building.thermal_zone",
    "eureca_building.ventilation",
    "eureca.building.system.air_handling_unit",
    "eureca.building.system.pv_system",
    "eureca.building.system.solar_thermal_system",
    "eureca.city.city",
):
    assert importlib.import_module(consumer).WeatherFile is weather.WeatherFile

pv = importlib.import_module("eureca.building.system.pv_system")
legacy_pv = importlib.import_module("eureca_building.pv_system")
assert pv.CONFIG is CONFIG
assert importlib.import_module("eureca_building.building").PV_system is pv.PV_system
assert importlib.import_module("eureca.city.city").PV_system is pv.PV_system
replacement_config = object()
with patch.object(legacy_pv, "CONFIG", replacement_config):
    assert pv.CONFIG is replacement_config
templates = importlib.import_module("eureca.city.systems_templates")
legacy_templates = importlib.import_module("eureca_ubem.systems_templates")
assert templates.CONFIG is CONFIG
assert importlib.import_module("eureca.city.city").load_system_templates is templates.load_system_templates
assert templates.HeatingFromParams is canonical_systems.HeatingFromParams
assert templates.CoolingFromParams is canonical_systems.CoolingFromParams
for name in ("hvac_heating_systems_classes", "hvac_cooling_systems_classes"):
    registry = getattr(legacy_templates, name)
    assert registry is getattr(templates, name) is getattr(canonical_systems, name)
    with patch.dict(registry, {"fixture": object}):
        assert getattr(canonical_systems, name)["fixture"] is object
envelopes = importlib.import_module("eureca.city.envelope_types")
assert importlib.import_module("eureca.city.city").load_envelopes is envelopes.load_envelopes
assert envelopes.ConstructionDataset is dataset.ConstructionDataset
assert envelopes.Construction is construction.Construction
assert envelopes.SimpleWindow is window.SimpleWindow
end_uses = importlib.import_module("eureca.city.end_uses")
legacy_end_uses = importlib.import_module("eureca_ubem.end_uses")
assert end_uses.CONFIG is CONFIG
assert end_uses.np.random is legacy_end_uses.np.random is dhw.np.random
assert importlib.import_module("eureca.city.city").load_schedules is end_uses.load_schedules
assert end_uses.DomesticHotWater is dhw.DomesticHotWater
with patch.object(legacy_end_uses, "CONFIG", replacement_config):
    assert end_uses.CONFIG is replacement_config
"""
    subprocess.run(
        [sys.executable, "-c", script, str(tmp_path), str(legacy_first)],
        cwd=ROOT,
        check=True,
    )
