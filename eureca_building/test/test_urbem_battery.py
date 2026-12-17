"""Regression coverage for URBEM assembly selection and zero-sized batteries."""
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest


def test_urbem_interiors_use_symmetric_assemblies(tmp_path, monkeypatch):
    from eureca.config import CONFIG
    monkeypatch.setattr(CONFIG, "output_path", str(tmp_path))
    from eureca.city.envelope_types import load_envelopes

    path = Path(__file__).resolve().parents[2] / "examples/datasets/envelopes/URBEM_archetypes_EURECA.xlsx"
    envelopes = load_envelopes(str(path))
    assert len(envelopes) == 93
    for name, envelope in envelopes.items():
        assert envelope.external_wall.construction_type == "ExtWall"
        assert envelope.external_wall.name == name + "_wall_Asim"
        assert envelope.interior_wall.construction_type == "IntWall"
        assert envelope.interior_wall.name == name + "_wall_Sim"
        assert envelope.ground_floor.construction_type == "GroundFloor"
        assert envelope.ground_floor.name == name + "_floor_Asim"
        assert envelope.interior_ceiling.construction_type == "IntCeiling"
        assert envelope.interior_ceiling.name == name + "_floor_Sim"
        assert envelope.interior_floor.construction_type == "IntFloor"
        assert envelope.interior_floor.materials_list == envelope.interior_ceiling.materials_list[::-1]


@pytest.mark.parametrize("count", [0, 1, 2])
def test_urbem_requires_unique_match(count, tmp_path, monkeypatch):
    import pandas as pd
    from eureca.config import CONFIG
    monkeypatch.setattr(CONFIG, "output_path", str(tmp_path))
    from eureca.city import envelope_types as module
    from eureca.building.physics.construction import Construction

    ground = Construction.from_U_value("test_floor_Asim", 1., construction_type="GroundFloor")
    assemblies = {1: ground, 2: Construction.from_U_value("explicit", 1., construction_type="IntCeiling")}
    for i in range(count):
        assemblies[20+i] = Construction.from_U_value("test_floor_Sim", 1., construction_type="IntCeiling")
    assemblies[3] = Construction.from_U_value("test_wall_Asim", 1., construction_type="ExtWall")
    assemblies[4] = Construction.from_U_value("partition", 1., construction_type="IntWall")
    assemblies[5] = Construction.from_U_value("test_wall_Sim", 1., construction_type="ExtWall")
    for i in range(count):
        assemblies[30+i] = Construction.from_U_value("test_wall_Sim", 1., construction_type="IntWall")
    dataset = SimpleNamespace(constructions_dict=assemblies, windows_dict={0: object()})
    monkeypatch.setattr(module.ConstructionDataset, "read_excel", lambda path: dataset)
    row = dict(name="test", GroundFloor=1, Roof=1, ExtWall=3, Window=0)
    for reference in (1, 2):
        data = pd.DataFrame([dict(row, IntCeiling=reference, IntWall=reference+2)])
        monkeypatch.setattr(module.pd, "read_excel", lambda *args, **kwargs: data)
        envelope = module.load_envelopes("test.xlsx")["test"]
        expected = 20 if count == 1 and reference == 1 else reference
        assert envelope.interior_ceiling is assemblies[expected]
        assert envelope.ground_floor is ground
        assert envelope.external_wall is assemblies[3]
        expected_wall = 30 if count == 1 and reference == 1 else reference+2
        assert envelope.interior_wall is assemblies[expected_wall]


@pytest.mark.parametrize("compiled", [False, True])
def test_zero_capacity_bypasses_storage(compiled):
    from eureca.building.system.pv_system import PV_system

    pv = PV_system.__new__(PV_system)
    pv.Battery()
    demand = np.tile([5., 0., 2., 4.], 24)
    production = np.tile([1., 9., 2., 6.], 24)
    with np.errstate(divide="raise", invalid="raise"):
        if compiled:
            annual = pytest.importorskip("eureca.building._annual")
            result = annual.battery(pv, demand, production)
        else:
            result = pv.Battery_charge(demand, production)
    state, incoming, outgoing, export, imports, direct = result
    assert pv.battery_parameters["capacity"] == 0.
    for values in (state, incoming, outgoing):
        np.testing.assert_array_equal(values, np.zeros_like(demand))
    np.testing.assert_array_equal(direct, np.minimum(demand, production))
    np.testing.assert_array_equal(direct + export, production)
    np.testing.assert_array_equal(direct + imports, demand)


def test_positive_capacity_dispatch_matches_python(monkeypatch):
    from eureca.building.system import pv_system
    annual = pytest.importorskip("eureca.building._annual")
    monkeypatch.setattr(pv_system, "CONFIG", SimpleNamespace(ts_per_hour=1))
    pv = pv_system.PV_system.__new__(pv_system.PV_system)
    pv.Battery()
    demand = np.full(96, 10.)
    production = np.tile([0., 15., 0., 1.], 24)
    reference = pv.Battery_charge(demand, production)
    assert pv.battery_parameters["capacity"] > 0
    np.testing.assert_allclose(annual.battery(pv, demand, production), reference)
