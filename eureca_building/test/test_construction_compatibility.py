"""Construction compatibility and room-side VDI response tests."""

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from eureca.building.exceptions import (
    MaterialPropertyOutsideBoundaries,
    WrongConstructionType,
)
from eureca.building.physics.construction_dataset import ConstructionDataset
from eureca.building.physics.material import AirGapMaterial, Material
from eureca_building.construction import Construction


WORKBOOK = (
    Path(__file__).resolve().parents[1]
    / "example_scripts"
    / "materials_and_construction_test.xlsx"
)
REL_TOL = 1e-11


@pytest.fixture
def layers():
    return [
        Material("brick", thick=0.12, cond=0.72, spec_heat=840, dens=1800,
                 thermal_absorptance=0.65),
        AirGapMaterial("gap", thick=0.02, thermal_resistance=0.18),
        Material("gypsum", thick=0.015, cond=0.25, spec_heat=1090, dens=950,
                 thermal_absorptance=0.35),
    ]


def test_manual_layers_preserve_order_identity_and_static_properties(layers):
    wall = Construction("manual wall", layers)
    reversed_layers = layers[::-1]
    reversed_wall = Construction("reversed wall", reversed_layers)

    assert wall.materials_list is layers
    assert reversed_wall.materials_list is reversed_layers
    assert wall.number_of_layers == 3
    assert wall.ext_absorptance == 0.65
    assert reversed_wall.ext_absorptance == 0.35
    np.testing.assert_array_equal(wall.thicknesses, [0.12, 0.02, 0.015])
    np.testing.assert_array_equal(reversed_wall.thicknesses, [0.015, 0.02, 0.12])
    np.testing.assert_allclose(
        wall.thermal_resistances, [0.16666666666666666, 0.18, 0.06],
        rtol=REL_TOL, atol=0,
    )
    assert wall._u_value_net == pytest.approx(2.459016393442623, rel=REL_TOL)
    assert wall._u_value == pytest.approx(1.7344946688691996, rel=REL_TOL)
    assert reversed_wall._u_value == pytest.approx(wall._u_value, rel=REL_TOL)


def test_manual_layers_pin_iso_and_vdi_parameters(layers):
    wall = Construction("manual wall", layers)
    reversed_wall = Construction("reversed wall", layers[::-1])

    assert (wall.k_int, wall.k_est, wall.k_mean) == pytest.approx(
        (47190.27010144665, 66908.6209230338, 57049.44551224023), rel=REL_TOL,
    )
    assert (reversed_wall.k_int, reversed_wall.k_est, reversed_wall.k_mean) == pytest.approx(
        (105585.68858865375, 35841.94842229463, 70713.81850547419), rel=REL_TOL,
    )
    np.testing.assert_allclose(
        wall.omega_bt, [3.63610260832152e-05, 1.0388864595204343e-05],
        rtol=REL_TOL, atol=0,
    )
    np.testing.assert_allclose(
        wall._A1n_t2,
        [
            [0.6283268898454853 + 2.127374080872109j, 0.3905068635987079 + 0.16804078166865527j],
            [-2.294649255760644 + 6.918924746365542j, 0.8662483516873893 + 0.7535228306459518j],
        ],
        rtol=REL_TOL, atol=0,
    )
    np.testing.assert_allclose(
        wall._A1n_t7,
        [
            [0.9696049911434835 + 0.6138144483657128j, 0.40534622814284416 + 0.04819356774057178j],
            [-0.1881878379167806 + 2.0408720272314387j, 0.9890576653992931 + 0.21770973920835032j],
        ],
        rtol=REL_TOL, atol=0,
    )
    assert wall._VDI6007_surface_params(12.5, False) == pytest.approx(
        (0.010197177766334308, 644023.6910148143), rel=REL_TOL,
    )
    assert wall._VDI6007_surface_params(12.5, True) == pytest.approx(
        (0.010197177766334308, 1101704.8548214554), rel=REL_TOL,
    )
    assert reversed_wall._VDI6007_surface_params(12.5, True) == pytest.approx(
        (0.003656186409697608, 2076815.1019006993), rel=REL_TOL,
    )


def test_vdi_exposed_masonry_stores_more_heat_than_insulated_masonry():
    insulation = Material("insulation", 0.0615, 0.04, 1400., 10.)
    masonry = Material("masonry", 0.1, 0.51, 1000., 1400.)
    exposed = Construction("exposed", [insulation, masonry])
    covered = Construction("covered", [masonry, insulation])
    assert exposed._u_value == pytest.approx(covered._u_value)
    for attr in ("_A1n_t2", "_A1n_t7"):
        inside = getattr(Construction("inside", [masonry]), attr)
        outside = getattr(Construction("outside", [insulation]), attr)
        np.testing.assert_allclose(getattr(exposed, attr), inside @ outside)
    r_in, c_in = exposed._VDI6007_surface_params(1., True)
    r_out, c_out = covered._VDI6007_surface_params(1., True)
    assert r_in < r_out
    assert c_in > c_out
    assert c_in == pytest.approx(0.1 * 1000 * 1400, rel=0.05)


def test_workbook_preserves_material_references_and_both_creation_paths():
    dataset = ConstructionDataset.read_excel(WORKBOOK)
    wall = dataset.constructions_dict[14]
    partition = dataset.constructions_dict[18]
    roof = dataset.constructions_dict[63]
    ground_floor = dataset.constructions_dict[65]

    assert type(wall) is type(partition) is type(roof) is type(ground_floor) is Construction
    assert len(wall.materials_list) == 5
    for layer, material_id in zip(wall.materials_list, (3, 23, 22, 21, 4)):
        assert layer is dataset.materials_dict[material_id]
    assert type(wall.materials_list[2]) is AirGapMaterial
    assert partition.materials_list[0] is partition.materials_list[2] is dataset.materials_dict[14]
    assert wall._u_value == pytest.approx(1.0549791820486083, rel=REL_TOL)
    assert (wall.k_int, wall.k_est, wall.k_mean) == pytest.approx(
        (66213.61902135333, 65884.33907396045, 66048.97904765689), rel=REL_TOL,
    )
    assert wall._VDI6007_surface_params(12.5, True) == pytest.approx(
        (0.013715681194074084, 3057420.370414275), rel=REL_TOL,
    )
    equivalent, = roof.materials_list
    assert type(equivalent) is Material
    assert equivalent.dens == 622.0
    assert all(equivalent is not material for material in dataset.materials_dict.values())
    assert roof._u_value == pytest.approx(2.6, rel=REL_TOL)
    assert ground_floor._u_value == pytest.approx(2.03, rel=REL_TOL)


def test_from_u_value_preserves_weight_and_ground_floor_correction():
    wall = Construction.from_U_value("equivalent wall", 0.7, weight_class="Heavy")
    floor = Construction.from_U_value("equivalent floor", 0.7, construction_type="GroundFloor")

    assert wall.materials_list[0].dens == 1226.0
    assert wall.materials_list[0].thick == 0.3
    assert wall._u_value == pytest.approx(0.7, rel=REL_TOL)
    assert floor._u_value == pytest.approx(0.49, rel=REL_TOL)
    assert (floor.k_int, floor.k_est, floor.k_mean) == pytest.approx(
        (55800.536945742075, 40398.76649225906, 48099.65171900057), rel=REL_TOL,
    )


def test_vdi_area_edge_behavior(layers):
    wall = Construction("manual wall", layers)

    # These are legacy input behaviors, including the zero-area substitution.
    assert wall._VDI6007_surface_params(0.0, False) == pytest.approx(
        (1274647.2207917885, 0.005152189528118514), rel=REL_TOL,
    )
    assert wall._VDI6007_surface_params(-12.5, False) == pytest.approx(
        (-0.010197177766334308, -644023.6910148143), rel=REL_TOL,
    )
    with pytest.raises(TypeError, match="input sup is not a float"):
        wall._VDI6007_surface_params(12, False)
    with pytest.raises(TypeError, match="input asim is not a boolean"):
        wall._VDI6007_surface_params(12.5, 1)


def test_zero_thickness_layer_warns_and_leaves_nonfinite_vdi_parameters():
    zero = Material("zero thickness", thick=0.0, cond=1.0, spec_heat=800, dens=2000)
    solid = Material("solid", thick=0.1, cond=1.0, spec_heat=800, dens=2000)

    with np.errstate(invalid="warn"), pytest.warns(RuntimeWarning, match="invalid value"):
        wall = Construction("zero thickness layer", [zero, solid])

    assert wall._u_value == pytest.approx(3.7054860442733397, rel=REL_TOL)
    assert np.isfinite(wall.k_int)
    assert np.isnan(wall._A1n_t2).all()
    assert np.isnan(wall._A1n_t7).all()


def test_construction_input_errors_and_known_string_failure(layers):
    with pytest.raises(WrongConstructionType, match="construction type invalid"):
        Construction("bad type", layers, construction_type="invalid")
    with pytest.raises(TypeError, match="must be a list of Materials or AirGapMaterial"):
        Construction("bad layer", [SimpleNamespace(name="not a material")])
    with pytest.raises(AttributeError, match="has no attribute 'name'"):
        Construction("unnamed bad layer", [object()])
    with pytest.raises(IndexError):
        Construction("empty layers", [])
    with pytest.raises(KeyError, match="invalid"):
        Construction.from_U_value("bad weight", 0.7, weight_class="invalid")
    with pytest.raises(ZeroDivisionError):
        Construction.from_U_value("zero U", 0.0)
    with pytest.raises(MaterialPropertyOutsideBoundaries, match="conductivity"):
        Construction.from_U_value("negative U", -1.0)
    with pytest.raises(AttributeError, match="has no attribute 'U'"):
        str(Construction("string representation", layers))
