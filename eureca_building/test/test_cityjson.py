import json
from pathlib import Path

import numpy as np
import pytest


INPUTS = Path(__file__).resolve().parents[2] / "examples" / "district" / "inputs"


def test_cityjson_cube_matches_geojson(tmp_path, monkeypatch):
    from eureca_building.config import CONFIG

    monkeypatch.setattr(CONFIG, "output_path", str(tmp_path))
    from eureca_ubem.city import City

    origin = (726000, 5032600, 0)
    side_length = 16.5
    floors = 5
    attributes = {
        "Envelope": "1981-1990",
        "End Use": "services",
        "Heating System": "Traditional Gas Boiler, Centralized, Low Temp Radiator",
        "Cooling System": "A-A split",
        "Solar technologies": "",
    }
    cityjson = {
        "type": "CityJSON",
        "version": "1.1",
        "transform": {"scale": [0.5, 0.5, 0.5], "translate": origin},
        "metadata": {"referenceSystem": "https://www.opengis.net/def/crs/EPSG/0/32632"},
        "vertices": [
            [0, 0, 0], [33, 0, 0], [33, 33, 0], [0, 33, 0],
            [0, 0, 33], [33, 0, 33], [33, 33, 33], [0, 33, 33],
        ],
        "CityObjects": {
            "1": {
                "type": "Building",
                "attributes": attributes,
                "geometry": [{
                    "type": "MultiSurface",
                    "lod": "2",
                    "boundaries": [
                        [[3, 2, 1, 0]], [[4, 5, 6, 7]], [[0, 1, 5, 4]],
                        [[1, 2, 6, 5]], [[2, 3, 7, 6]], [[3, 0, 4, 7]],
                    ],
                }],
            },
        },
    }
    footprint = [
        [origin[0] + x, origin[1] + y]
        for x, y in ((0, 0), (side_length, 0), (side_length, side_length),
                     (0, side_length), (0, 0))
    ]
    geojson = {
        "type": "FeatureCollection",
        "crs": {"type": "name", "properties": {"name": "urn:ogc:def:crs:EPSG::32632"}},
        "features": [{
            "type": "Feature",
            "properties": {**attributes, "id": 1, "Name": "1", "Height": side_length, "Floors": floors},
            "geometry": {"type": "Polygon", "coordinates": [footprint]},
        }],
    }

    def load_city(name, contents):
        path = tmp_path / name
        path.write_text(json.dumps(contents), encoding="utf-8")
        return City(
            city_model=str(path),
            epw_weather_file=str(INPUTS / "ITA_Venezia-Tessera.161050_IGDG.epw"),
            end_uses_types_file=str(INPUTS / "Schedules_total.xlsx"),
            envelope_types_file=str(INPUTS / "Materials.xlsx"),
            systems_templates_file=str(INPUTS / "systems.xlsx"),
            shading_calculation=False,
            building_model="1C",
            output_folder=str(tmp_path / path.stem),
        )

    city = load_city("cube.json", cityjson)
    reference = load_city("footprint.geojson", geojson)
    for model in (city, reference):
        assert list(model.buildings_objects) == ["1"]
        zone, = model.buildings_objects["1"]._thermal_zones_list
        assert zone._net_floor_area == pytest.approx(side_length ** 2 * floors)
        assert zone._volume == pytest.approx(side_length ** 3)
        exterior = [surface for surface in zone._surface_list
                    if surface.surface_type in ("GroundFloor", "Roof", "ExtWall")]
        assert sorted(surface.surface_type for surface in exterior) == [
            "ExtWall", "ExtWall", "ExtWall", "ExtWall", "GroundFloor", "Roof",
        ]
        assert all(surface._area == pytest.approx(side_length ** 2) for surface in exterior)
        vertices = np.concatenate([surface._vertices for surface in exterior])
        np.testing.assert_allclose(vertices.min(axis=0), origin, rtol=0, atol=1e-8)
        np.testing.assert_allclose(vertices.max(axis=0), np.array(origin) + side_length,
                                   rtol=0, atol=1e-8)
    assert city.output_geojson.geometry.iloc[0].equals(reference.output_geojson.geometry.iloc[0])

    geojson["features"][0]["properties"]["NetFloorArea"] = 770.0
    adjusted = load_city("heated.geojson", geojson)
    heated, = adjusted.buildings_objects["1"]._thermal_zones_list
    assert heated._net_floor_area == pytest.approx(770)
    assert heated.number_of_units == 10
    assert heated._volume == pytest.approx(zone._volume)
    np.testing.assert_allclose([s._area for s in heated._surface_list],
                               [s._area for s in zone._surface_list])

    geojson["features"][0]["properties"].update(WindowToWallRatio=.25, FacadeAreaCoeff=.8)
    facade = load_city("facade.geojson", geojson)
    changed, = facade.buildings_objects["1"]._thermal_zones_list
    assert changed._volume == pytest.approx(heated._volume)
    assert changed._net_floor_area == pytest.approx(heated._net_floor_area)
    for old, new in zip(heated._surface_list, changed._surface_list):
        if old.surface_type == "ExtWall":
            assert old._wwr == pytest.approx(.125)
            assert new._area == pytest.approx(.8 * old._area)
            assert new._glazed_area == pytest.approx(.25 * new._area)
        else:
            assert new._area == pytest.approx(old._area)

    geojson["features"][0]["properties"].update(
        GroundFloorFactor=.5, GroundDepth_m=2., AdditionalHeatLoss_W_K=30.)
    boundary = load_city("boundary.geojson", geojson)
    z, = boundary.buildings_objects["1"]._thermal_zones_list
    assert z.ground_temperature[0] == pytest.approx(7.54)
    assert z.ground_temperature[-1] == pytest.approx(10.61)
    assert changed.ground_temperature is None and changed.extra_heat_loss == 0
    assert z.extra_heat_loss == 30
    floor, = [s for s in z._surface_list if s.surface_type == "GroundFloor"]
    assert floor.construction._u_value * floor.construction.thermal_resistance == pytest.approx(.5)
    assert floor.construction is not boundary.envelopes_dict["1981-1990"].ground_floor
    z._VDI6007_params()
    for solve, index, kwargs in [(z.sensible_balance_1C, 0, {}),
                                 (z.sensible_balance_2C, 4, {"T_e_eq": 5.})]:
        def load(h):
            z.extra_heat_loss = h
            return solve("Tset", [0., 0.], T_e=5., T_sup_AHU=20.,
                         phi_load=[0., 0., 0.], T_set=20., **kwargs)[index]
        assert load(30.) - load(0.) == pytest.approx(450.)



@pytest.mark.parametrize("model", ["1C", "2C"])
@pytest.mark.parametrize("floors, mixed", [(4, False), (4, True), (2, True), (1, True)])
def test_geojson_occupied_space_and_mass(tmp_path, monkeypatch, model, floors, mixed):
    from eureca.config import CONFIG

    monkeypatch.setattr(CONFIG, "output_path", str(tmp_path))
    from eureca.city.city import City
    from eureca.city.envelope_types import load_envelopes

    envelopes = load_envelopes(str(INPUTS / "Materials.xlsx"))
    # The courtyard removes 4 m2 and the detached part adds 4 m2.
    geometry = {"type": "MultiPolygon", "coordinates": [
        [[[0, 0], [10, 0], [10, 10], [0, 10], [0, 0]],
         [[2, 2], [2, 4], [4, 4], [4, 2], [2, 2]]],
        [[[20, 0], [22, 0], [22, 2], [20, 2], [20, 0]]],
    ]}
    for coeff in (0.8, 1.2):
        props = {"id": 1, "Name": "test", "Envelope": "1981-1990",
                 "Floors": floors, "Height": 3.0 * floors, "End Use": "services",
                 "Upper End Use": "services", "Lower End Use": "food" if mixed else "",
                 "ExtWallCoeff": coeff, "VolCoeff": 0.75}
        path = tmp_path / "district.geojson"
        path.write_text(json.dumps({"type": "FeatureCollection", "features": [
            {"type": "Feature", "properties": props, "geometry": geometry}
        ]}), encoding="utf-8")
        city = City.__new__(City)
        city._City__city_surfaces = []
        city.shading_calculation = False
        city.building_model = model
        city.envelopes_dict = envelopes
        city.buildings_creation_from_geojson(str(path))
        zones = city.buildings_objects["1"]._thermal_zones_list
        split = mixed and floors > 1
        counts = [floors - 1, 1] if split else [floors]
        assert len(zones) == len(counts)
        if mixed and floors == 1:
            assert city.buildings_info["1"]["End Use"] == "food"
        for i, (zone, count) in enumerate(zip(zones, counts)):
            def area(kind):
                return sum(s._area for s in zone._surface_list if s.surface_type == kind)

            assert zone._net_floor_area == pytest.approx(100 * count)
            assert zone._volume == pytest.approx(225 * count)
            assert zone.number_of_units == round(100 * count / 77)
            assert area("IntWall") == pytest.approx(250 * count)
            assert area("IntFloor") == pytest.approx(100 * (count - (i == len(zones) - 1)))
            assert area("IntCeiling") == pytest.approx(100 * (count - (i == 0)))
            assert area("Roof") == pytest.approx(100 * coeff if i == 0 else 0)
            assert area("GroundFloor") == pytest.approx(100 * coeff if i == len(zones) - 1 else 0)
            assert area("ExtWall") == pytest.approx(56 * 3 * count * coeff)
            assert (zone.Cm if model == "1C" else zone.C1IW) > 1e5


def test_iso_slab_counts_each_face_once(tmp_path, monkeypatch):
    from eureca.config import CONFIG
    from eureca.building.geometry.surface import Surface, SurfaceInternalMass
    from eureca.building.thermal_zone import ThermalZone

    monkeypatch.setattr(CONFIG, "output_path", str(tmp_path))
    from eureca.city.envelope_types import load_envelopes

    envelope = load_envelopes(str(INPUTS / "Materials.xlsx"))["1981-1990"]
    ceiling, floor = envelope.interior_ceiling, envelope.interior_floor
    assert floor.k_int == pytest.approx(ceiling.k_est)
    assert floor.k_int != pytest.approx(ceiling.k_int)
    wall = Surface("wall", ((0., 0., 0.), (4., 0., 0.), (4., 0., 3.), (0., 0., 3.)),
                   construction=envelope.external_wall, window=envelope.window, wwr=0.)
    # The same slab may be supplied as a flipped construction or reused
    # directly from the ceiling. Both representations must agree.
    for underside in (floor, ceiling):
        faces = [wall, SurfaceInternalMass("ceiling", 20., "IntCeiling", ceiling),
                 SurfaceInternalMass("floor", 20., "IntFloor", underside)]
        zone = ThermalZone("pair", faces, net_floor_area=40., volume=120.)
        zone._ISO13790_params()
        k = envelope.external_wall.k_int
        expected = 12*k + 20*(ceiling.k_int + ceiling.k_est)
        denominator = 12*k**2 + 20*(ceiling.k_int**2 + ceiling.k_est**2)
        assert zone.Cm == pytest.approx(expected)
        assert zone.DenAm == pytest.approx(denominator)
        assert zone.Am == pytest.approx(expected**2 / denominator)
