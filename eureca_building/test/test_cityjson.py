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
        assert model.initialization_flag == 0
        assert not hasattr(model, "weather_file")
        assert not hasattr(model, "buildings_objects")
        model.initializer()
        assert model.initialization_flag == 1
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
    adjusted.initializer()
    heated, = adjusted.buildings_objects["1"]._thermal_zones_list
    assert heated._net_floor_area == pytest.approx(770)
    assert heated.number_of_units == 10
    assert heated._volume == pytest.approx(zone._volume)
    np.testing.assert_allclose([s._area for s in heated._surface_list],
                               [s._area for s in zone._surface_list])

    geojson["features"][0]["properties"].update(WindowToWallRatio=.25, FacadeAreaCoeff=.8)
    facade = load_city("facade.geojson", geojson)
    facade.initializer()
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
    boundary.initializer()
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



@pytest.mark.parametrize("filename", ["Example_District.geojson", "Example_District - Copia.geojson"])
def test_solar_scenario_preserves_input_column_spelling(tmp_path, monkeypatch, filename):
    from eureca.config import CONFIG

    monkeypatch.setattr(CONFIG, "output_path", str(tmp_path))
    from eureca.city.city import City

    monkeypatch.chdir(tmp_path)
    source = INPUTS / filename
    if not source.exists():
        source = INPUTS.parent / "variants" / "padua" / filename
    original = json.loads(source.read_text())
    solar_name, = [name for name in original["features"][0]["properties"]
                   if name.lower() == "solar technologies"]
    city = City(str(source), "unused.xlsx", "unused.xlsx", "unused.epw", output_folder="baseline")
    city.scenario_creation({"solar": {"PV": 100}}, "variants")

    variant = city.base_scenarios["base_PV"]
    assert variant.parent_city is city
    assert variant.baseline == 0 and variant.initialization_flag == 0
    features = json.loads(Path(variant.input_path).read_text())["features"]
    for feature in features:
        props = feature["properties"]
        assert [name for name in props if name.lower() == "solar technologies"] == [solar_name]
        assert props[solar_name] == "PV"
    assert json.loads(source.read_text()) == original
