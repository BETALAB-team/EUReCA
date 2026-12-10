"""Characterize Surface at 65d7fe0 before a future namespace migration.

The expectations record current geometry and state, including edge behavior.
They do not independently validate the geometry or airflow model.
"""

from types import SimpleNamespace

import numpy as np
import pytest

from eureca.building.exceptions import (
    NonPlanarSurface,
    SurfaceWrongNumberOfVertices,
    WindowToWallRatioOutsideBoundaries,
)
from eureca.building.physics.window import SimpleWindow
from eureca.building.schedule import Schedule
from eureca_building import surface
from eureca_building.construction import Construction
from eureca_building.ventilation import NaturalVentilation
from eureca_building.weather import WeatherFile


WALL = ((0, 0, 0), (0, 4, 0), (0, 4, 3), (0, 0, 3))
HORIZONTAL = ((0, 0, 0), (4, 0, 0), (4, 3, 0), (0, 3, 0))


@pytest.fixture(autouse=True)
def solar_settings(monkeypatch):
    monkeypatch.setattr(surface, "CONFIG", SimpleNamespace(azimuth_subdivisions=8, height_subdivisions=4))


@pytest.mark.parametrize(
    "vertices, normal, azimuth, tilt, surface_type",
    [
        (WALL, [1, 0, 0], -90, 90, "ExtWall"),
        (WALL[::-1], [-1, 0, 0], 90, 90, "ExtWall"),
        (HORIZONTAL, [0, 0, 1], 0, 0, "Roof"),
        (HORIZONTAL[::-1], [0, 0, -1], 0, 180, "GroundFloor"),
    ],
)
def test_polygon_winding_controls_orientation(vertices, normal, azimuth, tilt, surface_type):
    face = surface.Surface("face", vertices + (vertices[0],))

    assert face._vertices == vertices
    assert face._area == 12.0
    np.testing.assert_array_equal(face._normal, normal)
    assert (face._azimuth, face._height, face.surface_type) == (azimuth, tilt, surface_type)
    assert (face.min_height(), face.max_height()) == (0, max(vertex[2] for vertex in vertices))


def test_coincidence_and_projected_overlap_are_distinct():
    face = surface.Surface("face", WALL)

    def opposing_face(name, x=0, y=0):
        return surface.Surface(name, tuple((vx + x, vy + y, vz) for vx, vy, vz in WALL[::-1]))

    cases = (
        (surface.Surface("same winding", WALL), False, 12.0),
        (opposing_face("same polygon"), True, 12.0),
        (opposing_face("partial overlap", y=2), True, 6.0),
        (opposing_face("edge contact", y=4), True, 0.0),
        (opposing_face("disjoint coplanar", y=8), True, 0.0),
        (opposing_face("parallel offset", x=1), False, 12.0),
    )
    for other, coincident, area in cases:
        # Coincidence checks coplanarity and opposing normals. Clipping is a
        # separate operation that still returns projected overlap off-plane.
        assert face.check_surface_coincidence(other) is coincident, other.name
        assert face.calculate_intersection_area(other) == area, other.name
    with pytest.raises(ValueError, match="other_surface is not a Surface object"):
        face.calculate_intersection_area(None)


def test_degenerate_geometry_keeps_existing_errors_and_nonfinite_state():
    with pytest.raises(SurfaceWrongNumberOfVertices, match="Number of vertices lower than 3"):
        surface.Surface("duplicate line", (WALL[0], WALL[1], WALL[0]))
    with pytest.raises(NonPlanarSurface, match="Non planar points"):
        surface.Surface("nonplanar", (WALL[0], WALL[1], (1, 4, 3), WALL[3]))

    with np.errstate(invalid="warn"), pytest.warns(RuntimeWarning, match="invalid value"):
        line = surface.Surface("collinear", ((0, 0, 0), (0, 1, 0), (0, 2, 0)))
    assert np.isnan(line._area)
    assert np.isnan(line._normal).all()

    with np.errstate(invalid="warn"), pytest.warns(RuntimeWarning, match="invalid value"):
        bow = surface.Surface("self-crossing", (WALL[0], WALL[2], WALL[3], WALL[1]))
    assert bow._area == 1e-10
    assert np.isnan(bow._normal).all()
    assert (bow._azimuth_round, bow._height_round, bow._sky_view_factor) == (0, 0, 1)


def test_surface_preserves_construction_window_and_area_state():
    construction = Construction.from_U_value("assembly", 0.7)
    window = SimpleWindow("glazing", 2.0, 0.5, 0.6, 0.1, 0.8, 0.9)
    face = surface.Surface("facade", WALL, wwr=0.25, construction=construction, window=window)
    mass = surface.SurfaceInternalMass("partition", 12.0, "IntWall", construction=construction)

    assert face.construction is mass.construction is construction
    assert face.window is window
    assert face.get_VDI6007_surface_params() == construction._VDI6007_surface_params(12.0, True)
    assert mass.get_VDI6007_surface_params() == construction._VDI6007_surface_params(12.0, False)
    assert (face._glazed_area, face._opaque_area) == (3.0, 9.0)
    face._wwr = 0.5
    face.reduce_area(2.0)
    face.apply_ext_surf_coeff(0.5)
    assert (face._area, face._glazed_area, face._opaque_area) == (5.0, 2.5, 2.5)
    assert face._vertices == WALL
    with pytest.raises(WindowToWallRatioOutsideBoundaries):
        face._wwr = 1.0
    with pytest.raises(TypeError, match="construction must be a Construction"):
        face.construction = window
    with pytest.raises(TypeError, match="window must be a SimpleWindow"):
        face.window = construction


def test_solar_subdivisions_capture_config_and_alias_explicit_mapping():
    face = surface.Surface("facade", WALL)
    assert face.subdivisions_solar_calc == {"azimuth_subdivisions": 8, "height_subdivisions": 4}
    assert (face._azimuth_round, face._height_round, face._sky_view_factor) == (-90, 90, 0.5)

    explicit = {"azimuth_subdivisions": 3, "height_subdivisions": 2}
    face.subdivisions_solar_calc = explicit
    assert face.subdivisions_solar_calc is explicit
    assert (face._azimuth_round, face._height_round) == (-60, 90)
    explicit["azimuth_subdivisions"] = 8
    # Mutating the exposed dictionary leaves the cached bin state intact.
    assert (face._azimuth_subdivisions, face._azimuth_round) == (3, -60)
    face.subdivisions_solar_calc = explicit
    assert (face._azimuth_subdivisions, face._azimuth_round) == (8, -90)
    with pytest.raises(KeyError, match="height_subdivisions"):
        face.subdivisions_solar_calc = {"azimuth_subdivisions": 8}


def test_opening_layout_and_wind_coefficients_are_mutable_surface_state():
    face = surface.Surface("facade", WALL, wwr=0.5, n_window_layers=2, h_window=1.5, h_bottom=0.8)
    assert face._w_window == 2.0
    assert face._a_coeff == 1.2
    np.testing.assert_allclose(face._h_bottom_windows, [0.8, 4.1])
    np.testing.assert_allclose(face._h_top_windows, [2.3, 5.6])

    face._wwr = 0.25
    assert face._glazed_area == 3.0 and face._w_window == 2.0
    face._define_windows_layout(n_window_layers=2, h_window=1.5, h_bottom=0.8)
    assert face._w_window == 1.0 and face._a_coeff == 0.6

    # Only the two wind arrays are read by define_pressure_coef.
    weather = WeatherFile.__new__(WeatherFile)
    weather.hourly_data = {
        "wind_direction": np.array([0.0, 90.0, 180.0, 270.0]),
        "wind_speed": np.array([0.0, 1.0, 2.0, 3.0]),
    }
    openings = [face]
    schedule = Schedule.from_constant_value("window opening", "dimensionless", 0.5)
    vent = NaturalVentilation("airflow", "-", 1.0, schedule, surfaces_with_opening=openings, weather=weather)
    assert vent.surfaces_with_opening is openings
    np.testing.assert_array_equal(face.angle_of_incidence, [90.0, 180.0, 90.0, 0.0])
    np.testing.assert_allclose(face._c_coeff, [0.0, -0.36600260, -1.77955178, 5.45829066], rtol=1e-7)
    original_coefficients = face._c_coeff
    weather.hourly_data["wind_speed"] *= 2.0
    vent.define_pressure_coef(weather, openings)
    assert face._c_coeff is not original_coefficients
    np.testing.assert_allclose(face._c_coeff, original_coefficients * 4.0)
    with pytest.raises(ZeroDivisionError):
        face._define_windows_layout(n_window_layers=0)
