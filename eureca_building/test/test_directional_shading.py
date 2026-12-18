"""Geometry and energy-balance checks for the opt-in district shading method."""

from types import SimpleNamespace

import numpy as np
import pytest
from scipy.interpolate import splrep

from eureca.building import thermal_zone
from eureca.building.geometry.directional_lobes import (
    LobeRecord, ReceiverPlane, fit_record, sun_directions, surface_faces,
)
from eureca.building.geometry.surface import Surface, store_sunlit, sunlit_samples, sunlit_values
from eureca.building.weather import WeatherFile
from eureca.city._lobe_shading import DistrictLobeShading


class ShadingSurface:
    def __init__(self, vertices, normal, kind="ExtWall"):
        self._vertices = vertices
        self._normal = np.array(normal, dtype=float)
        self.surface_type = kind
        self.name = kind


def wall(y, height, x=0):
    return ShadingSurface([(x-5, y, 0), (x+5, y, 0), (x+5, y, height),
                           (x-5, y, height)], [0, 1, 0])


@pytest.mark.parametrize("height, offset, expected", [(4, 0, .30), (4, 20, 0.), (12, 0, 1.)])
def test_polygon_shadow_at_45_degrees(height, offset, expected):
    receiver = ReceiverPlane(surface_faces(wall(0, 10))[0])
    caster = surface_faces(wall(1, height, offset))[0]
    fraction = receiver.caster_fractions(caster, sun_directions([0.], [45.]))
    np.testing.assert_allclose(fraction, [expected], atol=1e-12)


def test_sunward_edge_of_caster_behind_receiver_center():
    receiver = surface_faces(wall(0, 10))[0]
    canopy = ShadingSurface([(-5, -3, 5), (5, -3, 5), (5, 1, 5), (-5, 1, 5)], [0, 0, 1])
    caster = surface_faces(canopy)[0]
    assert (caster.center - receiver.center) @ receiver.normal < 0
    expected = ReceiverPlane(receiver).caster_fractions(caster, sun_directions([0.], [45.]))
    np.testing.assert_allclose(expected, [.10], atol=1e-9)
    assert fit_record(receiver, [(1, caster)]).packed[0, 4] > 0


def test_hole_and_caster_ownership():
    roof = ShadingSurface([(0, 0, 5), (10, 0, 5), (10, 10, 5), (0, 10, 5)], [0, 0, 1], "Roof")
    roof._shading_holes = [[(4, 4, 5), (6, 4, 5), (6, 6, 5), (4, 6, 5)]]
    assert sum(part.area for part in surface_faces(roof)) == pytest.approx(96.)
    receiver = wall(0, 10)
    zone = SimpleNamespace(_surface_list=[receiver])
    buildings = {"A": SimpleNamespace(_thermal_zones_list=[zone])}
    casters = [("A", wall(1, 10)), ("B", wall(2, 8)), ("C", wall(251, 8))]
    model = DistrictLobeShading(casters, buildings)
    [(weight, record)] = model.receivers[receiver][1]
    assert weight == 1.
    assert record.caster_ids.tolist() == [1]


@pytest.mark.parametrize("compact", [False, True])
def test_weather_azimuth_cardinals_north_seam_and_daylight(compact):
    np.testing.assert_allclose(sun_directions([0, 90, 180, 270], [0]*4),
                               [[0, 1, 0], [1, 0, 0], [0, -1, 0], [-1, 0, 0]], atol=1e-15)
    # Each record shades 60% at its own peak and has a 10-degree angular width.
    surfaces = [Surface.__new__(Surface) if compact else wall(0, 10) for _ in range(4)]
    model = DistrictLobeShading([], {})
    for surface, az in zip(surfaces, [0, 90, 180, 270]):
        normal = sun_directions([az], [0])[0]
        record = LobeRecord(np.float32(az), np.array([0]), np.array([[0, 450, 100, 100, 600]], dtype=np.int16))
        model.receivers[surface] = (normal, [(1., record)])
    model.apply_weather({"solar_position_azimuth": [-180, -90, 0, 90, 180, 179, -179, -180],
                         "solar_position_elevation": [45]*7 + [0]})
    for index, surface in enumerate(surfaces):
        if compact:
            assert sunlit_samples(surface)[1].dtype == np.uint16
        expected = np.ones(4)
        expected[index] = .4
        np.testing.assert_allclose(surface.direct_sunlit_fraction[:4], expected)
        assert surface.direct_sunlit_fraction[-1] == 1.
    north = surfaces[0].direct_sunlit_fraction
    assert north[4] == north[0]
    assert north[5] == pytest.approx(north[6])
    assert .4 < north[6] < .42


def test_thermal_models_apply_sunlit_fraction_once_to_beam(monkeypatch):
    # Each pair differs only in the sunlit fraction. Dark slots retain sky exchange.
    direct = np.array([100., 100., 0., 0., 0., 0.])
    diffuse = np.array([30., 30., 30., 30., 0., 0.])
    sunlit = np.array([1., .4, 1., .4, 1., .4])
    weather = WeatherFile.__new__(WeatherFile)
    weather.hourly_data = {"out_air_db_temperature": np.full(6, 10.)}
    weather.hourly_data_irradiances = {0.: {90.: {
        "direct": direct, "global": direct + diffuse, "AOI": np.full(6, 45.),
    }}}
    weather.general_data = {"average_dt_air_sky": 8.}
    surface = wall(0, 10)
    surface._azimuth_round, surface._height_round = 0., 90.
    surface._area, surface._opaque_area, surface._glazed_area = 10., 8., 2.
    surface._sky_view_factor = .5
    surface.get_surface_external_radiative_coefficient = lambda: 5.
    surface.direct_sunlit_fraction = sunlit
    surface.shading_coefficient = .13  # The legacy factor must never compound the beam.
    surface._construction = surface.construction = SimpleNamespace(
        ext_absorptance=.6, _R_se=.04, _u_value_net=1., _u_value=1.,
        rad_heat_trans_coef=5., _conv_heat_trans_coef_ext=15.,
    )
    def constant_gain(value):
        return splrep([0, 30, 60, 90], [value]*4, k=1)
    surface.window = SimpleNamespace(
        _shading_coef_int=1., _shading_coef_ext=1., _frame_factor=0., u_value=2.,
        solar_heat_gain_coef_profile=constant_gain(.5),
        solar_heat_gain_coef_profile_rad=constant_gain(.3),
        solar_heat_gain_coef_profile_conv=constant_gain(.2),
    )
    zone = SimpleNamespace(
        _surface_list=[surface], Am=1., Atot=4., Htr_w=0., Araum_tot=60., Aaw_tot=20.,
        UA_tot=12., extract_convective_radiative_latent_electric_load=lambda: {
            "radiative [W]": np.zeros(6), "convective [W]": np.zeros(6)},
    )
    monkeypatch.setattr(thermal_zone, "get_monthly_value_from_annual_vector", lambda values, method: values)
    shortwave = direct * sunlit + diffuse
    window_w = 2. * .5 * shortwave
    wall_w = 8. * .04 * (.6 * shortwave - .5 * 5. * 8.)
    thermal_zone.ThermalZone.calculate_zone_loads_ISO13790(zone, weather)
    np.testing.assert_allclose(zone.phi_m + zone.phi_st, window_w + wall_w)
    thermal_zone.ThermalZone.calculate_zone_loads_VDI6007(zone, weather)
    np.testing.assert_allclose(zone.Q_il_kon_I, 2. * .2 * shortwave)
    np.testing.assert_allclose(zone.Q_il_str_iw + zone.Q_il_str_aw, 2. * .3 * shortwave)
    dark = zone.theta_eq_tot[-1]
    assert dark < 10.
    np.testing.assert_allclose(zone.theta_eq_tot - dark, (.6 / 20.) * (8. / 12.) * shortwave)


def test_dynamic_policy_and_explicit_choices(monkeypatch):
    from eureca.building.geometry import directional_lobes as lobes
    from eureca.city._shading_policy import select_backend, LOBE_MIN_BUILDINGS

    monkeypatch.setattr(lobes, "_kernels", object())
    assert select_backend("dynamic", LOBE_MIN_BUILDINGS - 1) == "legacy"
    assert select_backend("dynamic", LOBE_MIN_BUILDINGS) == "lobe"
    assert select_backend("dynamic", 5, 6) == "legacy"
    assert select_backend("dynamic", 6, 6) == "lobe"
    assert select_backend("legacy", 1000, 1) == "legacy"
    monkeypatch.setattr(lobes, "_kernels", None)
    assert select_backend("dynamic", 1000) == "legacy"
    assert select_backend("lobe", 1, 1000) == "lobe"
    with pytest.raises(ValueError, match="shading_backend"):
        select_backend("invalid", 1000)
    for invalid in [0, -1, 1.5, True]:
        with pytest.raises(ValueError, match="positive integer"):
            select_backend("dynamic", 5, invalid)


def test_compiled_projection_and_fractional_queries_match_reference(monkeypatch):
    from eureca.building.geometry import directional_lobes as lobes
    if lobes._kernels is None:
        pytest.skip("requires the speed extra")
    receiver = surface_faces(wall(0, 10))[0]
    caster = surface_faces(wall(4, 8, 2))[0]
    directions = sun_directions(np.arange(360.), np.linspace(2., 80., 360))
    plane = ReceiverPlane(receiver)
    actual = plane.caster_fractions(caster, directions)
    batch = lobes.CasterBatch([caster])
    record = batch.record((receiver, [0]))
    azimuth = np.linspace(-90., 90., 360)
    elevation = np.linspace(2., 70., 360)
    fast = record.shaded_fraction(azimuth, elevation)
    assert np.any((fast > 0.) & (fast < 1.))
    monkeypatch.setattr(lobes, "_kernels", None)
    np.testing.assert_allclose(actual, plane.caster_fractions(caster, directions), atol=1e-10)
    np.testing.assert_allclose(fast, record.shaded_fraction(azimuth, elevation), atol=1e-12)
    reference = fit_record(receiver, [(0, caster)])
    np.testing.assert_allclose(fast, reference.shaded_fraction(azimuth, elevation), atol=.005)


def test_persistent_lobe_cache_reuses_fit_but_applies_new_weather(tmp_path, monkeypatch):
    from eureca.city import _lobe_shading

    def scene():
        receiver = wall(0, 10)
        zone = SimpleNamespace(_surface_list=[receiver])
        buildings = {"A": SimpleNamespace(_thermal_zones_list=[zone])}
        return receiver, buildings

    face, buildings = scene()
    first = DistrictLobeShading([("B", wall(2, 8))], buildings, cache_dir=tmp_path)
    assert not first.cache_hit
    weather = {"solar_position_azimuth": [-180., -180.], "solar_position_elevation": [45., -5.]}
    first.apply_weather(weather)
    assert not first.exposure_cache_hit
    assert face.direct_sunlit_fraction[0] < 1.
    other, buildings = scene()
    monkeypatch.setattr(_lobe_shading, "surface_faces", lambda *_: pytest.fail("unexpected refit"))
    second = DistrictLobeShading([("B", wall(2, 8))], buildings, cache_dir=tmp_path)
    assert second.cache_hit
    second.apply_weather(weather)
    assert second.exposure_cache_hit
    np.testing.assert_array_equal(other.direct_sunlit_fraction, face.direct_sunlit_fraction)
    next(tmp_path.glob("exposure-*.npz")).write_bytes(b"damaged")
    second.apply_weather(weather)
    assert not second.exposure_cache_hit
    np.testing.assert_array_equal(other.direct_sunlit_fraction, face.direct_sunlit_fraction)
    second.apply_weather({"solar_position_azimuth": [-180., -180.], "solar_position_elevation": [-5., 45.]})
    assert not second.exposure_cache_hit
    np.testing.assert_array_equal(other.direct_sunlit_fraction, face.direct_sunlit_fraction[::-1])
    second.apply_weather({"solar_position_azimuth": [-180.], "solar_position_elevation": [-5.]})
    np.testing.assert_array_equal(other.direct_sunlit_fraction, [1.])


def test_lobe_cache_invalidation_and_recovery(tmp_path):
    face = wall(0, 10)
    zone = SimpleNamespace(_surface_list=[face])
    buildings = {"A": SimpleNamespace(_thermal_zones_list=[zone])}

    def fit(owner="A", height=8):
        return DistrictLobeShading([(owner, wall(2, height))], buildings, cache_dir=tmp_path)

    assert not fit().cache_hit
    assert fit().cache_hit
    next(tmp_path.glob("*.npz")).write_bytes(b"truncated")
    assert not fit().cache_hit
    assert fit().cache_hit
    assert not fit(owner="B").cache_hit
    assert not fit(height=9).cache_hit
    face._normal *= -1
    assert not fit().cache_hit


def test_sector_index_preserves_unfiltered_lobe_order():
    from eureca.building.geometry import directional_lobes as lobes
    if lobes._kernels is None:
        pytest.skip("requires compiled query")
    rng = np.random.default_rng(42)
    params = rng.uniform([0., -30., 0., 0., 0.], [360., 90., 180., 90., 1.], (100, 5))
    params[:3] = [[359.9, 15., 3., 25., .3], [0., 15., 2., 20., .6], [10., 15., .05, 2., .7]]
    az = np.tile(np.arange(-360., 721., 10.), 4)
    el = np.full_like(az, 15.)
    el[100:] = rng.uniform(-5., 90., len(el)-100)
    query = lobes._kernels.query
    # Short calls use the exhaustive path, including the north seam.
    exhaustive = np.concatenate([query(az[i:i+80], el[i:i+80], params, lobes.GAMMA)
                                 for i in range(0, len(az), 80)])
    np.testing.assert_array_equal(query(az, el, params, lobes.GAMMA), exhaustive)


@pytest.mark.parametrize("steps, dtype", [(65536, np.uint16), (65537, np.uint32)])
def test_fractional_exposure_preserves_writable_api(steps, dtype):
    surface = Surface.__new__(Surface)
    assert not hasattr(surface, "direct_sunlit_fraction")
    assert sunlit_values(surface) is None
    indices = np.array([0, 1, steps - 1])
    fractions = np.array([0., .123456789012345, np.nextafter(1., 0.)])
    store_sunlit(surface, steps, indices, fractions)
    expected = np.ones(steps)
    expected[indices] = fractions
    np.testing.assert_array_equal(sunlit_values(surface), expected)
    assert sunlit_samples(surface)[1].dtype == dtype
    surface.direct_sunlit_fraction[1] = .25
    assert sunlit_values(surface)[1] == .25
    del surface.direct_sunlit_fraction
    assert sunlit_values(surface) is None
    store_sunlit(surface, 3, np.arange(3), fractions)
    np.testing.assert_array_equal(surface.direct_sunlit_fraction, fractions)


def test_sparse_exposure_cache_across_blocks(tmp_path):
    from eureca.city._lobe_cache import load_exposure, save_exposure

    path = tmp_path / "exposure.npz"
    surfaces = [Surface.__new__(Surface) for _ in range(130)]
    restored = [Surface.__new__(Surface) for _ in surfaces]
    for i, surface in enumerate(surfaces):
        indices = np.array([0, 8759] if i % 3 else [], dtype=int)
        store_sunlit(surface, 8760, indices, np.array([0., (i + 1) / 131])[:len(indices)])
    save_exposure(path, surfaces)
    assert load_exposure(path, restored, 8760)
    for source, target in zip(surfaces, restored):
        np.testing.assert_array_equal(sunlit_values(source), sunlit_values(target))
        assert sunlit_samples(target)[1].dtype == np.uint16
    restored[1].direct_sunlit_fraction[0] = .375
    assert sunlit_values(restored[2])[0] == 0.
