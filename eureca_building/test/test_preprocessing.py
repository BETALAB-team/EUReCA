"""Check district preprocessing against the scalar design and calendar calculations."""
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from eureca.building import thermal_zone
from eureca.building.physics import _auxiliary_function_for_monthly_calc as monthly

from eureca_building.test.test_thermal_zone_state import zone_inputs


@pytest.mark.parametrize("model", ["1C", "2C"])
@pytest.mark.parametrize("steps", [1, 4])
def test_cooling_size_matches_independent_hours(zone_inputs, model, steps):
    z, weather, *_ = zone_inputs
    thermal_zone.CONFIG.ts_per_hour = steps
    thermal_zone.CONFIG.time_step = 3600 // steps
    span = 24 * steps
    rng = np.random.default_rng(42)
    n = 3 * span
    outdoor = rng.uniform(10., 33., n)
    outdoor[3] = 40.  # The sizing window wraps into the previous year.
    weather.hourly_data["out_air_db_temperature"] = outdoor
    z.theta_eq_tot = outdoor + 2.
    z.infiltration_air_flow_rate = rng.choice([0., 0.02, 0.04], n)
    z.phi_ia = z.Q_il_kon_I = rng.uniform(0., 600., n)
    z.phi_st = z.Q_il_str_aw = rng.uniform(0., 300., n)
    z.phi_m = z.Q_il_str_iw = rng.uniform(0., 200., n)
    z.reset_init_values(T=27.)
    expected = 0.
    for t in range(3-span, 3+span):
        h = [0., z.infiltration_air_flow_rate[t] * thermal_zone.air_properties["specific_heat"]]
        gains = [z.phi_ia[t], z.phi_st[t], z.phi_m[t]]
        kwargs = dict(sigma=z.cooling_sigma[model], T_set=18.)
        if model == "1C":
            load = z.sensible_balance_1C("Tset", h, outdoor[t], 26., gains, **kwargs)[0]
        else:
            load = z.sensible_balance_2C("Tset", h, outdoor[t], z.theta_eq_tot[t], 26., gains, **kwargs)[4]
        expected = min(expected, load)
    z.design_sensible_cooling_load(weather, model)
    assert z.design_sensible_cooling_system_power == pytest.approx(1.2*expected, abs=1e-10, rel=1e-13)
    assert z.Ta0 == 15.


@pytest.mark.parametrize("seconds", [3600, 900])
def test_legacy_integrals_retain_calendar_and_sum_order(monkeypatch, seconds):
    monkeypatch.setattr(monthly, "CONFIG", SimpleNamespace(time_step=seconds))
    dates = pd.date_range("2023-01-01", "2023-12-31 23:00", freq=f"{seconds}s")
    values = np.random.default_rng(42).normal(size=len(dates))
    values[44] = np.nan
    expected = pd.Series(values, index=dates).resample("MS").sum().values * seconds
    np.testing.assert_array_equal(monthly.get_monthly_value_from_annual_vector(values, "integral"), expected)


def test_horizontal_neighbor_filter_keeps_vertically_separated_faces(monkeypatch, tmp_path):
    monkeypatch.setattr(thermal_zone.CONFIG, "output_path", str(tmp_path))
    from eureca.city import city

    monkeypatch.setattr(city, "CONFIG", SimpleNamespace(urban_shading_tolerances=[80, 5, 80]))
    district = city.City.__new__(city.City)
    district.shading_calculation = False
    pairs = []

    def face(x, z):
        return SimpleNamespace(_centroid=np.array([x, 0., z]),
                               check_surface_coincidence=lambda other: pairs.append((x, other._centroid[0])))

    district._City__city_surfaces = [face(0, 0), face(14, 100), face(15, 0)]
    district.geometric_preprocessing()
    assert (0, 14) in pairs
    assert (0, 15) not in pairs


def test_solar_inputs_keep_shading_local_and_clear_workspace():
    solar = thermal_zone._SolarInputs()
    outdoor = np.array([4., 7., 8., 10.])
    irradiance = {"direct": np.array([0., 10., 50., 70.]),
                  "global": np.array([1., 15., 60., 80.]),
                  "AOI": np.array([0., 15., 45., 70.])}
    profile = thermal_zone.interpolate.splrep([0, 30, 60, 90], [0.8, 0.6, 0.4, 0.2])
    window = SimpleNamespace(solar_heat_gain_coef_profile_rad=profile,
                             solar_heat_gain_coef_profile_conv=profile,
                             _shading_coef_ext=0.8, _shading_coef_int=0.9)
    wall = SimpleNamespace(_sky_view_factor=0.5, construction=SimpleNamespace(
        rad_heat_trans_coef=5., _conv_heat_trans_coef_ext=20., ext_absorptance=0.7))
    clear, _ = solar.transmitted(irradiance, window, 1.)
    opaque, glazed = solar.equivalent_temperatures(outdoor, irradiance, wall, 1.)
    shade = np.array([1., 0.8, 0.6, 0.])
    shaded, _ = solar.transmitted(irradiance, window, shade)
    expected_loss = (1 - shade) * irradiance["direct"]
    np.testing.assert_allclose(clear - shaded, expected_loss * 0.8 * 0.9 *
                               thermal_zone.interpolate.splev(irradiance["AOI"], profile))
    shaded_wall, shaded_window = solar.equivalent_temperatures(outdoor, irradiance, wall, shade)
    np.testing.assert_allclose(opaque - shaded_wall, expected_loss * 0.7 / 25.)
    np.testing.assert_array_equal(glazed, shaded_window)
    np.testing.assert_array_equal(solar.transmitted(irradiance, window, 1.)[0], clear)
    solar.equivalent_buffers(4, 12).fill(100.)
    assert not solar.equivalent_buffers(4, 5).any()


@pytest.mark.parametrize("model", ["1C", "2C"])
def test_envelope_cache_ignores_operating_state_and_tracks_materials(zone_inputs, model, tmp_path):
    from eureca.city import _thermal_cache as cache

    zone = zone_inputs[0]
    buildings = {"A": SimpleNamespace(_thermal_zones_list=[zone])}
    assert not cache.prepare(buildings, model, tmp_path)
    expected = {key: getattr(zone, key) for key in cache._FIELDS[model]}
    for key in expected:
        delattr(zone, key)
    zone.design_heating_system_power = 327.
    assert cache.prepare(buildings, model, tmp_path)
    assert zone.design_heating_system_power == 327.
    assert {key: getattr(zone, key) for key in expected} == expected
    next(tmp_path.glob("thermal-*.npz")).write_bytes(b"damaged")
    assert not cache.prepare(buildings, model, tmp_path)
    zone._surface_list[0].construction._u_value *= 1.1
    assert not cache.prepare(buildings, model, tmp_path)
    assert zone.Htr_op != expected["Htr_op"]
    zone._surface_list[0].reduce_area(1.)
    assert not cache.prepare(buildings, model, tmp_path)
