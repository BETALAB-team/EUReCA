"""Controls for the benchmark-only residential heat balance experiments."""
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.interpolate import splev

from examples.district.tabula_diagnostics import residential_watts, solar_watts, window_case
from eureca.building.physics.window import SimpleWindow


def test_gain_cap_is_per_dwelling():
    assert residential_watts(139, 1) == 450
    assert residential_watts(240, 2) == pytest.approx(2 * (7.987 * 120 - .0353 * 120**2))
    assert residential_watts(2450, 40) == pytest.approx(40 * residential_watts(61.25, 1))


@pytest.mark.parametrize("stage", ["national_season", "diffuse", "solar", "combined", "no_solar"])
def test_solar_balance(stage):
    window = SimpleWindow("test", 3.4, .75, frame_factor=.2,
                          shading_coef_int=1., shading_coef_ext=.8)
    # A direct and a diffuse hour with the same incidence angle.
    beam = np.zeros(8760)
    beam[0] = 100
    total = beam.copy()
    total[1] = 100
    irr = {"direct": beam, "global": total, "AOI": np.full(8760, 70.)}
    weather = SimpleNamespace(hourly_data_irradiances={0: {90: irr}})
    wall = SimpleNamespace(surface_type="ExtWall", _glazed_area=1., window=window,
                           _azimuth_round=0, _height_round=90)
    zone = SimpleNamespace(_surface_list=[wall])
    g70 = splev(70, window.solar_heat_gain_coef_profile)
    window_case(window, .75, stage)
    angles = np.linspace(0, 90, 181)
    np.testing.assert_allclose(splev(angles, window.solar_heat_gain_coef_profile),
                               splev(angles, window.solar_heat_gain_coef_profile_rad)
                               + splev(angles, window.solar_heat_gain_coef_profile_conv), atol=1e-12)
    expected = {"solar": .9*.75, "combined": .9*.75, "no_solar": 0}.get(stage, g70)
    for model in ("1C", "2C"):
        watts = solar_watts(zone, weather, model)
        assert watts[0] == pytest.approx(100 * .8 * .8 * expected)
        shade = 1. if model == "2C" and stage == "national_season" else .8
        assert watts[1] == pytest.approx(100 * .8 * shade * expected)
        assert np.all(watts[2:] == 0)
