"""Verify zero-event handling without changing the stochastic draw model."""

import math
import warnings
from types import SimpleNamespace

import numpy as np
import pytest

from eureca.building.occupant import domestic_hot_water as dhw


@pytest.fixture(params=[1, 2, 4], ids=["hourly", "half-hourly", "quarter-hourly"])
def grid(request, monkeypatch):
    steps = request.param
    config = SimpleNamespace(
        time_step=3600 // steps,
        number_of_time_steps_year=8760 * steps - (steps - 1),
    )
    monkeypatch.setattr(dhw, "CONFIG", config)
    return steps, config


@pytest.fixture
def forbid_draws(monkeypatch):
    def unexpected_draw(*args, **kwargs):
        pytest.fail("A zero target or rejected allocation must not start random draws")

    for method in ("rand", "lognormal", "normal"):
        monkeypatch.setattr(np.random, method, unexpected_draw)


def test_positive_target_with_zero_bath_events_fails_before_draws(grid, forbid_draws):
    # 40 L/day × 10% / (8 L per draw) is a half draw, which rounds to zero.
    with pytest.raises(ValueError, match=r"bath_tube.*positive target.*4 L/day.*zero daily events"):
        dhw.dhw_calc_calculation(0.040, 2)


def test_zero_target_returns_full_grid_of_exact_zeros(grid, forbid_draws):
    steps, _ = grid
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        volume_liters = dhw.dhw_calc_calculation(0.0, 2)
    np.testing.assert_array_equal(volume_liters, np.zeros(8760 * steps))


def test_valid_seeded_annual_volume_and_retained_heat(grid):
    steps, config = grid
    original_state = np.random.get_state()
    try:
        np.random.seed(1729)
        volume_liters = dhw.dhw_calc_calculation(0.050, 1)
        # A dwelling of 30 m² has a 50 L/day target under the existing area rule.
        weather = SimpleNamespace(general_data={"average_out_air_db_temperature": 10.0})
        source = dhw.DomesticHotWater("small dwelling", "DHW calc")
        np.random.seed(1729)
        flow, power = source.get_dhw_yearly_mass_flow_rate(30.0, 1, weather)
    finally:
        np.random.set_state(original_state)

    assert len(volume_liters) == 8760 * steps
    assert math.fsum(volume_liters) == pytest.approx(365 * 50, rel=1e-14)
    retained_liters = volume_liters[:config.number_of_time_steps_year]
    np.testing.assert_allclose(flow * config.time_step * 1000, retained_liters, rtol=1e-14)
    expected_kwh = math.fsum(retained_liters) * 4.182 * (45 - 10) / 3600
    assert math.fsum(power) * config.time_step / 3_600_000 == pytest.approx(expected_kwh, rel=1e-14)


def test_category_with_no_requested_volume_contributes_zero(grid, monkeypatch):
    uses = dhw.domestic_hot_water_prop["DHWcalc_uses"]
    monkeypatch.setitem(uses, "bath_tube", dict(uses["bath_tube"], percentage_to_total_consumption=0.0))
    monkeypatch.setitem(uses, "shower", dict(uses["shower"], percentage_to_total_consumption=0.5))
    original_state = np.random.get_state()
    try:
        np.random.seed(1729)
        with warnings.catch_warnings():
            warnings.simplefilter("error", RuntimeWarning)
            volume_liters = dhw.dhw_calc_calculation(0.040, 1)
    finally:
        np.random.set_state(original_state)
    assert math.fsum(volume_liters) == pytest.approx(365 * 40, rel=1e-14)
