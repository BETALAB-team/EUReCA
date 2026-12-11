"""Verify the latent balance of an original well-mixed ventilated zone.

Dry-air storage is constant, with equal incoming and outgoing dry-air flow.
Humidity ratio is kg water vapor per kg dry air. There is no moisture
buffering, condensation, or transient psychrometric feedback in this case.
This verifies the numerical balance under those assumptions.
"""

from types import SimpleNamespace

import numpy as np
from numpy.testing import assert_allclose

from eureca.building import thermal_zone


VOLUME = 90.0  # m³
DRY_AIR_MASS = 108.0  # kg, using the model's fixed density of 1.2 kg/m³
SUPPLY_FLOW, INFILTRATION_FLOW = 0.031, 0.019  # kg dry air/s
SUPPLY_RATIO, OUTDOOR_RATIO = 0.0075, 0.0045
VAPOR_SOURCE = 0.000105  # kg/s
INITIAL_RATIO = 0.0117
TEMPERATURE, PRESSURE = 23.0, 98_600.0  # °C, Pa
AIRFLOW = SUPPLY_FLOW + INFILTRATION_FLOW
VAPOR_INFLOW = SUPPLY_FLOW * SUPPLY_RATIO + INFILTRATION_FLOW * OUTDOOR_RATIO
EQUILIBRIUM_RATIO = (VAPOR_INFLOW + VAPOR_SOURCE) / AIRFLOW


def _zone(monkeypatch, timestep):
    monkeypatch.setattr(thermal_zone, "CONFIG", SimpleNamespace(time_step=timestep))
    zone = thermal_zone.ThermalZone(
        "synthetic ventilated zone", [], net_floor_area=30.0, volume=VOLUME,
    )
    zone.reset_init_values(X=INITIAL_RATIO)
    return zone


def _balance(zone, *, rh=None, latent_watts=0.0):
    return zone.latent_balance(
        "phiset" if rh is None else "rhset",
        (SUPPLY_FLOW, INFILTRATION_FLOW),
        OUTDOOR_RATIO,
        SUPPLY_RATIO,
        VAPOR_SOURCE,
        TEMPERATURE,
        PRESSURE,
        rh_int_set=0.5 if rh is None else rh,
        phi_HC_set=latent_watts,
    )


def _free_response(monkeypatch, timestep, steps):
    zone = _zone(monkeypatch, timestep)
    humidity_ratios = []
    for _ in range(steps):
        ratio, _, watts = _balance(zone)
        assert watts == 0.0
        humidity_ratios.append(ratio)
        zone.xm0 = ratio
    return np.array(humidity_ratios)


def test_ventilated_moisture_discrete_decay_and_conservation(monkeypatch):
    timestep, steps = 450, 24
    ratios = _free_response(monkeypatch, timestep, steps)

    # Backward Euler multiplies the departure from equilibrium by this
    # constant at each endpoint of the step.
    factor = 1 / (1 + timestep * AIRFLOW / DRY_AIR_MASS)
    expected = EQUILIBRIUM_RATIO + (INITIAL_RATIO - EQUILIBRIUM_RATIO) * factor ** np.arange(1, steps + 1)
    assert_allclose(ratios, expected, rtol=0, atol=1e-14)
    assert np.all(np.diff(ratios) < 0)
    assert np.all(ratios > EQUILIBRIUM_RATIO)

    # The inlet flows and internal source add vapor. The prescribed exhaust
    # carries vapor out at the zone's right-endpoint humidity ratio.
    step_exchange = timestep * (VAPOR_INFLOW + VAPOR_SOURCE - AIRFLOW * ratios)
    stored = DRY_AIR_MASS * (ratios - INITIAL_RATIO)
    assert_allclose(np.diff(np.r_[0.0, stored]), step_exchange, rtol=0, atol=1e-12)
    assert_allclose(stored, np.cumsum(step_exchange), rtol=0, atol=1e-12)

    zone = _zone(monkeypatch, timestep)
    zone.xm0 = EQUILIBRIUM_RATIO
    assert_allclose(_balance(zone)[0], EQUILIBRIUM_RATIO, rtol=0, atol=1e-14)


def test_ventilated_moisture_converges_to_continuous_response(monkeypatch):
    sample_times = np.arange(600, 10_800 + 1, 600)
    decay_rate = AIRFLOW / DRY_AIR_MASS
    departure = INITIAL_RATIO - EQUILIBRIUM_RATIO
    exact_ratio = EQUILIBRIUM_RATIO + departure * np.exp(-decay_rate * sample_times)
    # Steady inlet and outlet contributions cancel in the continuous net
    # flux. Integrate the remaining exponentially decaying vapor exhaust.
    exact_exchange = AIRFLOW * departure * np.expm1(-decay_rate * sample_times) / decay_rate
    assert_allclose(DRY_AIR_MASS * (exact_ratio - INITIAL_RATIO), exact_exchange, rtol=0, atol=1e-14)

    errors = []
    for timestep in (600, 300, 150):
        ratios = _free_response(monkeypatch, timestep, sample_times[-1] // timestep)
        sampled = sample_times // timestep - 1
        exchange = timestep * (VAPOR_INFLOW + VAPOR_SOURCE - AIRFLOW * ratios)
        errors.append([
            np.max(np.abs(ratios[sampled] - exact_ratio)),
            np.max(np.abs(np.cumsum(exchange)[sampled] - exact_exchange)),
        ])
    errors = np.array(errors)
    # The factor approaches two as backward Euler enters its first-order range.
    refinement = errors[:-1] / errors[1:]
    assert np.all((1.7 < refinement) & (refinement < 2.2)), errors


def test_ventilated_moisture_control_signed_latent_demand(monkeypatch):
    timestep = 720
    zone = _zone(monkeypatch, timestep)
    # Take the saturation pressure and enthalpy constants as model inputs.
    # The moisture oracle makes no independent claim about these properties.
    _, saturation_pressure = zone.get_specific_humidity(TEMPERATURE, 1.0, PRESSURE)
    vapor = thermal_zone.vapour_properties
    enthalpy = vapor["latent_heat"] + vapor["specific_heat"] * TEMPERATURE  # J/kg

    previous = INITIAL_RATIO
    for offset in (0.0014, -0.0021, 0.0):
        factor = 1 / (1 + timestep * AIRFLOW / DRY_AIR_MASS)
        free_ratio = EQUILIBRIUM_RATIO + (previous - EQUILIBRIUM_RATIO) * factor
        target = free_ratio + offset
        vapor_pressure = PRESSURE * target / (0.622 + target)
        target_rh = vapor_pressure / saturation_pressure
        assert 0.0 < target_rh < 1.0
        zone.xm0 = previous
        ratio, rh, watts = _balance(zone, rh=target_rh)

        # Required water injection/removal makes up the change in storage
        # minus the passive net moisture inflow at the controlled endpoint.
        storage_change = DRY_AIR_MASS * (target - previous)
        passive_rate = VAPOR_INFLOW + VAPOR_SOURCE - AIRFLOW * target
        required_rate = storage_change / timestep - passive_rate
        assert_allclose([ratio, rh], [target, target_rh], rtol=0, atol=1e-14)
        assert_allclose(watts, required_rate * enthalpy, rtol=0, atol=1e-8)
        if offset:
            assert watts * offset > 0
        else:
            assert abs(watts) < 1e-8
        assert_allclose(
            timestep * (passive_rate + watts / enthalpy), storage_change, rtol=0, atol=1e-12,
        )
        replay = _balance(zone, latent_watts=watts)
        assert_allclose(replay[:2], [target, target_rh], rtol=0, atol=1e-14)
        previous = ratio
