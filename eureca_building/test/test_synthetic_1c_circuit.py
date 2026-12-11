"""Verify EUReCA's 1C sensible balance on an original thermal circuit.

The circuit has one lumped fabric temperature, a massless surface node, and
finite air storage as used by EUReCA. The two storage states give two decay
modes, even with only one fabric capacitance. This verifies the equations of
that approximation and does not establish building-level or ISO accuracy.
"""

from types import SimpleNamespace

import numpy as np
from numpy.testing import assert_allclose

from eureca.building import thermal_zone


AIR, SURFACE, FABRIC = range(3)
AIR_SURFACE, SURFACE_FABRIC, WINDOW, FABRIC_OUTDOOR = 82.0, 54.0, 31.0, 44.0  # W/K
SUPPLY, INFILTRATION = 19.0, 11.0  # W/K
CAPACITY = np.array([105_000.0, 0.0, 1_820_000.0])  # J/K
HVAC_DISTRIBUTION = np.array([0.72, 0.28, 0.0])  # air, surface, fabric


def _zone(monkeypatch, timestep):
    zone = thermal_zone.ThermalZone.__new__(thermal_zone.ThermalZone)
    zone.Htr_is, zone.Htr_ms = AIR_SURFACE, SURFACE_FABRIC
    zone.Htr_w, zone.Htr_em = WINDOW, FABRIC_OUTDOOR
    zone.Cm = CAPACITY[FABRIC]
    zone._air_thermal_capacity = CAPACITY[AIR]
    monkeypatch.setattr(thermal_zone, "CONFIG", SimpleNamespace(time_step=timestep))
    return zone


def _solve(zone, previous, outdoor, supply, gains, *, load=0.0, setpoint=None):
    zone.Ta0, zone.Tm0 = previous[AIR], [previous[FABRIC]]
    return zone.sensible_balance_1C(
        "phiset" if setpoint is None else "Tset",
        (SUPPLY, INFILTRATION),
        outdoor,
        supply,
        gains,
        sigma=(HVAC_DISTRIBUTION[SURFACE], HVAC_DISTRIBUTION[AIR]),
        phi_HC_set=load,
        T_set=setpoint,
    )


def _node_power(temperature, outdoor, supply, gains, load):
    """Net watts into each node, with each internal flux applied once per end."""
    air, surface, fabric = temperature
    air_to_surface = AIR_SURFACE * (air - surface)
    surface_to_fabric = SURFACE_FABRIC * (surface - fabric)
    return np.asarray(gains) + load * HVAC_DISTRIBUTION + np.array([
        SUPPLY * (supply - air) + INFILTRATION * (outdoor - air) - air_to_surface,
        WINDOW * (outdoor - surface) + air_to_surface - surface_to_fabric,
        FABRIC_OUTDOOR * (outdoor - fabric) + surface_to_fabric,
    ])


def _discrete_balance(previous, timestep, outdoor, supply, gains, load):
    # Construct the matrix from the response of the fixture's fluxes to
    # unit nodal temperatures, then add backward-Euler storage.
    forcing = _node_power(np.zeros(3), outdoor, supply, gains, load)
    transport = np.column_stack([
        -_node_power(unit, 0.0, 0.0, np.zeros(3), 0.0) for unit in np.eye(3)
    ])
    storage = CAPACITY / timestep
    return np.linalg.solve(transport + np.diag(storage), forcing + storage * previous)


def test_synthetic_1c_backward_euler_and_energy_balance(monkeypatch):
    timestep = 420
    zone = _zone(monkeypatch, timestep)
    initial = np.array([19.0, 20.0, 21.0])
    previous = expected = initial
    integrated_heat = 0.0
    conditions = (
        (6.0, 17.0, (110.0, 75.0, 25.0), 550.0),
        (27.0, 19.0, (80.0, 130.0, 210.0), -460.0),
        (12.0, 22.0, (55.0, 15.0, 90.0), 0.0),
    )
    for outdoor, supply, gains, load in conditions * 8:
        returned_load, *temperatures = _solve(zone, previous, outdoor, supply, gains, load=load)
        actual = np.array(temperatures)
        expected = _discrete_balance(expected, timestep, outdoor, supply, gains, load)
        assert returned_load == load
        assert_allclose(actual, expected, rtol=0, atol=1e-8)
        storage_power = CAPACITY * (actual - previous) / timestep
        assert_allclose(
            storage_power, _node_power(actual, outdoor, supply, gains, load), rtol=0, atol=1e-6,
        )
        air, surface, fabric = actual
        external_power = (
            SUPPLY * (supply - air) + INFILTRATION * (outdoor - air)
            + WINDOW * (outdoor - surface) + FABRIC_OUTDOOR * (outdoor - fabric)
            + sum(gains) + load
        )
        integrated_heat += timestep * external_power
        assert_allclose(CAPACITY @ (actual - initial), integrated_heat, rtol=0, atol=1e-4)
        previous = actual


def _analytic_air_heating_step(times, boundary, heating):
    # At steady state, the fabric wall links are in series and act in parallel
    # with the window. Their combined surface loss is in series with AIR_SURFACE.
    surface_loss = WINDOW + 1 / (1 / SURFACE_FABRIC + 1 / FABRIC_OUTDOOR)
    air_rise = heating / (SUPPLY + INFILTRATION + 1 / (1 / AIR_SURFACE + 1 / surface_loss))
    surface_rise = air_rise * AIR_SURFACE / (AIR_SURFACE + surface_loss)
    fabric_rise = surface_rise * SURFACE_FABRIC / (SURFACE_FABRIC + FABRIC_OUTDOOR)
    steady = boundary + np.array([air_rise, surface_rise, fabric_rise])

    # For piecewise constant forcing, eliminate the massless surface via its
    # weighted mean, then evolve the air and fabric departures in two modes.
    weights = np.array([AIR_SURFACE, SURFACE_FABRIC]) / (AIR_SURFACE + SURFACE_FABRIC + WINDOW)
    storage_nodes = [AIR, FABRIC]
    links = np.array([AIR_SURFACE, SURFACE_FABRIC])
    reduced = np.diag(links + [SUPPLY + INFILTRATION, FABRIC_OUTDOOR]) - np.outer(links, weights)
    roots = np.sqrt(CAPACITY[storage_nodes])
    decay_rates, modes = np.linalg.eigh(reduced / np.outer(roots, roots))
    amplitudes = modes.T @ (-roots * np.array([air_rise, fabric_rise]))
    departures = ((np.exp(-np.outer(times, decay_rates)) * amplitudes) @ modes.T) / roots
    air, fabric = departures.T
    return steady, steady + np.column_stack([air, departures @ weights, fabric])


def test_synthetic_1c_step_converges_to_analytic_response(monkeypatch):
    boundary, heating = 11.0, 670.0
    initial = np.full(3, boundary)
    sample_times = np.arange(600, 12 * 3600 + 1, 600)
    steady, exact = _analytic_air_heating_step(np.r_[0, sample_times], boundary, heating)
    assert_allclose(exact[0], initial, rtol=0, atol=1e-10)
    # Keep the air gain separate from HVAC so the closed-form source is all-air.
    gains = (heating, 0.0, 0.0)
    equilibrium = _solve(_zone(monkeypatch, 600), steady, boundary, boundary, gains)[1:]
    assert_allclose(equilibrium, steady, rtol=0, atol=1e-8)

    errors = []
    for timestep in (600, 300, 150):
        zone = _zone(monkeypatch, timestep)
        previous = initial
        sampled = []
        for end_time in range(timestep, sample_times[-1] + 1, timestep):
            previous = _solve(zone, previous, boundary, boundary, gains)[1:]
            if end_time % 600 == 0:
                sampled.append(previous)
        errors.append(np.max(np.abs(np.array(sampled) - exact[1:]), axis=0))
    errors = np.array(errors)
    ratios = errors[:-1] / errors[1:]
    # First-order backward Euler approaches a factor of two under halving.
    assert np.all((1.7 < ratios) & (ratios < 2.2)), errors
    assert errors[-1].max() < 0.18


def test_synthetic_1c_thermostat_signed_loads(monkeypatch):
    timestep = 720
    zone = _zone(monkeypatch, timestep)
    previous = np.array([20.0, 20.5, 21.0])
    outdoor, supply = 4.0, 16.0
    gains = (140.0, 63.0, 36.0)
    free_air = _discrete_balance(previous, timestep, outdoor, supply, gains, 0.0)[AIR]
    heated_air = _discrete_balance(previous, timestep, outdoor, supply, gains, 800.0)[AIR]
    air_response_per_watt = (heated_air - free_air) / 800.0

    for air_offset in (3.0, -2.0, 0.0):
        setpoint = free_air + air_offset
        expected_load = air_offset / air_response_per_watt
        actual = _solve(zone, previous, outdoor, supply, gains, setpoint=setpoint)
        load, air = actual[:2]
        assert air == setpoint
        if air_offset:
            assert load * air_offset > 0
        assert_allclose(load, expected_load, rtol=0, atol=1e-6)
        expected = _discrete_balance(previous, timestep, outdoor, supply, gains, expected_load)
        assert_allclose(actual[1:], expected, rtol=0, atol=1e-8)
        replay = _solve(zone, previous, outdoor, supply, gains, load=load)
        assert_allclose(replay, actual, rtol=0, atol=1e-8)
