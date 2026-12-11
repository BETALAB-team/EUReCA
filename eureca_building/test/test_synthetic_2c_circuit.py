"""Numerical verification of the sensible 2C solver on an original circuit.

The fixture uses synthetic SI coefficients and forcing. It does not validate
VDI 6007, envelope parameter derivation, or HVAC dispatch.
"""

from types import SimpleNamespace

import numpy as np
import pytest
from numpy.testing import assert_allclose

from eureca.building import thermal_zone


OUTER_MASS, OUTER_SURFACE, AIR, INNER_SURFACE, INNER_MASS = range(5)
MASS_NODES = [OUTER_MASS, INNER_MASS]
MASSLESS_NODES = [OUTER_SURFACE, AIR, INNER_SURFACE]
CAPACITIES = np.array([960_000.0, 1_440_000.0])  # J/K
EXTERIOR_RESISTANCES = (0.028, 0.013)  # K/W, boundary to mass to surface
INTERIOR_RESISTANCE = 0.017  # K/W, surface to mass
ROOM_CONDUCTANCES = (48.0, 36.0, 22.0)  # W/K, outer-air, air-inner, inner-outer
VENTILATION = (15.0, 8.0)  # W/K, supply and infiltration respectively


def _nodal_conductance():
    """Assemble a positive conductance matrix from the physical network edges."""
    outer_air, air_inner, inner_outer = ROOM_CONDUCTANCES
    edges = (
        (OUTER_MASS, OUTER_SURFACE, 1 / EXTERIOR_RESISTANCES[1]),
        (INNER_SURFACE, INNER_MASS, 1 / INTERIOR_RESISTANCE),
        (OUTER_SURFACE, AIR, outer_air),
        (AIR, INNER_SURFACE, air_inner),
        (INNER_SURFACE, OUTER_SURFACE, inner_outer),
    )
    incidence = np.zeros((len(edges), 5))
    for row, (start, end, _) in enumerate(edges):
        incidence[row, start], incidence[row, end] = 1, -1
    conductance = incidence.T @ np.diag([edge[2] for edge in edges]) @ incidence
    conductance[OUTER_MASS, OUTER_MASS] += 1 / EXTERIOR_RESISTANCES[0]
    conductance[AIR, AIR] += sum(VENTILATION)
    return conductance


def _forcing(boundaries, gains):
    """Return nodal source terms in watts from boundary °C and gains in watts."""
    equivalent_outdoor, supply, outdoor = np.asarray(boundaries).T
    air_gain, outer_gain, inner_gain = np.asarray(gains).T
    supply_conductance, infiltration_conductance = VENTILATION
    return np.column_stack((
        equivalent_outdoor / EXTERIOR_RESISTANCES[0],
        outer_gain,
        supply_conductance * supply + infiltration_conductance * outdoor + air_gain,
        inner_gain,
        np.zeros_like(air_gain),
    ))


def _circuit_zone(monkeypatch, timestep):
    # EUReCA represents the room triangle with an algebraic star node.
    outer_air, air_inner, inner_outer = ROOM_CONDUCTANCES
    triangle_r = 1 / np.array([outer_air, air_inner, inner_outer])
    outer_r, air_r, inner_r = triangle_r[[0, 0, 1]] * triangle_r[[2, 1, 2]] / sum(triangle_r)
    zone = thermal_zone.ThermalZone.__new__(thermal_zone.ThermalZone)
    zone.RrestAW, zone.R1AW = EXTERIOR_RESISTANCES
    zone.R1IW = INTERIOR_RESISTANCE
    zone.RalphaStarAW, zone.RalphaStarIL, zone.RalphaStarIW = outer_r, air_r, inner_r
    zone.C1AW, zone.C1IW = CAPACITIES
    monkeypatch.setattr(thermal_zone, "CONFIG", SimpleNamespace(time_step=timestep))
    return zone


def _eureca_trace(monkeypatch, timestep, boundaries, gains, initial_mass):
    zone = _circuit_zone(monkeypatch, timestep)
    zone._air_thermal_capacity = 0.0
    zone.Ta0, zone.Tm0 = 0.0, initial_mass

    nodes = []
    for (equivalent_outdoor, supply, outdoor), heat_gains in zip(boundaries, gains):
        result = zone.sensible_balance_2C(
            "phiset", VENTILATION, outdoor, equivalent_outdoor, supply, heat_gains,
        )
        outer_mass, outer_surface, _, air, _, inner_surface, inner_mass = result
        nodes.append([outer_mass, outer_surface, air, inner_surface, inner_mass])
        zone.Ta0, zone.Tm0 = air, (outer_mass, inner_mass)
    return np.array(nodes)


def test_synthetic_circuit_matches_backward_euler_and_conserves_energy(monkeypatch):
    timestep = 450
    boundaries = np.repeat([(8, 17, 5), (21, 14, 12), (13, 20, 7)], [8, 5, 11], axis=0)
    gains = np.repeat([(90, 45, 70), (480, 130, 25), (-120, 25, 55)], [8, 5, 11], axis=0)
    initial_mass = np.array([18.0, 22.0])
    actual = _eureca_trace(monkeypatch, timestep, boundaries, gains, initial_mass)

    storage = np.zeros(5)
    storage[MASS_NODES] = CAPACITIES / timestep
    conductance = _nodal_conductance()
    forcing = _forcing(boundaries, gains)
    previous = np.zeros(5)
    previous[MASS_NODES] = initial_mass
    expected = []
    for source in forcing:
        previous = np.linalg.solve(conductance + np.diag(storage), source + storage * previous)
        expected.append(previous)
    # Absolute numerical agreement across different linear solves.
    assert_allclose(actual, expected, rtol=0, atol=1e-7)

    # Internal heat transfer cancels. Only external flux and gains change
    # storage. Backward Euler evaluates those fluxes at each step's endpoint.
    equivalent_outdoor, supply, outdoor = boundaries.T
    air = actual[:, AIR]
    supply_conductance, infiltration_conductance = VENTILATION
    external_power = (
        (equivalent_outdoor - actual[:, OUTER_MASS]) / EXTERIOR_RESISTANCES[0]
        + supply_conductance * (supply - air)
        + infiltration_conductance * (outdoor - air)
        + gains.sum(axis=1)
    )
    mass_temperatures = actual[:, MASS_NODES]
    stored_energy = (mass_temperatures - initial_mass) @ CAPACITIES
    assert_allclose(stored_energy, np.cumsum(external_power) * timestep, rtol=0, atol=0.01)
    step_energy = np.diff(np.r_[0.0, stored_energy])
    assert_allclose(step_energy / timestep, external_power, rtol=0, atol=1e-5)


def _exact_step_response(times, initial_mass, source):
    """Eliminate massless nodes and evolve the two thermal modes analytically."""
    conductance = _nodal_conductance()
    steady = np.linalg.solve(conductance, source)
    mass_block = conductance[np.ix_(MASS_NODES, MASS_NODES)]
    coupling = conductance[np.ix_(MASS_NODES, MASSLESS_NODES)]
    massless_block = conductance[np.ix_(MASSLESS_NODES, MASSLESS_NODES)]
    massless_response = -np.linalg.solve(massless_block, coupling.T)
    reduced = mass_block + coupling @ massless_response
    root_capacity = np.sqrt(CAPACITIES)
    rates, modes = np.linalg.eigh(reduced / np.outer(root_capacity, root_capacity))
    amplitude = modes.T @ (root_capacity * (initial_mass - steady[MASS_NODES]))
    mass_change = ((np.exp(-np.outer(times, rates)) * amplitude) @ modes.T) / root_capacity
    temperatures = np.tile(steady, (len(times), 1))
    temperatures[:, MASS_NODES] += mass_change
    temperatures[:, MASSLESS_NODES] += mass_change @ massless_response.T
    return temperatures


def test_synthetic_air_heating_step_converges_to_analytic_response(monkeypatch):
    boundary_temperature, heating = 10.0, 900.0
    initial_mass = np.full(2, boundary_temperature)
    boundaries = [(boundary_temperature,) * 3]
    gains = [(heating, 0.0, 0.0)]
    source = _forcing(boundaries, gains)[0]
    sample_times = np.arange(1800, 24 * 3600 + 1, 1800)
    exact = _exact_step_response(np.r_[0, sample_times], initial_mass, source)

    # At t=0+, both mass temperatures are fixed. The massless room nodes can
    # jump immediately. Evaluate their static balance with both masses clamped.
    conductance = _nodal_conductance()
    immediate_rise = np.linalg.solve(
        conductance[np.ix_(MASSLESS_NODES, MASSLESS_NODES)], [0.0, heating, 0.0],
    )
    assert_allclose(exact[0, MASS_NODES], initial_mass, rtol=0, atol=1e-10)
    assert_allclose(
        exact[0, MASSLESS_NODES], boundary_temperature + immediate_rise, rtol=0, atol=1e-10,
    )

    errors = []
    for timestep in (1800, 900, 450):
        count = sample_times[-1] // timestep
        trace = _eureca_trace(monkeypatch, timestep, boundaries * count, gains * count, initial_mass)
        sampled = trace[sample_times // timestep - 1]
        assert np.all(np.diff(sampled[:, AIR]) > 0)
        errors.append(np.max(np.abs(sampled - exact[1:]), axis=0))
    # Backward Euler is first order. Halving dt approaches a factor of two
    # reduction here, with a band for finite-step departures from that limit.
    errors = np.array(errors)
    ratios = errors[:-1] / errors[1:]
    assert np.all((1.8 < ratios) & (ratios < 2.2)), errors
    assert errors[-1].max() < 0.03


def test_synthetic_steady_state_matches_series_parallel_heat_loss(monkeypatch):
    boundary_temperature, heating = 12.0, 700.0
    outer_air, air_inner, inner_outer = ROOM_CONDUCTANCES
    # At steady state there is no heat flow into the inner mass. The indirect
    # air-to-outer branch passes through the inner surface.
    room_conductance = outer_air + 1 / (1 / air_inner + 1 / inner_outer)
    wall_resistance = sum(EXTERIOR_RESISTANCES)
    wall_path = wall_resistance + 1 / room_conductance
    air = boundary_temperature + heating / (sum(VENTILATION) + 1 / wall_path)
    wall_power = (air - boundary_temperature) / wall_path
    outer_mass = boundary_temperature + wall_power * EXTERIOR_RESISTANCES[0]
    outer_surface = boundary_temperature + wall_power * wall_resistance
    inner = (air_inner * air + inner_outer * outer_surface) / (air_inner + inner_outer)

    temperatures = _eureca_trace(
        monkeypatch, 900, [(boundary_temperature,) * 3], [(heating, 0.0, 0.0)],
        [outer_mass, inner],
    )
    assert_allclose(
        temperatures[0], [outer_mass, outer_surface, air, inner, inner], rtol=0, atol=1e-7,
    )


@pytest.mark.parametrize("timestep", [3600, 1800, 900])
@pytest.mark.parametrize("convective_fraction", [0.0, 0.5, 1.0])
def test_2c_temperature_setpoint_recovers_signed_emitter_power(monkeypatch, timestep, convective_fraction):
    """Prescribe the air temperature produced by a known emitter load on the independent circuit."""
    zone = _circuit_zone(monkeypatch, timestep)
    zone._air_thermal_capacity = 108_000.0  # J/K
    zone.Ta0, zone.Tm0 = 19.5, (18.0, 23.0)
    equivalent_outdoor, supply, outdoor = 11.0, 17.0, 6.0
    gains = (140.0, 45.0, 80.0)
    radiant_share = (1 - convective_fraction) / 2
    distribution = np.array([0.0, radiant_share, convective_fraction, radiant_share, 0.0])

    # The five-node physical circuit has no algebraic star node. Solve its
    # backward-Euler balance with known power to obtain the thermostat target.
    capacity = np.array([CAPACITIES[0], 0.0, zone._air_thermal_capacity, 0.0, CAPACITIES[1]])
    initial = np.array([zone.Tm0[0], 0.0, zone.Ta0, 0.0, zone.Tm0[1]])
    balance = _nodal_conductance() + np.diag(capacity / timestep)
    source = _forcing([(equivalent_outdoor, supply, outdoor)], [gains])[0]

    for delivered_power in (640.0, -430.0, 0.0):
        expected = np.linalg.solve(
            balance, source + capacity / timestep * initial + distribution * delivered_power,
        )
        result = zone.sensible_balance_2C(
            "Tset", VENTILATION, outdoor, equivalent_outdoor, supply, gains,
            sigma=(radiant_share, radiant_share, convective_fraction), T_set=expected[AIR],
        )
        nodes = result[[0, 1, 3, 5, 6]]
        thermostat_power = result[4]
        assert_allclose(thermostat_power, delivered_power, rtol=0, atol=1e-8)
        assert_allclose(nodes, expected, rtol=0, atol=1e-10)

        # Internal exchanges cancel in the total balance. Count storage in
        # both fabric masses and the air, and both ventilation boundary fluxes.
        boundary_power = (
            (equivalent_outdoor - nodes[OUTER_MASS]) / EXTERIOR_RESISTANCES[0]
            + VENTILATION[0] * (supply - nodes[AIR]) + VENTILATION[1] * (outdoor - nodes[AIR])
        )
        storage_power = capacity @ (nodes - initial) / timestep
        assert_allclose(storage_power, thermostat_power + sum(gains) + boundary_power, rtol=0, atol=1e-8)
