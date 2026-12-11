"""Verify air-side balances for original, supported AHU operating points.

Dry-air flow is conserved, with equal outdoor and exhaust flow for the
recovery case. The ideal moist-air oracle uses the model's constant property
values. It covers air-stream enthalpy and water transfer, not saturation-fit
accuracy, condensate or makeup-water enthalpy, or equipment electricity.
"""

from types import SimpleNamespace

import numpy as np
import pytest
from numpy.testing import assert_allclose

from eureca.building import schedule
from eureca.building.system.air_handling_unit import AirHandlingUnit
from eureca.building.thermal_zone import ThermalZone
from eureca.building.ventilation import MechanicalVentilation


VOLUME_FLOW = 0.20  # m³/s at full schedule value
FLOW_FRACTION = 0.75
DRY_AIR_FLOW = 1.2 * VOLUME_FLOW * FLOW_FRACTION  # kg dry air/s
CP_DRY, CP_VAPOR, H_VAPOR_AT_ZERO = 1000.0, 1875.0, 2_501_000.0  # J/kg/K, J/kg/K, J/kg
SATURATION_PRESSURE_AT_10C = 1227.309864896234  # Pa, existing saturation model


def _enthalpy(state):
    """Air-stream enthalpy in J per kg of dry air, relative to 0 °C."""
    temperature, humidity_ratio = state
    return CP_DRY * temperature + humidity_ratio * (H_VAPOR_AT_ZERO + CP_VAPOR * temperature)


def _operate(
    monkeypatch, *, mode, outdoor, indoor, supply, humidity_control=False,
    sensible_recovery=0.0, outdoor_fraction=1.0, flow_fraction=FLOW_FRACTION,
):
    monkeypatch.setattr(schedule, "CONFIG", SimpleNamespace(number_of_time_steps_year=1))
    weather = SimpleNamespace(hourly_data={
        "out_air_db_temperature": np.array([outdoor[0]]),
        "out_air_specific_humidity": np.array([outdoor[1]]),
    })
    zone = ThermalZone("synthetic AHU zone", [], net_floor_area=40.0, volume=100.0)
    ventilation = MechanicalVentilation(
        "synthetic supply", "m3/s", VOLUME_FLOW,
        schedule.Schedule("flow fraction", "dimensionless", [flow_fraction]),
    )
    unit = AirHandlingUnit(
        "synthetic AHU",
        ventilation,
        schedule.Schedule("supply temperature", "temperature", [supply[0]]),
        schedule.Schedule("supply humidity ratio", "dimensionless", [supply[1]]),
        schedule.Schedule("operating mode", "dimensionless", [mode]),
        humidity_control=humidity_control,
        sensible_heat_recovery_eff=sensible_recovery,
        latent_heat_recovery_eff=0.0,
        outdoor_air_ratio=outdoor_fraction,
        weather=weather,
        thermal_zone=zone,
    )
    unit.air_handling_unit_calc(0, weather, *indoor)
    assert_allclose(unit.air_flow_rate_kg_S, [1.2 * VOLUME_FLOW * flow_fraction], rtol=0, atol=1e-14)
    return unit


@pytest.mark.parametrize("mode", [0, 1], ids=["fan-only", "heating-with-recovery-bypass"])
def test_ahu_outdoor_bypass_and_dry_air_heating(monkeypatch, mode):
    outdoor, indoor, target = (24.0, 0.008), (21.0, 0.009), (29.0, 0.006)
    unit = _operate(
        monkeypatch, mode=mode, outdoor=outdoor, indoor=indoor, supply=target,
        sensible_recovery=0.65, outdoor_fraction=0.55,
    )
    # Warmer outdoor air bypasses sensible recovery during heating. Fan-only
    # operation also supplies outdoor air at the scheduled nonzero flow.
    expected_supply = (target[0], outdoor[1]) if mode == 1 else outdoor
    assert_allclose([unit.T_hr, unit.x_hr], outdoor, rtol=0, atol=1e-12)
    assert_allclose(unit.T_out, indoor[0], rtol=0, atol=1e-12)
    assert_allclose([unit.T_mix, unit.x_mix], outdoor, rtol=0, atol=1e-12)
    assert_allclose([unit.T_sup, unit.x_sup], expected_supply, rtol=0, atol=1e-12)
    temperature_rise = expected_supply[0] - outdoor[0]
    dry_heating = DRY_AIR_FLOW * CP_DRY * temperature_rise
    vapor_sensible = DRY_AIR_FLOW * outdoor[1] * CP_VAPOR * temperature_rise
    assert_allclose(
        [unit.AHU_demand, unit.AHU_demand_sens, unit.AHU_demand_lat],
        [dry_heating, dry_heating, 0.0], rtol=0, atol=1e-8,
    )
    # The heating report uses dry-air cp only. The stored air states retain
    # vapor sensible enthalpy, even at constant humidity ratio.
    assert_allclose(
        DRY_AIR_FLOW * (unit.h_sup - unit.h_mix),
        dry_heating + vapor_sensible, rtol=0, atol=1e-8,
    )
    if mode == 0:
        assert unit.electric_consumption_W[0] > 0.0


def test_ahu_sensible_recovery_and_mixer_conserve_enthalpy(monkeypatch):
    outdoor, indoor, supply = (9.0, 0.005), (23.0, 0.005), (28.0, 0.005)
    efficiency, outdoor_fraction = 0.60, 0.65
    unit = _operate(
        monkeypatch, mode=1, outdoor=outdoor, indoor=indoor, supply=supply,
        sensible_recovery=efficiency, outdoor_fraction=outdoor_fraction,
    )
    outdoor_flow = outdoor_fraction * DRY_AIR_FLOW
    recirculation_flow = (1 - outdoor_fraction) * DRY_AIR_FLOW
    # Equal flow and equal humidity ratio give both exchanger streams the
    # same heat-capacity rate. Recovery is an internal energy transfer.
    cold_capacity_rate = outdoor_flow * (CP_DRY + outdoor[1] * CP_VAPOR)
    heat_recovered = efficiency * cold_capacity_rate * (indoor[0] - outdoor[0])
    assert_allclose(
        [
            outdoor_flow * (_enthalpy((unit.T_hr, unit.x_hr)) - _enthalpy(outdoor)),
            outdoor_flow * (_enthalpy(indoor) - _enthalpy((unit.T_out, indoor[1]))),
        ],
        [heat_recovered, heat_recovered], rtol=0, atol=1e-8,
    )
    expected_mixed_enthalpy_flow = (
        outdoor_flow * _enthalpy(outdoor) + heat_recovered + recirculation_flow * _enthalpy(indoor)
    )
    assert_allclose(DRY_AIR_FLOW * unit.h_mix, expected_mixed_enthalpy_flow, rtol=0, atol=1e-8)
    assert_allclose([unit.x_hr, unit.x_mix, unit.x_sup], [outdoor[1]] * 3, rtol=0, atol=1e-14)
    assert_allclose(
        DRY_AIR_FLOW * _enthalpy(supply) - expected_mixed_enthalpy_flow,
        DRY_AIR_FLOW * (unit.h_sup - unit.h_mix), rtol=0, atol=1e-8,
    )


@pytest.mark.parametrize(
    ("mode", "outdoor", "supply"),
    [(1, (8.0, 0.0035), (23.0, 0.008)), (-1, (31.0, 0.015), (17.0, 0.0075))],
    ids=["heated-adiabatic-humidification", "cooling-dehumidification-with-reheat"],
)
def test_ahu_humidity_control_water_and_coil_balances(monkeypatch, mode, outdoor, supply):
    unit = _operate(
        monkeypatch, mode=mode, outdoor=outdoor, indoor=(22.0, 0.009), supply=supply,
        humidity_control=True,
    )
    assert_allclose([unit.T_mix, unit.x_mix], outdoor, rtol=0, atol=1e-12)
    assert_allclose([unit.T_sup, unit.x_sup], supply, rtol=0, atol=1e-12)
    water_transfer = DRY_AIR_FLOW * (supply[1] - outdoor[1])
    assert water_transfer * mode > 0.0
    assert_allclose(unit.AHU_demand_lat / H_VAPOR_AT_ZERO, water_transfer, rtol=0, atol=1e-14)

    if mode == 1:
        coil_outlet = (unit.T_ph, outdoor[1])
        postheat_inlet = (unit.T_as, supply[1])
        assert unit.T_ph > outdoor[0]
        assert unit.T_as < unit.T_ph
        # Ideal adiabatic humidification adds water at constant air enthalpy.
        assert_allclose(_enthalpy(coil_outlet), _enthalpy(postheat_inlet), rtol=0, atol=1e-8)
        assert unit.sat_Dem == 0.0
    else:
        coil_outlet = postheat_inlet = (unit.T_de, supply[1])
        assert unit.T_de < supply[0] < outdoor[0]
        assert unit.preh_deu_Dem < 0.0
    assert unit.posth_Dem > 0.0
    assert_allclose(
        [unit.preh_deu_Dem, unit.posth_Dem, unit.AHU_demand],
        DRY_AIR_FLOW * np.array([
            _enthalpy(coil_outlet) - _enthalpy(outdoor),
            _enthalpy(supply) - _enthalpy(postheat_inlet),
            _enthalpy(supply) - _enthalpy(outdoor),
        ]),
        rtol=0, atol=1e-8,
    )

    # Coil sensible reports use dry-air cp. The ideal saturator instead
    # assigns the negative of its reference latent load to sensible.
    coil_temperature_change = coil_outlet[0] - outdoor[0] + supply[0] - postheat_inlet[0]
    saturator_sensible = -water_transfer * H_VAPOR_AT_ZERO if mode == 1 else 0.0
    reported_sensible = DRY_AIR_FLOW * CP_DRY * coil_temperature_change + saturator_sensible
    coil_vapor_sensible = DRY_AIR_FLOW * CP_VAPOR * (
        coil_outlet[0] * coil_outlet[1] - outdoor[0] * outdoor[1]
        + supply[0] * supply[1] - postheat_inlet[0] * postheat_inlet[1]
    )
    assert_allclose(unit.AHU_demand_sens, reported_sensible, rtol=0, atol=1e-8)
    assert_allclose(
        unit.AHU_demand - unit.AHU_demand_sens - unit.AHU_demand_lat,
        coil_vapor_sensible, rtol=0, atol=1e-8,
    )


@pytest.mark.parametrize("offset", [-8.0, 0.0, 3.0], ids=["below-outlet", "at-outlet", "above-outlet"])
def test_ahu_heating_bypass_uses_adiabatic_outlet_as_supply_floor(monkeypatch, offset):
    outdoor, target_ratio = (29.0, 0.005), 0.007
    inlet_enthalpy = _enthalpy(outdoor)
    outlet_capacity = CP_DRY + CP_VAPOR * target_ratio
    outlet_temperature = (inlet_enthalpy - H_VAPOR_AT_ZERO * target_ratio) / outlet_capacity
    requested_temperature = outlet_temperature + offset
    unit = _operate(
        monkeypatch, mode=1, outdoor=outdoor, indoor=(22.0, 0.007),
        supply=(requested_temperature, target_ratio), humidity_control=True,
    )
    expected_supply = max(requested_temperature, outlet_temperature)
    water_added = DRY_AIR_FLOW * (target_ratio - outdoor[1])
    reheat = DRY_AIR_FLOW * outlet_capacity * max(offset, 0.0)
    assert_allclose([unit.T_as, unit.x_as, unit.h_as], [outlet_temperature, target_ratio, inlet_enthalpy],
                    rtol=0, atol=1e-8)
    assert_allclose([unit.T_sup, unit.x_sup], [expected_supply, target_ratio], rtol=0, atol=1e-12)
    assert_allclose(
        [unit.preh_deu_Dem, unit.sat_Dem, unit.posth_Dem, unit.AHU_demand],
        [0.0, 0.0, reheat, reheat], rtol=0, atol=1e-8,
    )
    assert_allclose(unit.AHU_demand_lat, H_VAPOR_AT_ZERO * water_added, rtol=0, atol=1e-8)
    sensible = DRY_AIR_FLOW * CP_DRY * max(offset, 0.0) - H_VAPOR_AT_ZERO * water_added
    assert_allclose(unit.AHU_demand_sens, sensible, rtol=0, atol=1e-8)


@pytest.mark.parametrize("offset", [-0.02, 0.0, 0.02], ids=["preheat", "threshold", "bypass"])
def test_ahu_heating_preheater_threshold(monkeypatch, offset):
    inlet_ratio, target_ratio = 0.005, 0.007
    # Saturation temperature at x=0.007 and the AHU's reference pressure.
    # This boundary condition is from the existing saturation model.
    dew_point = 8.742184871695759
    saturation_enthalpy = _enthalpy((dew_point, target_ratio))
    inlet_capacity = CP_DRY + CP_VAPOR * inlet_ratio
    threshold = (saturation_enthalpy - H_VAPOR_AT_ZERO * inlet_ratio) / inlet_capacity
    outdoor = (threshold + offset, inlet_ratio)
    unit = _operate(
        monkeypatch, mode=1, outdoor=outdoor, indoor=(22.0, 0.007),
        supply=(22.0, target_ratio), humidity_control=True,
    )
    humidifier_enthalpy = max(_enthalpy(outdoor), saturation_enthalpy)
    temperature = (humidifier_enthalpy - H_VAPOR_AT_ZERO * target_ratio) / (
        CP_DRY + CP_VAPOR * target_ratio
    )
    assert_allclose([unit.h_as, unit.T_as], [humidifier_enthalpy, temperature], rtol=0, atol=1e-8)
    assert_allclose(unit.preh_deu_Dem, DRY_AIR_FLOW * inlet_capacity * max(-offset, 0.0),
                    rtol=0, atol=1e-8)
    assert_allclose(unit.posth_Dem, DRY_AIR_FLOW * (_enthalpy((22.0, target_ratio)) - humidifier_enthalpy),
                    rtol=0, atol=1e-8)


@pytest.mark.parametrize(
    ("mode", "humidity_control", "inlet_ratio", "expected_supply", "has_cooling"),
    [
        (1, True, 0.007, (29.0, 0.007), False),
        (1, True, 0.008, (29.0, 0.008), False),
        (1, False, 0.005, (29.0, 0.005), False),
        (0, True, 0.005, (29.0, 0.005), False),
        (-1, True, 0.005, (16.0, 0.005), True),
    ],
    ids=["equal-humidity", "excess-inlet-humidity", "sensible-only", "fan", "cooling"],
)
def test_ahu_warm_air_mode_guards(monkeypatch, mode, humidity_control, inlet_ratio, expected_supply, has_cooling):
    outdoor = (29.0, inlet_ratio)
    unit = _operate(
        monkeypatch, mode=mode, outdoor=outdoor, indoor=(22.0, 0.007),
        supply=(16.0, 0.007), humidity_control=humidity_control,
    )
    assert_allclose([unit.T_sup, unit.x_sup], expected_supply, rtol=0, atol=1e-12)
    coil_load = DRY_AIR_FLOW * (_enthalpy(expected_supply) - _enthalpy(outdoor))
    assert_allclose([unit.preh_deu_Dem, unit.posth_Dem, unit.AHU_demand, unit.AHU_demand_lat],
                    [coil_load, 0.0, coil_load, 0.0], rtol=0, atol=1e-8)
    assert (unit.preh_deu_Dem < 0.0) == has_cooling


def _humidity_ratio_at_pressure(vapor_pressure):
    return 0.622 * vapor_pressure / (101325.0 - vapor_pressure)


def _assert_temperature_only_cooling(unit, inlet, outlet, flow):
    """Derive the air-side and reference latent loads from the two states."""
    total = flow * (_enthalpy(outlet) - _enthalpy(inlet))
    latent = flow * H_VAPOR_AT_ZERO * (outlet[1] - inlet[1])
    assert_allclose([unit.T_mix, unit.x_mix], inlet, rtol=0, atol=1e-12)
    assert_allclose([unit.T_sup, unit.x_sup], outlet, rtol=0, atol=1e-12)
    assert_allclose([unit.h_mix, unit.h_sup], [_enthalpy(inlet), _enthalpy(outlet)], rtol=0, atol=1e-8)
    assert_allclose(
        [unit.AHU_demand, unit.AHU_demand_sens, unit.AHU_demand_lat],
        [total, total - latent, latent], rtol=0, atol=1e-8,
    )
    assert_allclose(unit.AHU_demand_sens + unit.AHU_demand_lat, unit.AHU_demand, rtol=0, atol=1e-10)
    assert unit.AHU_demand <= 0.0
    assert (unit.preh_deu_Dem, unit.preh_deu_Dem_sens, unit.preh_deu_Dem_lat) == (
        unit.AHU_demand, unit.AHU_demand_sens, unit.AHU_demand_lat,
    )
    assert (unit.posth_Dem, unit.posth_Dem_sens, unit.posth_Dem_lat, unit.sat_Dem) == (0.0,) * 4


@pytest.mark.parametrize(
    ("outdoor", "supply_request", "expected_ratio", "flow_fraction"),
    [
        ((31.0, 0.016), (10.0, 0.006), _humidity_ratio_at_pressure(0.99 * SATURATION_PRESSURE_AT_10C), FLOW_FRACTION),
        ((31.0, 0.006), (16.0, 0.005), 0.006, FLOW_FRACTION),
        ((31.0, 0.016), (10.0, 0.006), _humidity_ratio_at_pressure(0.99 * SATURATION_PRESSURE_AT_10C), 0.0),
    ],
    ids=["wet", "dry", "no-airflow"],
)
def test_ahu_temperature_only_cooling_load_and_condensate(
    monkeypatch, outdoor, supply_request, expected_ratio, flow_fraction,
):
    # Wet points retain the existing 99%-RH saturation model. The scheduled
    # humidity ratio is ignored by temperature-only control.
    unit = _operate(
        monkeypatch, mode=-1, outdoor=outdoor, indoor=(24.0, 0.009), supply=supply_request,
        flow_fraction=flow_fraction,
    )
    flow = 1.2 * VOLUME_FLOW * flow_fraction
    _assert_temperature_only_cooling(unit, outdoor, (supply_request[0], expected_ratio), flow)
    if not flow:
        assert unit.electric_consumption_W[0] == 0.0


@pytest.mark.parametrize(
    ("pressure_offset", "clips"),
    [(-0.001, False), (0.0, False), (0.005, False), (0.02, True)],
    ids=["below-saturation", "at-saturation", "within-tolerance", "above-tolerance"],
)
def test_ahu_temperature_only_cooling_saturation_tolerance(monkeypatch, pressure_offset, clips):
    # Obtain the current saturation pressure as a boundary condition. The
    # vapor mass and enthalpy checks use the resulting inlet and outlet states.
    target_temperature = 10.0
    psat = SATURATION_PRESSURE_AT_10C
    inlet = (31.0, _humidity_ratio_at_pressure(psat + pressure_offset))
    outlet_ratio = _humidity_ratio_at_pressure(0.99 * psat) if clips else inlet[1]
    unit = _operate(
        monkeypatch, mode=-1, outdoor=inlet, indoor=(24.0, 0.009),
        supply=(target_temperature, 0.006),
    )
    _assert_temperature_only_cooling(unit, inlet, (target_temperature, outlet_ratio), DRY_AIR_FLOW)


@pytest.mark.parametrize("requested_temperature", [31.0, 35.0], ids=["at-inlet", "above-inlet"])
def test_ahu_temperature_only_cooling_does_not_heat(monkeypatch, requested_temperature):
    inlet = (31.0, 0.016)
    unit = _operate(
        monkeypatch, mode=-1, outdoor=inlet, indoor=(24.0, 0.009),
        supply=(requested_temperature, 0.006),
    )
    _assert_temperature_only_cooling(unit, inlet, inlet, DRY_AIR_FLOW)


@pytest.mark.parametrize("mode", [0, -1], ids=["fan", "humidity-controlled-cooling"])
def test_ahu_cooling_routing_keeps_other_control_modes(monkeypatch, mode):
    inlet, request = (31.0, 0.016), (10.0, 0.006)
    unit = _operate(
        monkeypatch, mode=mode, outdoor=inlet, indoor=(24.0, 0.009), supply=request,
        humidity_control=mode == -1,
    )
    if mode == 0:
        assert_allclose([unit.T_sup, unit.x_sup], inlet, rtol=0, atol=1e-12)
        assert (unit.preh_deu_Dem, unit.posth_Dem, unit.AHU_demand) == (0.0,) * 3
    else:
        assert_allclose([unit.T_sup, unit.x_sup], request, rtol=0, atol=1e-12)
        assert unit.preh_deu_Dem < 0.0 < unit.posth_Dem
        assert_allclose(unit.preh_deu_Dem + unit.posth_Dem,
                        DRY_AIR_FLOW * (_enthalpy(request) - _enthalpy(inlet)), rtol=0, atol=1e-8)
