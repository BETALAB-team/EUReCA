"""Optional compiled hourly solver for zones with prescribed airflow and parametrized systems."""
from copy import copy

import numpy as np
from numba import config, njit

from .physics import _sensible_balance as sb
from .physics.fluids_properties import air_properties, vapour_properties
from .system.air_handling_unit import AirHandlingUnit
from .system.pv_system import _without_storage
from .system.systems import HeatingFromParams, CoolingFromParams, Heating_EN15316, Cooling_EN15316
from .thermal_zone import ThermalZone

# Reuse the same forcing equations as the interactive timestep solver.
_load1 = njit(inline="always")(sb._rhs_1c_load_values)
_temp1 = njit(inline="always")(sb._rhs_1c_temperature_values)
_load2 = njit(inline="always")(sb._rhs_2c_load_values)
_temp2 = njit(inline="always")(sb._rhs_2c_temperature_values)


def _network(z, model, inf, vent, dt):
    """Build the thermal network for one pair of airflow conductances."""
    sigmas = (z.heating_sigma[model], z.cooling_sigma[model])
    if model == "1C":
        c = sb._Coefficients1C(z.Htr_is, z.Htr_w, z.Htr_ms, z.Htr_em, z.Cm,
                               z._air_thermal_capacity, dt)
        load = sb._matrix_1c_load(sb._Matrix1CLoadInputs.from_coefficients(c, inf, vent))
        control = [sb._matrix_1c_temperature(
            sb._Matrix1CTemperatureInputs.from_coefficients(c, *s)) for s in sigmas]
    else:
        c = sb._Coefficients2C(z.RrestAW, z.R1AW, z.RalphaStarAW, z.RalphaStarIL,
                               z.RalphaStarIW, z.R1IW, z.C1AW, z.C1IW,
                               z._air_thermal_capacity, dt)
        inf = 1 / inf if inf else 1e20
        vent = 1 / vent if vent else 1e20
        load = sb._matrix_2c_load(sb._Matrix2CLoadInputs.from_coefficients(c, inf, vent))
        control = [sb._matrix_2c_temperature(
            sb._Matrix2CTemperatureInputs.from_coefficients(c, *s)) for s in sigmas]
    return c, inf, vent, np.linalg.inv(np.stack([load, *control])), np.asarray(sigmas, float)


def _scheduled_network(z, model, inf, vent):
    """Reuse one network per distinct pair of prescribed mass flows."""
    cp = air_properties["specific_heat"]
    if np.all(inf == inf[0]) and np.all(vent == vent[0]):
        c, i, v, inv, sigma = _network(z, model, inf[0] * cp, vent[0] * cp, 3600.)
        # One network for the entire year. Avoid stacking the inverse again.
        return c, np.array([[i, v]]), inv[None, ...], sigma, np.zeros(len(inf), dtype=np.intp)
    pairs, index = np.unique(np.column_stack((inf, vent)), axis=0, return_inverse=True)
    index = index.reshape(-1)
    networks = [_network(z, model, i * cp, v * cp, 3600.) for i, v in pairs]
    # The 1C equations use conductances, while 2C uses their reciprocals.
    coefficients, _, _, _, sigma = networks[0]
    thermal_flows = np.array([(n[1], n[2]) for n in networks])
    inverses = np.stack([n[3] for n in networks])
    return coefficients, thermal_flows, inverses, sigma, index


@njit(inline="always")
def _dot3(inv, m, row, q):
    return inv[m, row, 0]*q[0] + inv[m, row, 1]*q[1] + inv[m, row, 2]*q[2]


@njit(inline="always")
def _dot(inv, m, row, q):
    value = _dot3(inv, m, row, q)
    value += inv[m, row, 3]*q[3] + inv[m, row, 4]*q[4] + inv[m, row, 5]*q[5]
    return value


@njit(inline="always")
def _iso(network, state, outdoor, supply, gains, limits, areas):
    c, inf, vent, inv, sigma = network
    air, mass, _ = state
    f = sb._Forcing1C(air, mass, inf, vent, outdoor, supply, gains[0], gains[1], gains[2])
    low, high, maximum, minimum = limits
    power = 0.
    m = 0
    q = _load1(c, f, 0., 0., power)
    temp = _dot3(inv, m, 0, q)
    for i in range(2):
        if (temp < low if i == 0 else temp > high):
            temp = low if i == 0 else high
            m = i+1
            q = _temp1(c, f, temp)
            power = _dot3(inv, m, 0, q)
            if (power > maximum if i == 0 else power < minimum):
                power = maximum if i == 0 else minimum
                m = 0
                q = _load1(c, f, sigma[i, 0], sigma[i, 1], power)
                temp = _dot3(inv, m, 0, q)
    mass = _dot3(inv, m, 2, q)
    return temp, mass, mass, _dot3(inv, m, 1, q), power


@njit(inline="always")
def _vdi(network, state, outdoor, supply, gains, limits, areas):
    c, inf, vent, inv, sigma = network
    air, outer, inner = state
    f = sb._Forcing2C(air, outer, inner, inf, vent, gains[3], outdoor, supply,
                      gains[0], gains[1], gains[2])
    low, high, maximum, minimum = limits
    power = 0.
    m = 0
    q = _load2(c, f, 0., 0., 0.)
    temp = _dot(inv, m, 3, q)
    for i in range(2):
        if (temp < low if i == 0 else temp > high):
            temp = low if i == 0 else high
            m = i+1
            q = _temp2(c, f, temp)
            power = _dot(inv, m, 3, q)
            if (power > maximum if i == 0 else power < minimum):
                power = maximum if i == 0 else minimum
                m = 0
                q = _load2(c, f, power*sigma[i, 0], power*sigma[i, 1], power*sigma[i, 2])
                temp = _dot(inv, m, 3, q)
    wall, total = areas
    radiant = _dot(inv, m, 1, q)*wall/total + _dot(inv, m, 4, q)*(1-wall/total)
    return temp, _dot(inv, m, 0, q), _dot(inv, m, 5, q), radiant, power


@njit(inline="always")
def _sat(t):
    if t < 0:
        return 610.5*np.exp(21.875*t/(265.5+t))
    return 610.5*np.exp(17.269*t/(237.3+t))


@njit(inline="always")
def _supply(mode, target, flow, outdoor, humidity, air, x, params):
    cp, latent, cv, pressure, recovery, moisture, ratio = params
    sat = _sat(outdoor)
    if pressure*humidity/(0.622+humidity) - sat > 0.01:
        humidity = 0.99*0.622*sat/(pressure-0.99*sat)
    if mode == 0:
        return outdoor, humidity, 0., 0.
    t_hr = outdoor
    if (air-outdoor)*mode > 0:
        t_hr += recovery*(air-outdoor)
    else:
        ratio = 1.
    if (x-humidity)*mode > 0:
        humidity += moisture*(x-humidity)
    h = ratio*(cp*t_hr+(latent+cv*t_hr)*humidity) + (1-ratio)*(cp*air+(latent+cv*air)*x)
    xs = ratio*humidity + (1-ratio)*x
    mix = (h-latent*xs)/(cp+cv*xs)
    if mode == 1:
        target = max(target, mix)
        return target, xs, 0., flow*cp*(target-mix)
    if target > mix:
        return mix, xs, 0., 0.
    sat = _sat(target)
    if pressure*xs/(0.622+xs) - sat > 0.01:
        xs = 0.99*0.622*sat/(pressure-0.99*sat)
    return target, xs, flow*(cp*target+(latent+cv*target)*xs-h), 0.


def _compile_zone(is_iso):
    """Specialize on a stable boolean so compiled code is reusable across processes."""
    @njit(cache=True)
    def _zone(networks, state, x, weather, gains, bands, powers, areas, flows,
              ahu, operation, supply_t, supply_x, water, start, loads, outputs):
        outdoor, humidity, pressure = weather
        infiltration, ventilation, mass, dt, latent, cv = flows
        coefficients, thermal_flows, inverses, sigma, index = networks
        heat, cool, dhw = loads
        ta, operative, radiant, rh, sensible, vapour, preheat, postheat = outputs
        air, outer, inner = state
        for j in range(len(heat)):
            t = j-start
            inf, vent = infiltration[t], ventilation[t]
            k = index[t]
            network = (coefficients, thermal_flows[k, 0], thermal_flows[k, 1], inverses[k], sigma)
            ts, xs, pre, post = _supply(operation[t], supply_t[t], vent, outdoor[t],
                                        humidity[t], air, x, ahu)
            supply_t[t], supply_x[t] = ts, xs
            limits = bands[0][t], bands[1][t], powers[0], powers[1]
            forcing = gains[0][t], gains[1][t], gains[2][t], gains[3][t]
            if is_iso:
                solution = _iso(network, (air, outer, inner), outdoor[t], ts, forcing, limits, areas)
            else:
                solution = _vdi(network, (air, outer, inner), outdoor[t], ts, forcing, limits, areas)
            air, outer, inner, mrt, power = solution
            sat = _sat(air)
            p = pressure[t]
            source = gains[4][t]
            previous = x
            x = (inf*humidity[t]+vent*xs+source+mass*previous/dt)/(inf+vent+mass/dt)
            relative = p*x/(0.622+x)/sat
            load = 0.
            if relative < bands[2][t] or relative > bands[3][t]:
                target = bands[2][t] if relative < bands[2][t] else bands[3][t]
                partial = min(max(target, 0.), 1.)*sat
                x = 0.622*(partial/(p-partial))
                enthalpy = latent+cv*air
                load = -((inf*(humidity[t]-x)+vent*(xs-x)-mass*(x-previous)/dt)*enthalpy
                         + source*enthalpy)
                relative = p*x/(0.622+x)/sat
            heat[j] = heat[j]+max(power, 0.)+max(pre, 0.)+post+max(load, 0.)
            cool[j] = cool[j]+min(power, 0.)+min(pre, 0.)+min(load, 0.)
            dhw[j] += water[t]
            if t >= 0:
                ta[t], operative[t], radiant[t], rh[t] = air, (mrt+air)/2, mrt, relative
                sensible[t], vapour[t] = power/1000, load/1000
                preheat[t], postheat[t] = pre/1000, post/1000
        return air, outer, inner, x

    return _zone


_zone_iso = _compile_zone(True)
_zone_vdi = _compile_zone(False)


@njit(cache=True)
def _tank(water, start, solar, tank, outputs):
    charge, percent, design, minimum, maximum, rate, losses = tank
    mode, stored, fraction, charging = outputs
    for j in range(len(water)):
        t = j-start
        loss = design*(losses*max(1., percent))/100
        charge = charge + solar[t] - water[j] - loss
        active = charge < minimum
        extra = min(design-charge, rate) if active else 0.
        charge += extra
        if charge > maximum:
            charge -= charge-maximum
        percent = charge/design*100
        if t >= 0:
            mode[t], stored[t], fraction[t], charging[t] = active, charge/1000, percent, extra
    return charge, percent


def _annual_vector(a):
    return isinstance(a, np.ndarray) and a.shape == (8760,) and a.dtype in (np.float64, np.int64)


def run(building, weather, warmup, results):
    """Advance all but the final hour, leaving public state publication to solve_timestep.

    Validate every zone before changing schedules. Negative warm-up indices
    wrap around the same supply arrays that the timestep solver updates.
    """
    if config.DISABLE_JIT:
        return False
    h, c = building.heating_system, building.cooling_system
    if (type(h) not in (HeatingFromParams, Heating_EN15316)
            or type(c) not in (CoolingFromParams, Cooling_EN15316)
            or h.dhw_tank_design_charge <= 0
            or "solve_system" in vars(h) or "solve_system" in vars(c)
            or "dhw_tank_solver" in vars(h)):
        return False
    if hasattr(h, "solar_gain") and getattr(h.solar_gain, "ndim", None) != 1:
        return False
    solar = h.solar_gain.to_numpy() if hasattr(h, "solar_gain") else np.zeros(8760)
    climate = tuple(weather.hourly_data[key] for key in
                    ("out_air_db_temperature", "out_air_specific_humidity", "out_air_pressure"))
    if not all(map(_annual_vector, (*climate, solar))):
        return False
    model = building._model
    zones = building._thermal_zones_list
    plans = []
    for z in zones:
        if type(z) is not ThermalZone or z.natural_ventilation is not None:
            return False
        a = z.air_handling_unit
        if (type(a) is not AirHandlingUnit or a.humidity_control
                or "air_handling_unit_calc" in vars(a)
                or any(name in vars(z) for name in ("solve_timestep", "latent_balance",
                                                     "sensible_balance_1C", "sensible_balance_2C"))):
            return False
        inf, vent = z.infiltration_air_flow_rate, a.air_flow_rate_kg_S
        ts, xs = a.supply_temperature.schedule, a.supply_specific_humidity.schedule
        op = a.ahu_operation.schedule
        bands = tuple(s.schedule for band in (z._temperature_setpoint, z._humidity_setpoint)
                      for s in (band.schedule_lower, band.schedule_upper))
        if model == "1C":
            gains = z.phi_ia, z.phi_st, z.phi_m, z.phi_m, z.latent_load
            areas = 0., 1.
        else:
            gains = z.Q_il_kon_I, z.Q_il_str_aw, z.Q_il_str_iw, z.theta_eq_tot, z.latent_load
            areas = z.Aaw_tot, z.Araum_tot
        if (not all(map(_annual_vector, (inf, vent, ts, xs, op, *bands, *gains,
                                         z.domestic_hot_water_demand, a.electric_consumption_W)))
                or not np.isfinite(inf).all() or not np.isfinite(vent).all()
                or not np.all((op == 0) | (op == 1) | (op == -1))
                or not ts.flags.writeable or not xs.flags.writeable
                or any(np.shares_memory(ts, plan[1]) for plan in plans)):
            return False
        try:
            network = _scheduled_network(z, model, inf, vent)
        except np.linalg.LinAlgError:
            # Singular control matrices may never be needed in free-floating zones.
            return False
        plans.append((network, ts, xs, op, gains, bands, areas, inf, vent))

    loads = np.zeros((3, 8759+warmup))
    for k, (z, plan) in enumerate(zip(zones, plans)):
        network, ts, xs, op, gains, bands, areas, inf, vent = plan
        a = z.air_handling_unit
        ahu = (a.cp_air, a.r_0, a.cpv, a.p_atm, a.sensible_heat_recovery_eff,
               a.latent_heat_recovery_eff, a.outdoor_air_ratio)
        flows = (inf, vent, air_properties["density"]*z._volume, 3600.,
                 vapour_properties["latent_heat"], vapour_properties["specific_heat"])
        outputs = tuple(results[key][:, k] for key in (
            "TZ Ta [°C]", "TZ To [°C]", "TZ Tmr [°C]", "TZ RH [-]", "TZ sensible load [kW]",
            "TZ latent load [kW]", "TZ AHU pre heater load [kW]", "TZ AHU post heater load [kW]"))
        solve = _zone_iso if model == "1C" else _zone_vdi
        air, outer, inner, x = solve(
            network, (z.Ta0, *z.Tm0), z.xm0, climate,
            gains, bands, (z.design_heating_system_power, z.design_sensible_cooling_system_power),
            areas, flows, ahu, op, ts, xs, z.domestic_hot_water_demand, warmup, loads, outputs)
        z.Ta0 = z.zone_air_temperature = air
        z.xm0 = z.zone_air_spec_humidity = x
        z.Tm0 = [outer, inner]
        z.nat_vent_air_flow_rate.fill(0.)
        for values in z.nat_vent_info["airflow_rate"].values():
            values.fill(0.)
        results["TZ AHU electric load [kW]"][:, k] = a.electric_consumption_W/1000
    results["AHU electric consumption [kWh]"][:, 0] = results["TZ AHU electric load [kW]"].sum(axis=1)
    tank = (h.dhw_tank_current_charge, h.dhw_tank_current_charge_perc, h.dhw_tank_design_charge,
            h.dhw_tank_minimum_charge, h.dhw_tank_maximum_charge, h.dhw_design_load,
            h.losses_discharging_rate)
    outputs = tuple(results[key][:, 0] for key in (
        "DHW tank charging mode [-]", "DHW tank charge [kWh]", "DHW tank charge [-]",
        "DHW tank charging rate [kW]"))
    h.dhw_tank_current_charge, h.dhw_tank_current_charge_perc = _tank(
        loads[2], warmup, solar, tank, outputs)

    # These equipment models have no memory beyond the tank. Reuse their
    # scalar dispatch equations on vectors without publishing arrays as state.
    heater, cooler = copy(h), copy(c)
    tank_wh = outputs[-1][:-1]
    heater._dispatch_energy(loads[0, warmup:], tank_wh)
    tank_wh /= 1000
    cooler.solve_system(loads[1, warmup:], weather, slice(0, -1), None, None)
    for attribute, metric, divisor in (
        ("gas", "gas consumption [Sm3]", 1.055),
        ("oil", "oil consumption [L]", 1),
        ("gasoline", "gasoline consumption [L]", 1),
        ("lpg", "LPG consumption [kg]", 1),
        ("coal", "coal consumption [kg]", 1),
        ("wood", "wood consumption [kg]", 1),
        ("pellet", "pellet consumption [kg]", 1),
        ("DH", "DH consumption [kWh]", 1000),
        ("electric", "electric consumption [kWh]", 1000),
    ):
        value = getattr(heater, attribute + "_consumption")
        if not np.isscalar(value) or value != 0:
            results["Heating system " + metric][:-1, 0] = value/divisor
    results["Cooling system electric consumption [kWh]"][:-1, 0] = cooler.electric_consumption/1000
    results["Solar Thermal Production [kWh]"][:, 0] = solar/1000
    results["Non-Renewable DHW [kWh]"][:] = results["DHW tank charging rate [kW]"]
    return True


@njit(cache=True)
def _window_minimum(net, window):
    out = np.empty_like(net)
    for i in range(len(net)):
        running = 0.
        minimum = np.inf
        for j in range(i, min(i+window, len(net))):
            running += net[j]
            minimum = min(minimum, running)
        out[i] = max(minimum, 0.)
    return out


@njit(cache=True)
def _battery(balance, initial, low, high, charge_eff, discharge_eff):
    state = np.empty_like(balance)
    change = np.zeros_like(balance)
    state[0] = initial
    for i in range(len(balance)):
        balance[i] = balance[i]*charge_eff if balance[i] >= 0 else balance[i]/discharge_eff
        if i:
            value = min(state[i-1]+balance[i-1], high)
            if value < low:
                value = low if state[i-1] >= low else max(value, 0.)
            state[i] = value
            change[i] = value-state[i-1]
    return state, change


def battery(pv, electricity, production):
    params = pv.battery_parameters
    voltage = params["voltage"]
    net = electricity-np.asarray(production)
    capacity = np.quantile(_window_minimum(net, 24), 0.8)/voltage
    params["capacity"] = capacity
    if capacity == 0:
        return _without_storage(electricity, production)
    balance = -net
    state, change = _battery(balance, params["initial_charge"]*voltage*capacity,
                             params["min_charge"]*voltage*capacity, params["max_charge"]*voltage*capacity,
                             params["charge_efficiency"], params["discharge_efficiency"])
    incoming = np.maximum(0., np.minimum(balance, change))
    outgoing = np.abs(np.minimum(0., np.maximum(balance, change)))
    return (state/voltage/capacity, incoming, outgoing, np.maximum(balance, 0.)-incoming,
            np.abs(np.minimum(balance, 0.))-outgoing, np.minimum(production, electricity))
