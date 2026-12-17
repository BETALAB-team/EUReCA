"""FLEXLAB empirical calibration and independent BESTEST-style diagnostic cases."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
from urllib.parse import quote
from urllib.request import urlopen

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from eureca.building.geometry.surface import Surface, SurfaceInternalMass
from eureca.building.physics.construction import Construction
from eureca.building.physics.material import Material
from eureca.building.physics.window import SimpleWindow
from eureca.building.thermal_zone import ThermalZone
from eureca.building.weather import WeatherFile
from eureca.building import _annual
from numba import njit

LAB = ("https://raw.githubusercontent.com/LBNL-ETA/FLEXLAB-ASHRAE140/"
       "265312ec3843c97d5a24b7d5671ee2891f326af6/")
DENVER = ("https://energyplus-weather.s3.amazonaws.com/north_and_central_america_wmo_region_4/"
          "USA/CO/USA_CO_Denver.Intl.AP.725650_TMY3/USA_CO_Denver.Intl.AP.725650_TMY3.epw")
DESTEST = ("https://raw.githubusercontent.com/ibpsa/project1-destest/"
           "ac1488189439b341df09dbfa13b47d1ef73e6650/Buildings/CE_1/Results/")
PEER_FILES = {
    "AixLib_SFD_1_1980s_1.csv": "b4cfedd8a997236528833251cc3abbbccbc24239b19137b2d1f4020c70f9a250",
    "Buildings_SFD_1_1980s_1.csv": "3785c8f22c3af3233662210a3f277b87571f33ecde8cfdb407969856f5655ecb",
    "DIMOSIM_SFD_1_1980s_1.csv": "1f243b6e92f07c0ddb682e7145ef9d5ccb482d4d469552339c0e3360816bc940",
    "IDEAS_SFD_1_1980s_1.csv": "09af1b2cc9d45b76e3242204d8f84beaf8d2ccf463fabc8cb282425c7d577050",
    "Trnsys_SFD_1_1980s_1.csv": "2f137a5c74e880630f8b8f85b9e3153309b2126a4f7245f288e3b36cf95a4352",
}
FILES = {
    **PEER_FILES,
    "Direct Validation Data/Air temperature.csv": "4acf940bd14959eaf5928d707ea23069477f440c736c6dbd7d96c5a1c5e852ea",
    "Direct Validation Data/Fan coil units.csv": "f6ec373a516c85e98214bf286387d1c09dc8ab82f891f2dbbaf58f59a1504794",
    "Input Data/Duct blaster.csv": "938737f6f923c519bc22cfd272d830aad715aac0f2d66a8997031bf31d8146ed",
    "Input Data/Internal heat gain rate.csv": "b2406f14eedab4bae634370c33618ddbbe250d73401c55b54c137aa2545d713e",
    "Input Data/Exterior surface temperature.csv": "7b511a998c12ef627593c64071fd32b98bba4499ee8047726bfb8a261776553b",
    "Input Data/Weather data.csv": "bf568d2ee4e59e8d19c8248ae533174c9a2b88abda6797bff381f4e6b7c6e9d0",
    "denver.epw": "434a76232cbfb4cf57dcb9b6e3329534aa5c0cd95c1d2d343bd18d06c0a6d860",
}


def fetch(cache, name):
    key = next(k for k in FILES if Path(k).name == name)
    path = cache / name
    if not path.exists():
        url = DESTEST + name if name in PEER_FILES else LAB + quote(key)
        if name == "denver.epw":
            url = DENVER
        with urlopen(url, timeout=90) as response:
            data = response.read()
        if hashlib.sha256(data).hexdigest() != FILES[key]:
            raise ValueError(f"Unexpected download for {key}")
        path.write_bytes(data)
    if hashlib.sha256(path.read_bytes()).hexdigest() != FILES[key]:
        raise ValueError(f"Checksum mismatch for {path}")
    return path


def measurements(cache):
    """Fixed PST, hour beginning, minute observations. Never impute cooling targets."""
    index = pd.date_range("2021-06-22", periods=7200, freq="min")

    def read(name):
        frame = pd.read_csv(fetch(cache, name + ".csv"), index_col=0, parse_dates=True)
        return frame.reindex(index)

    air = read("Air temperature")
    data = read("Exterior surface temperature").drop(columns=["Ground "])
    data["air"] = air.mean(axis=1).where(air.count(axis=1) >= 20)
    data["cooling"] = read("Fan coil units")["Total cooling rate [W]"]
    data["vent"] = read("Duct blaster")["Ventilation heat transfer rate [W]"]
    data["internal"] = read("Internal heat gain rate")["Internal heat gain rate [W]"]
    data["outdoor"] = read("Weather data")["3-OAT_South"]
    hourly = data.resample("h").mean()
    hourly["coverage"] = data.notna().all(axis=1).resample("h").sum()
    if not np.isfinite(hourly.to_numpy()).all():
        raise ValueError("Missing or non-finite hourly observations")
    return hourly


def assembly(name, layers, kind="ExtWall"):
    return Construction(name, [Material(f"{name}-{i}", *layer, thermal_absorptance=0.6)
                               for i, layer in enumerate(layers)], kind)


def box(width, depth, height, walls, roof, floor, glass=None, area=0.):
    corners = [(0., 0.), (width, 0.), (width, depth), (0., depth)]
    surfaces = []
    for i, wall in enumerate(walls):
        a, b = corners[i], corners[(i+1) % 4]
        points = ((*a, 0.), (*b, 0.), (*b, height), (*a, height))
        surfaces.append(Surface(wall.name, points, construction=wall, window=glass,
                                wwr=area/(width*height) if i == 0 else 0.))
    surfaces.append(Surface("ceiling", tuple((*p, height) for p in corners),
                            construction=roof, window=glass, wwr=0.))
    # The exposed finish is an internal mass. The highly insulated floor's
    # small steady conductance is added separately at its measured boundary.
    surfaces.append(SurfaceInternalMass("finish", width*depth, "IntFloor", construction=floor))
    zone = ThermalZone("cell", surfaces, net_floor_area=width*depth, volume=width*depth*height)
    zone._ISO13790_params()
    zone._VDI6007_params()
    return zone


def flexlab():
    # Representative center sections from the measured dataset, outside in.
    gypsum = (.0159, .16, 837., 801.)
    ply = (.0127, .115, 1213., 545.)
    sip = (.1842, .038, 1210., 29.)
    board = (.1016, .037, 1213., 29.)
    south = assembly("SouthWall", [(.0165, .597, 837., 1922.), (.0191, .035, 1213., 29.),
                                    ply, (.1524, .174, 1312., 105.9), gypsum])
    east = assembly("EastWall", [(.0762, .0504, 1228., 48.3), ply, sip, ply,
                                  (.1524, .023, 1500., 40.), gypsum])
    north = assembly("TemporaryNorthWall", [(.0127, .16, 837., 801.),
                                             (.1144, .0186, 1500., 31.65), (.0127, .16, 837., 801.)])
    west = assembly("WestWall", [gypsum, board, ply, sip, ply, board, gypsum])
    ceiling = assembly("DropCeiling", [(.178, .059, 1307., 1480.), (.0191, .057, 1331., 288.)], "Roof")
    floor = assembly("Floor", [ply], "IntFloor")
    # The foam-covered opening is represented by a separate conductance.
    zone = box(6.09, 7.59, 2.74, [south, east, north, west], ceiling, floor)
    return zone


def compile_series(kernel, *, temperature=False):
    @njit
    def series(network, state, outdoor, loads, low, high, areas, warmup):
        output = np.empty(len(outdoor))
        for i in range(-warmup, len(output)):
            limits = (low[i], high[i], np.inf, -np.inf)
            air, outer, inner, _, q = kernel(network, state, outdoor[i], 26.,
                                             loads[i], limits, areas)
            state = (air, outer, inner)
            if i >= 0:
                output[i] = air if temperature else q
        return output
    return series


SOLVERS = {"1C": compile_series(_annual._iso), "2C": compile_series(_annual._vdi)}


FREE_FLOAT = {"1C": compile_series(_annual._iso, temperature=True),
              "2C": compile_series(_annual._vdi, temperature=True)}


def simulate(z, model, outdoor, equivalent, conductance, gains, low, high, warmup=0,
             *, free_float=False):
    """Return sensible power in W, or unconditioned air temperature in °C."""
    z.heating_sigma = z.cooling_sigma = {"1C": (0., 1.), "2C": (0., 0., 1.)}
    network = _annual._network(z, model, conductance, 0., 3600.)
    state = (float(z.Ta0), float(z.Tm0[0]), float(z.Tm0[1]))
    loads = np.column_stack((*gains, equivalent))
    if free_float:
        low, high = np.full(len(outdoor), -np.inf), np.full(len(outdoor), np.inf)
    solver = FREE_FLOAT[model] if free_float else SOLVERS[model]
    return solver(network, state, outdoor, loads, low, high, (z.Aaw_tot, z.Araum_tot), warmup)


def predict(zone, model, data, params):
    """Forward validation with measured zone air as the prescribed setpoint."""
    from copy import copy
    z = copy(zone)
    capacity, convective = params
    z.Cm *= capacity
    z.C1AW *= capacity
    z.C1IW *= capacity
    z.reset_init_values(T=data.air.iloc[0])
    boundary = np.zeros(len(data))
    for surface in z._surface_list[:-1]:
        boundary += surface._area * surface.construction._u_value * data[surface.construction.name].values
    boundary /= z.Htr_op
    # Flux corrections use the measured air target. Replace the modeled
    # south-wall patch with the covered window and add insulated floor losses.
    air = data.air.values
    south = z._surface_list[0].construction._u_value
    patch = 10.949 * (.350*(data.outdoor.values-air) - south*(data.SouthWall.values-air))
    floor = 46.4 / (.1016/.022 + .0127/.115 + .17) * (data.Floor.values-air)
    direct = data.internal.values*convective + data.vent.values + patch + floor
    radiant = data.internal.values*(1-convective)
    if model == "1C":
        second = radiant*(1-z.Am/z.Atot-z.Htr_w/(9.1*z.Atot))
        third = radiant*z.Am/z.Atot
    else:
        second = radiant*z.Aaw_tot/z.Araum_tot
        third = radiant*(z.Araum_tot-z.Aaw_tot)/z.Araum_tot
    return -simulate(z, model, boundary, boundary, 0., (direct, second, third), air, air)


def metrics(actual, predicted):
    # Positive bias means overprediction. Descriptive metrics, no fitted-DOF correction.
    error = np.asarray(predicted) - np.asarray(actual)
    mean = np.mean(actual)
    rmse = np.sqrt(np.mean(error**2))
    return dict(hours=len(error), rmse_W=float(rmse), mae_W=float(np.mean(abs(error))),
                nmbe_pct=float(100*error.mean()/mean), cvrmse_pct=float(100*rmse/mean))


def calibrate(data, model):
    zone = flexlab()
    eligible = data.coverage >= 45
    split = pd.Timestamp("2021-06-25")
    train = eligible & (data.index >= "2021-06-22 12:00") & (data.index < split)
    test = eligible & (data.index >= split)
    initial = [1., .50]
    fit_data = data.loc[data.index < split]
    mask = train.loc[fit_data.index].to_numpy()

    def residual(parameters):
        return (predict(zone, model, fit_data, parameters) - fit_data.cooling.to_numpy())[mask]

    fit = least_squares(residual, initial, bounds=([.5, .2], [2., 1.]))
    if not fit.success:
        raise RuntimeError(fit.message)
    baseline = predict(zone, model, data, initial)
    fitted = predict(zone, model, data, fit.x)
    result = dict(capacity_multiplier=float(fit.x[0]), convective_fraction=float(fit.x[1]),
                  active_bounds=fit.active_mask.tolist())
    for name, select in (("train", train), ("holdout", test)):
        result[name] = {key: metrics(data.cooling[select], value[select])
                        for key, value in (("baseline", baseline), ("fit", fitted))}
    return result, pd.DataFrame(dict(measured_W=data.cooling, baseline_W=baseline, fit_W=fitted,
                                    coverage_min=data.coverage, train=train, holdout=test))



PEERS = {
    600: [(3.993, 4.504), (5.432, 6.162), (3.020, 3.359), (5.422, 6.481)],
    900: [(1.379, 1.814), (2.267, 2.714), (2.443, 2.778), (2.556, 3.376)],
}


def floor_finish(case):
    return (.080, 1.130, 1000., 1400.) if case == 900 else (.025, .14, 1200., 650.)


def bestest(weather, case, model, *, infiltration_density=1.2, mirror_floor=False,
            window_u=2.7, solar=None, redistribute=None, free_float=False,
            full_floor_capacity=False, floor_capacity=None):
    """Keep the nominal case fixed unless running an explicit sensitivity check."""
    heavy = case == 900
    inner = ([(.0615, .04, 1400., 10.), (.1, .510, 1000., 1400.)] if heavy else
             [(.066, .04, 840., 12.), (.012, .16, 840., 950.)])
    wall = assembly("wall", [(.009, .14, 900., 530.), *inner])
    roof = assembly("roof", [(.019, .14, 900., 530.), (.1118, .04, 840., 12.),
                             (.010, .16, 840., 950.)], "Roof")
    finish = floor_finish(case)
    # The internal-mass formulation represents a partition with two exposed
    # faces. Mirror the finish across its insulated backing for a sensitivity
    # run only. The physical finish thickness in the loss term stays unchanged.
    floor = assembly("floor", [finish, finish] if mirror_floor else [finish], "IntFloor")
    if floor_capacity is not None or full_floor_capacity:
        if model != "1C" or mirror_floor or (full_floor_capacity and floor_capacity is not None):
            raise ValueError("Choose one floor capacity approximation for 1C")
        # Upper bound on accessible storage in the physical finish, J/(m² K).
        physical = finish[0] * finish[2] * finish[3]
        floor.k_est = physical if full_floor_capacity else floor_capacity
        if not 0 < floor.k_est <= physical:
            raise ValueError("Floor capacity must be positive and within physical storage")
    glass = SimpleWindow("double", window_u, .789, frame_factor=.001,
                         shading_coef_int=1., shading_coef_ext=1.)
    z = box(8., 6., 2.7, [wall]*4, roof, floor, glass, 12.)
    outdoor = np.asarray(weather.hourly_data["out_air_db_temperature"])
    gains = {"convective [W]": np.full(8760, 80.), "radiative [W]": np.full(8760, 120.)}
    if model == "1C":
        z.calculate_zone_loads_ISO13790(weather, _gains=gains, _solar=solar)
        forcing = (z.phi_ia, z.phi_st, z.phi_m)
        equivalent = outdoor
    else:
        z.calculate_zone_loads_VDI6007(weather, _gains=gains, _solar=solar)
        forcing = (z.Q_il_kon_I, z.Q_il_str_aw, z.Q_il_str_iw)
        equivalent = np.asarray(z.theta_eq_tot)
    if redistribute is not None:
        forcing = redistribute(z, model, weather, solar, forcing)
    conductance = 48 / ((1.007 if heavy else 1.003)/.04 + finish[0]/finish[1] + .21)
    conductance += z._volume*.414/3600 * 1000 * infiltration_density
    z.reset_init_values(T=20.)
    if free_float:
        temperature = simulate(z, model, outdoor, equivalent, conductance, forcing,
                               None, None, warmup=1200, free_float=True)
        return dict(min_C=float(temperature.min()), mean_C=float(temperature.mean()),
                    max_C=float(temperature.max()))
    power = simulate(z, model, outdoor, equivalent, conductance, forcing,
                     np.full(8760, 20.), np.full(8760, 27.), warmup=1200)
    heat, cool = np.maximum(power, 0), np.maximum(-power, 0)
    values = (heat.sum()/1e6, cool.sum()/1e6, heat.max()/1000, cool.max()/1000)
    keys = ("heating_MWh", "cooling_MWh", "peak_heating_kW", "peak_cooling_kW")
    return {key: dict(value=float(v), peer_range=[lo, hi], in_range=bool(lo <= v <= hi))
            for key, v, (lo, hi) in zip(keys, values, PEERS[case])}


def heating_sensitivity(weather, case, model):
    """Isolate weather-pressure and floor-storage effects without fitting loads."""
    density = 1.2 * float(np.mean(weather.hourly_data["out_air_pressure"])) / 101325.
    result = {"mean_density_kg_m3": density}
    for name, rho, mirror in (("pressure_only", density, False),
                              ("mirrored_floor_only", 1.2, True),
                              ("combined", density, True)):
        run = bestest(weather, case, model, infiltration_density=rho, mirror_floor=mirror)
        result[name] = {key: run[key]["value"] for key in ("heating_MWh", "cooling_MWh")}
    return result


def destest(cache):
    """CE1 peer energy only. Integrate the common 10-minute grid once."""
    energy = {}
    for name in PEER_FILES:
        q = pd.read_csv(fetch(cache, name), index_col=0)["Qheating_building_W"]
        if not np.array_equal(q.index, np.arange(52561)*600) or not np.isfinite(q).all():
            raise ValueError(f"Unexpected time series in {name}")
        values = q.to_numpy()
        energy[name.split("_")[0]] = float((values[1:] + values[:-1]).sum()/12e6)
    return {"peer_heating_MWh": energy}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path.home()/".cache"/"eureca-calibration")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--suite", choices=["all", "flexlab", "bestest", "destest"], default="all")
    args = parser.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    report = {}
    if args.suite in ("all", "flexlab"):
        data = measurements(args.cache)
        report["flexlab"] = {m: calibrate(data, m)[0] for m in SOLVERS}
    if args.suite in ("all", "bestest"):
        weather = WeatherFile(str(fetch(args.cache, "denver.epw")), year=2023, height_subdivisions=4)
        report["bestest"] = {str(c): {m: bestest(weather, c, m) for m in SOLVERS} for c in PEERS}
        report["heating_sensitivity"] = {
            str(c): {m: heating_sensitivity(weather, c, m) for m in SOLVERS} for c in PEERS
        }
    if args.suite in ("all", "destest"):
        report["destest"] = destest(args.cache)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
