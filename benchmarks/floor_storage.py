"""Daily storage of a single finish over the BESTEST floor insulation."""
import argparse
import json
from pathlib import Path

import numpy as np

from calibration import PEERS, WeatherFile, assembly, fetch, floor_finish
from heating_bias import WindowSolar
from solar_distribution import evaluate


def daily_capacity(finish, *, film=0., back=0.):
    """Stored energy amplitude per unit driving temperature, J/(m² K).

    film is the room-side resistance (m² K/W). back is conductance (W/m² K)
    to a fixed temperature through massless insulation, zero for adiabatic.
    """
    depth, conductivity, cp, rho = finish
    omega = 2*np.pi/86400
    gamma = np.sqrt(1j*omega*cp*rho/conductivity)
    y = conductivity*gamma
    # Propagate a unit rear temperature and rear flux back to the front.
    ch, sh = np.cosh(gamma*depth), np.sinh(gamma*depth)
    front_temperature = ch + back*sh/y
    front_flux = y*sh + back*ch
    driving_temperature = front_temperature + film*front_flux
    return float(abs((front_flux-back)/driving_temperature)/omega)


def capacities(case):
    finish = floor_finish(case)
    floor = assembly("floor", [finish], "IntFloor")
    mirror = assembly("mirror", [finish, finish], "IntFloor")
    back = 1 / (((1.007 if case == 900 else 1.003) / .04) + .21 - floor._R_si)
    return {
        "partition": float(floor.k_est),
        "mirror": float(mirror.k_est),
        "adiabatic_air": daily_capacity(finish, film=floor._R_si),
        "adiabatic_surface": daily_capacity(finish),
        "insulated_air": daily_capacity(finish, film=floor._R_si, back=back),
        "insulated_surface": daily_capacity(finish, back=back),
        "physical_limit": finish[0]*finish[2]*finish[3],
    }


def study(weather):
    density = 1.2*float(np.mean(weather.hourly_data["out_air_pressure"]))/101325.
    result = {}
    for case in PEERS:
        storage = capacities(case)
        runs = {}
        for label, u, rho in (("nominal", 2.7, 1.2), ("pressure_glazing", 2.1, density)):
            runs[label] = {}
            for name in ("partition", "mirror", "insulated_air", "insulated_surface", "physical_limit"):
                runs[label][name] = evaluate(weather, case, "1C", window_u=u, solar=WindowSolar(),
                                             infiltration_density=rho, floor_capacity=storage[name])
        result[case] = dict(capacity_J_m2K=storage, runs=runs)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path.home()/".cache"/"eureca-calibration")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    weather = WeatherFile(str(fetch(args.cache, "denver.epw")), year=2023, height_subdivisions=4)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(study(weather), indent=2, allow_nan=False) + "\n", encoding="utf-8")
