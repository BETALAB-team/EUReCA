"""Check BESTEST solar allocation against controlled and free-floating cases."""
import argparse
import json
from pathlib import Path

import numpy as np

from calibration import PEERS, SOLVERS, WeatherFile, bestest, fetch
from heating_bias import WindowSolar

# Buildings v9.1.0, Case600FF and Case900FF.
FF_PEERS = {
    600: dict(min_C=(-13.8, -9.9), mean_C=(24.3, 26.1), max_C=(62.4, 68.4)),
    900: dict(min_C=(.6, 2.2), mean_C=(24.5, 25.7), max_C=(43.3, 46.)),
}


def interior_solar(zone, model, weather, solar, forcing):
    """Table 5-13 applies only to sunlight transmitted through the south glass."""
    south = zone._surface_list[0]
    irradiance = weather.hourly_data_irradiances[0][90]
    transmitted, _ = solar.transmitted(irradiance, south.window, 1.)
    beam_and_diffuse = transmitted * south._glazed_area * (1 - south.window._frame_factor)
    air, surface, mass = forcing
    if model == "1C":
        # ISO already subtracts a window term. Replace it for transmitted light
        # only. There is no separate floor node, so retain the ISO mass share.
        existing_loss = zone.Htr_w / (9.1 * zone.Atot)
        return air, surface + (existing_loss - .035) * beam_and_diffuse, mass
    # In this box the finish is the only interior mass. Replace the area split
    # with 64.2% floor, 32.3% other surfaces, 3.5% lost through glazing.
    old_floor = (zone.Araum_tot - zone.Aaw_tot) / (zone.Araum_tot - south._area)
    shift = (.642 - old_floor) * beam_and_diffuse
    return air, surface - shift - .035 * beam_and_diffuse, mass + shift


def evaluate(weather, case, model, **kwargs):
    controlled = bestest(weather, case, model, **kwargs)
    floating = bestest(weather, case, model, free_float=True, **kwargs)
    outside = [key for key, entry in controlled.items() if not entry["in_range"]]
    for key, value in floating.items():
        low, high = FF_PEERS[case][key]
        if not low <= value <= high:
            outside.append(key)
    return {**{k: v["value"] for k, v in controlled.items()}, **floating,
            "outside_ranges": outside}


def study(weather):
    density = 1.2 * float(np.mean(weather.hourly_data["out_air_pressure"])) / 101325.
    result = {}
    for case in PEERS:
        result[case] = {}
        for model in SOLVERS:
            runs = {}
            for name, u, mirror, optics, rho in (
                    ("baseline", 2.7, False, False, 1.2),
                    ("glazing_floor", 2.1, True, False, 1.2),
                    ("pressure_glazing_floor", 2.1, True, False, density),
                    ("all_three", 2.1, True, True, 1.2),
                    ("pressure_all_three", 2.1, True, True, density)):
                for allocation in (False, True):
                    key = name + ("_allocated" if allocation else "")
                    runs[key] = evaluate(weather, case, model, window_u=u, mirror_floor=mirror,
                                         solar=WindowSolar(beam=optics, diffuse=optics),
                                         infiltration_density=rho,
                                         redistribute=interior_solar if allocation else None)
            if model == "1C":
                runs["full_floor_bound"] = evaluate(
                    weather, case, model, window_u=2.1, full_floor_capacity=True,
                    solar=WindowSolar(beam=True, diffuse=True), redistribute=interior_solar)
                runs["pressure_full_floor_bound"] = evaluate(
                    weather, case, model, window_u=2.1, full_floor_capacity=True,
                    solar=WindowSolar(), infiltration_density=density)
            result[case][model] = runs
    return {"free_float_peer_ranges": FF_PEERS, "runs": result}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path.home()/".cache"/"eureca-calibration")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    weather = WeatherFile(str(fetch(args.cache, "denver.epw")), year=2023, height_subdivisions=4)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(study(weather), indent=2, allow_nan=False) + "\n", encoding="utf-8")
