"""Factorial BESTEST diagnostics. Run from the checkout with calibration dependencies."""
import argparse
import json
from itertools import permutations
from pathlib import Path

import numpy as np

from calibration import PEERS, SOLVERS, SimpleWindow, WeatherFile, bestest, fetch
from eureca.building.thermal_zone import _SolarInputs


# Updated BESTEST report, tables 5-11 and 5-12. The last entry is the
# hemispherical coefficient for diffuse radiation, not another beam angle.
ANGLES = np.arange(0, 91, 10)
SHGC = np.array([.769, .768, .766, .761, .748, .718, .651, .509, .267, 0., .670])
TRANS = np.array([.703, .702, .699, .692, .678, .646, .577, .438, .208, 0., .601])
FACTORS = ("solar", "glazing", "floor")


class WindowSolar(_SolarInputs):
    """Keep window optics independent of the thermal network's U-value."""

    def __init__(self, beam=False, diffuse=False):
        super().__init__()
        self.beam = beam
        self.diffuse = diffuse
        self.original = SimpleWindow("double", 2.7, .789, frame_factor=.001,
                                     shading_coef_int=1., shading_coef_ext=1.)

    def glazing(self, irradiance, window, component=""):
        beam, diffuse = super().glazing(irradiance, self.original, component)
        values = {"": SHGC, "_rad": TRANS, "_conv": SHGC - TRANS}[component]
        if self.beam:
            beam = np.interp(irradiance["AOI"], ANGLES, values[:-1])
        if self.diffuse:
            diffuse = float(values[-1])
        return beam, diffuse


def attribution(heating):
    """Average each factor's marginal reduction over all six possible orders."""
    contributions = dict.fromkeys(FACTORS, 0.)
    orders = list(permutations(FACTORS))
    for order in orders:
        mask = 0
        for bit in order:
            new = mask | (1 << FACTORS.index(bit))
            contributions[bit] += (heating[mask] - heating[new]) / len(orders)
            mask = new
    return contributions


def diagnose(weather, case, model, density):
    runs = {}
    heat = []
    for mask in range(8):
        active = [name for i, name in enumerate(FACTORS) if mask & (1 << i)]
        result = bestest(weather, case, model, infiltration_density=density,
                         mirror_floor="floor" in active, window_u=2.1 if "glazing" in active else 2.7,
                         solar=WindowSolar(beam="solar" in active, diffuse="solar" in active))
        runs["+".join(active) or "baseline"] = {k: v["value"] for k, v in result.items()}
        heat.append(result["heating_MWh"]["value"])
    for name, optics, u in (("beam_only", WindowSolar(beam=True), 2.7),
                            ("diffuse_only", WindowSolar(diffuse=True), 2.7),
                            ("intermediate_u", WindowSolar(), 2.4)):
        run = bestest(weather, case, model, infiltration_density=density, window_u=u, solar=optics)
        runs[name] = {k: v["value"] for k, v in run.items()}
    maximum = PEERS[case][0][1]
    return dict(runs=runs, contributions_MWh=attribution(heat),
                baseline_excess_MWh=heat[0]-maximum, combined_minus_max_MWh=heat[-1]-maximum)


def study(weather):
    south = weather.hourly_data_irradiances[0][90]
    gains = {}
    for tabulated in (False, True):
        solar = WindowSolar(beam=tabulated, diffuse=tabulated)
        beam, diffuse = solar.glazing(south, solar.original)
        gains["tabulated" if tabulated else "baseline"] = {
            "beam_MWh": float(np.sum(beam*south["direct"])*12*.999/1e6),
            "diffuse_MWh": float(np.sum(diffuse*(south["global"]-south["direct"]))*12*.999/1e6),
        }
    result = {"inward_window_gains": gains}
    pressure_density = 1.2 * float(np.mean(weather.hourly_data["out_air_pressure"])) / 101325.
    for name, density in (("nominal", 1.2), ("pressure_adjusted", pressure_density)):
        result[name] = {str(c): {m: diagnose(weather, c, m, density) for m in SOLVERS}
                        for c in PEERS}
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
