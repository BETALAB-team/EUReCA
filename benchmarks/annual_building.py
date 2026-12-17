"""Run from the checkout with python benchmarks/annual_building.py [1C|2C]."""
import argparse
import copy
import json
import logging
import os
from pathlib import Path
import random
import sys
import tempfile
from time import perf_counter_ns

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


def prepare(model):
    from eureca.config import load_config

    inputs = ROOT / "examples/district/inputs"
    settings = json.loads((inputs / "Example_District_Config.json").read_bytes())
    settings["model"]["Output path"] = "output"
    settings["simulation settings"].update({
        "start date": "01-01 00:00", "final date": "12-31 23:00",
        "time steps per hour": "1", "Building energy model": model,
    })
    load_config(settings)
    from eureca.city.city import City

    random.seed(1729)
    np.random.seed(1729)
    stock = json.loads((inputs / "Example_District - Copia.geojson").read_bytes())
    stock["features"] = [f for f in stock["features"] if f["properties"]["id"] == 18]
    Path("rb3.geojson").write_text(json.dumps(stock))
    city = City(city_model="rb3.geojson",
                epw_weather_file=str(inputs / "ITA_Venezia-Tessera.161050_IGDG.epw"),
                end_uses_types_file=str(inputs / "Schedules_total.xlsx"),
                envelope_types_file=str(inputs / "Materials.xlsx"),
                systems_templates_file=str(inputs / "systems.xlsx"),
                shading_calculation=True, building_model=model, output_folder="output")
    city.loads_calculation(region="Veneto")
    return next(iter(city.buildings_objects.values())), city.weather_file


def timed(building, weather, **kwargs):
    start = perf_counter_ns()
    result = building.simulate(weather, **kwargs)
    return result, (perf_counter_ns()-start)/1e6


def benchmark(model, repeat):
    building, weather = prepare(model)
    reference = copy.deepcopy(building)
    expected, baseline = timed(reference, weather, accelerated=False)
    first, cold = timed(copy.deepcopy(building), weather)
    from eureca.building import _annual

    kernel = _annual._zone_iso if model == "1C" else _annual._zone_vdi
    assert kernel.signatures, "The benchmark unexpectedly used the fallback solver"
    assert first.shape == (8760, 82)
    pd.testing.assert_frame_equal(first, expected, atol=1e-9, rtol=1e-10)
    error = np.nanmax(np.abs(first.to_numpy()-expected.to_numpy()))
    print(f"{model} reference {baseline:.3f} ms, first accelerated call {cold:.3f} ms, "
          f"max absolute error {error:.3g}")
    # Restore the mutable inputs between timings, including the wraparound warm-up.
    heater = building.heating_system
    initial = heater.dhw_tank_current_charge, heater.dhw_tank_current_charge_perc
    schedules = [s.schedule for z in building._thermal_zones_list
                 for s in (z.air_handling_unit.supply_temperature,
                           z.air_handling_unit.supply_specific_humidity)]
    saved = [s.copy() for s in schedules]
    for arrays in (False, True):
        samples = []
        for _ in range(repeat):
            heater.dhw_tank_current_charge, heater.dhw_tank_current_charge_perc = initial
            for schedule, original in zip(schedules, saved):
                schedule[:] = original
            result, elapsed = timed(building, weather, return_arrays=arrays)
            samples.append(elapsed)
        if arrays:
            for metric in expected.columns.unique(level=0):
                np.testing.assert_allclose(result[metric], expected[metric].to_numpy().reshape(8760, -1),
                                           atol=1e-9, rtol=1e-10)
        else:
            pd.testing.assert_frame_equal(result, expected, atol=1e-9, rtol=1e-10)
        print(f"{'arrays' if arrays else 'DataFrame'} median {np.median(samples):.3f} ms, "
              f"p90 {np.percentile(samples, 90):.3f} ms ({repeat} runs)")
    for zone, other in zip(building._thermal_zones_list, reference._thermal_zones_list):
        np.testing.assert_allclose([zone.Ta0, zone.xm0, *zone.Tm0],
                                   [other.Ta0, other.xm0, *other.Tm0], atol=1e-9, rtol=1e-10)
        for key in ("supply_temperature", "supply_specific_humidity"):
            np.testing.assert_allclose(getattr(zone.air_handling_unit, key).schedule,
                                       getattr(other.air_handling_unit, key).schedule,
                                       atol=1e-9, rtol=1e-10)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", choices=["1C", "2C"], default="2C", nargs="?")
    parser.add_argument("--repeat", type=int, default=31)
    args = parser.parse_args()
    cwd = Path.cwd()
    with tempfile.TemporaryDirectory() as work:
        try:
            os.chdir(work)
            benchmark(args.model, args.repeat)
        finally:
            logging.shutdown()
            os.chdir(cwd)
