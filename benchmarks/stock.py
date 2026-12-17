"""Reproducible, serial EUReCA annual stock benchmark. Run one model per process."""
from time import perf_counter as clock
started = clock()

import argparse
import csv
import json
import logging
import math
import os
from pathlib import Path
import platform
import random
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
INPUT = ROOT / "examples/district/inputs"
SEED = 1729


def generate(count):
    stock = json.loads((INPUT / "Example_District - Copia.geojson").read_bytes())
    types = [item["properties"] for item in stock["features"]]
    rng = random.Random(SEED)
    stock.update(name="Synthetic stock", features=[])
    for i in range(count):
        data = types[i % len(types)].copy()
        floors = rng.randint(2, 6)
        data.update(archetype=data["Name"], id=i+1, Name=f"S{i+1:04d}", Floors=floors,
                    Height=round(floors*rng.uniform(3, 3.6), 2))
        x, y = 726000 + 75*(i % 40), 5032000 + 75*(i // 40)
        a, b = rng.uniform(6, 16), rng.uniform(5, 12)
        angle = rng.uniform(0, math.pi)
        c, s = math.cos(angle), math.sin(angle)
        ring = [[round(x+c*u-s*v, 3), round(y+s*u+c*v, 3)]
                for u, v in ((-a, -b), (a, -b), (a, b), (-a, b), (-a, -b))]
        stock["features"].append(dict(type="Feature", properties=data,
                                      geometry=dict(type="Polygon", coordinates=[ring])))
    return stock


def run(model, count, out):
    import numpy as np
    import pandas as pd
    from eureca.config import load_config

    config = json.loads((INPUT / "Example_District_Config.json").read_bytes())
    config["model"]["Output path"] = "output"
    config["simulation settings"].update({"start date": "01-01 00:00", "final date": "12-31 23:00",
                                          "time steps per hour": "1", "Building energy model": model})
    load_config(config)
    from eureca.city.city import City

    random.seed(SEED)
    np.random.seed(SEED)
    stock = generate(count)
    path = out / f"synthetic-{count}.geojson"
    path.write_text(json.dumps(stock, separators=(",", ":")))
    setup = clock()
    print("Constructing city", model, count, flush=True)
    city = City(city_model=str(path), epw_weather_file=str(INPUT / "ITA_Venezia-Tessera.161050_IGDG.epw"),
                end_uses_types_file=str(INPUT / "Schedules_total.xlsx"),
                envelope_types_file=str(INPUT / "Materials.xlsx"),
                systems_templates_file=str(INPUT / "systems.xlsx"),
                shading_calculation=False, building_model=model, output_folder="output")
    built = clock()
    buildings = list(city.buildings_objects.values())
    assert len(buildings) == count
    print("City constructed", built-setup, flush=True)
    city.loads_calculation(region="Veneto")
    prepared = clock()
    print("Loads prepared", prepared-built, flush=True)
    import numba
    from numba.core import event
    from eureca.building import _annual

    compiler = event.TimingListener()
    original = _annual.run
    accepted = []

    def measured(*args):
        used = original(*args)
        accepted.append(used)
        return used

    _annual.run = measured
    states = []
    for building in buildings:
        h = building.heating_system
        supplies = [schedule.schedule for z in building._thermal_zones_list
                    for schedule in (z.air_handling_unit.supply_temperature,
                                     z.air_handling_unit.supply_specific_humidity)]
        states.append((h.dhw_tank_current_charge, h.dhw_tank_current_charge_perc,
                       [(v, v.copy()) for v in supplies]))
    rows = []
    totals = {}
    timings = {}
    ready = clock()
    with event.install_listener("numba:compile", compiler):
        for phase in ("cold", "warm"):
            if phase == "warm":
                for building, (charge, pct, schedules) in zip(buildings, states):
                    h = building.heating_system
                    h.dhw_tank_current_charge, h.dhw_tank_current_charge_perc = charge, pct
                    for v, saved in schedules:
                        v[:] = saved
            start = clock()
            for i, building in enumerate(buildings):
                before = compiler.duration if compiler.done else 0.
                t = clock()
                frame = building.simulate(city.weather_file)
                elapsed = clock()-t
                compile_time = (compiler.duration if compiler.done else 0.)-before
                assert len(frame) == 8760 and len(accepted) == len(rows)+1
                power = frame["Electric consumption [kWh]", f"Bd {building.name}"].to_numpy()
                assert np.isfinite(power).all()
                total = float(power.sum())
                if phase == "warm":
                    assert total == totals[i]
                totals[i] = total
                rows.append(dict(phase=phase, building=building.name,
                                 archetype=stock["features"][i]["properties"]["archetype"],
                                 zones=len(building._thermal_zones_list), columns=len(frame.columns),
                                 accelerated=accepted[-1], elapsed_ms=elapsed*1000,
                                 compile_ms=compile_time*1000, electricity_kwh=total))
                del frame
                if (i+1) % 200 == 0:
                    print(phase, i+1, clock()-start, flush=True)
            end = clock()
            batch = rows[-count:]
            values = np.array([r["elapsed_ms"] for r in batch])
            timings[phase] = dict(wall_s=end-start, calls_s=values.sum()/1000,
                                  compile_s=sum(r["compile_ms"] for r in batch)/1000,
                                  first_ms=values[0], mean_ms=values.mean(), median_ms=np.median(values),
                                  p90_ms=np.percentile(values, 90), p95_ms=np.percentile(values, 95),
                                  max_ms=values.max(), within_10_ms=int(sum(values <= 10)),
                                  accelerated=sum(r["accelerated"] for r in batch))
            if phase == "cold":
                cold_end = end
    _annual.run = original
    report = dict(model=model, count=count, seed=SEED, zones=sum(r["zones"] for r in rows[:count]),
                  python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__,
                  numba=numba.__version__, startup_and_dataset_s=setup-started, city_s=built-setup,
                  loads_s=prepared-built, instrumentation_and_numba_import_s=ready-prepared,
                  start_to_cold_end_s=cold_end-started, **timings)
    with (out / f"{model}-buildings.csv").open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    (out / f"{model}-summary.json").write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", choices=["1C", "2C"])
    parser.add_argument("--count", type=int, default=1000)
    parser.add_argument("--out", type=Path, default=ROOT / "benchmarks/stock-results")
    args = parser.parse_args()
    output = args.out.resolve()
    output.mkdir(parents=True, exist_ok=True)
    cwd = Path.cwd()
    with tempfile.TemporaryDirectory() as work:
        try:
            os.chdir(work)
            os.environ["NUMBA_CACHE_DIR"] = str(Path(work) / "jit")
            for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "NUMBA_NUM_THREADS"):
                os.environ[key] = "1"
            run(args.model, args.count, output)
        finally:
            logging.shutdown()
            os.chdir(cwd)
