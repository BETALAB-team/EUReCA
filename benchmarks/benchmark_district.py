"""Run one full annual City benchmark in a fresh process."""
from time import perf_counter as clock
started = clock()

import argparse
import csv
import hashlib
import json
import logging
import os
from pathlib import Path
import random
import sys
import tempfile
import shutil
from unittest.mock import patch
from contextlib import ExitStack

from stock import INPUT, SEED, generate


def peak_memory_mib():
    """Process peak working set on Windows or peak resident set on Unix."""
    if sys.platform == "win32":
        import ctypes as ct
        from ctypes import wintypes

        class Counters(ct.Structure):
            _fields_ = [("cb", wintypes.DWORD), ("faults", wintypes.DWORD),
                        ("peak", ct.c_size_t), ("remaining", ct.c_size_t * 7)]

        counters = Counters()
        counters.cb = ct.sizeof(counters)
        if not ct.windll.psapi.GetProcessMemoryInfo(ct.c_void_p(-1), ct.byref(counters), counters.cb):
            raise ct.WinError()
        return counters.peak / 2**20

    import resource
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return peak / (2**20 if sys.platform == "darwin" else 1024)


def run(model, mode, count, out, *, summary_only=False, save_outputs=False, low_memory=False, shading_cache=None,
        thermal_cache=None):
    import numpy as np
    import pandas as pd
    import numba
    from numba.core import event
    from eureca.config import load_config

    config = json.loads((INPUT / "Example_District_Config.json").read_bytes())
    config["model"]["Output path"] = "output"
    config["simulation settings"].update({"start date": "01-01 00:00", "final date": "12-31 23:00",
                                          "time steps per hour": "1", "Building energy model": model})
    load_config(config)
    from eureca.city.city import City
    from eureca.city import _thermal_cache
    from eureca.building.building import Building
    from eureca.building import _annual

    random.seed(SEED)
    np.random.seed(SEED)
    path = Path("district.geojson")
    path.write_text(json.dumps(generate(count), separators=(",", ":")))
    report = dict(model=model, mode=mode, count=count, seed=SEED, low_memory=low_memory, numba=numba.__version__,
                  dataset_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    rows, accepted = [], []
    compiler = event.TimingListener()

    def jit():
        return compiler.duration if compiler.done else 0.

    def measure(method, name):
        def wrapper(*args, **kwargs):
            before = jit()
            start = clock()
            result = method(*args, **kwargs)
            elapsed = clock()-start
            compile_s = jit()-before
            if name == "building":
                assert len(next(iter(result.values())) if isinstance(result, dict) else result) == 8760
                rows.append(dict(name=args[0].name, elapsed_s=elapsed, jit_s=compile_s))
            else:
                report[name+"_s"] = elapsed
                report[name+"_jit_s"] = compile_s
                print(name, elapsed, "JIT", compile_s, flush=True)
            return result
        return wrapper

    # Time only generator advancement. Time spent solving or exporting the
    # yielded building belongs to the other phases.
    prepare = City._prepared_buildings

    def timed_preparation(*args, **kwargs):
        buildings = prepare(*args, **kwargs)
        report["loads_s"] = report["loads_jit_s"] = 0.
        while True:
            before = jit()
            start = clock()
            item = next(buildings, None)
            report["loads_s"] += clock() - start
            report["loads_jit_s"] += jit() - before
            if item is None:
                return
            yield item

    original = _annual.run
    def track(*args, **kwargs):
        used = original(*args, **kwargs)
        accepted.append(used)
        return used

    with ExitStack() as stack:
        stack.enter_context(event.install_listener("numba:compile", compiler))
        stack.enter_context(patch.object(_annual, "run", track))
        stack.enter_context(patch.object(_thermal_cache, "prepare",
                                         measure(_thermal_cache.prepare, "thermal_parameters")))
        if mode == "lobe":
            from eureca.city._lobe_shading import DistrictLobeShading
            stack.enter_context(patch.object(DistrictLobeShading, "apply_weather",
                                             measure(DistrictLobeShading.apply_weather, "exposure")))
        if low_memory:
            stack.enter_context(patch.object(City, "_prepared_buildings", timed_preparation))
        for cls, attr, key in [(City, "geometric_preprocessing", "geometry"),
                               (City, "loads_calculation", "loads"), (Building, "simulate", "building")]:
            stack.enter_context(patch.object(cls, attr, measure(getattr(cls, attr), key)))
        start = clock()
        report["startup_s"] = start-started
        city = City(city_model=str(path), epw_weather_file=str(INPUT / "ITA_Venezia-Tessera.161050_IGDG.epw"),
                    end_uses_types_file=str(INPUT / "Schedules_total.xlsx"),
                    envelope_types_file=str(INPUT / "Materials.xlsx"),
                    systems_templates_file=str(INPUT / "systems.xlsx"),
                    shading_calculation=mode != "off", shading_backend=mode if mode != "off" else "legacy",
                    building_model=model, output_folder="output", shading_cache=shading_cache,
                    thermal_cache=thermal_cache)
        built = clock()
        report["city_s"] = built-start
        report["shading_cache_hit"] = city.shading_cache_hit
        report["exposure_cache_hit"] = city.exposure_cache_hit
        report["thermal_cache_hit"] = city.thermal_cache_hit
        assert city.resolved_shading_backend == (None if mode == "off" else mode)
        assert len(city.buildings_objects) == count
        options = {"retain_building_results": False} if summary_only else {}
        city.simulate(print_single_building_results=False, output_type="csv", low_memory=low_memory, **options)
        end = clock()
        report["peak_memory_MiB"] = peak_memory_mib()
        report["total_s"] = end-started
        report["jit_s"] = jit()

    if getattr(city, "_building_archive", None) is not None:
        archive = city._building_archive.path
        report["archive_bytes"] = sum(f.stat().st_size for f in archive.iterdir())
        start_export = clock()
        files = city.export_csv(list(city.buildings_objects)[:5], output_folder="sample", summaries=False)
        report["export_sample_s"] = clock()-start_export
        report["export_sample_count"] = len(files)
        assert all(f.stat().st_size > 0 for f in files)
        city.release_building_results()
    assert len(rows) == len(accepted) == count and all(accepted)
    report["zones"] = sum(len(b._thermal_zones_list) for b in city.buildings_objects.values())
    report["solver_jit_s"] = sum(r["jit_s"] for r in rows)
    report["solver_s"] = sum(r["elapsed_s"]-r["jit_s"] for r in rows)
    report["preprocess_s"] = report["city_s"]+report["loads_s"]-report["geometry_jit_s"]-report["loads_jit_s"]
    report["district_s"] = end-built-report["loads_s"]-sum(r["elapsed_s"] for r in rows)
    warm = [1000*r["elapsed_s"] for r in rows if not r["jit_s"]]
    report["noncompiling_calls"] = len(warm)
    if warm:
        report["warm_mean_ms"] = np.mean(warm)
        report["warm_p95_ms"] = np.percentile(warm, 95)
    hourly = pd.read_csv("output/District_hourly_summary.csv", sep=";", index_col=0)
    assert len(hourly) == 8760 and np.isfinite(hourly["Electric Load [MW]"]).all()
    report["electricity_MWh"] = float(hourly["Electric Load [MW]"].sum())
    assert len(pd.read_csv("output/Buildings_summary.csv", sep=";")) == count
    suffix = "-low-memory" if low_memory else ""
    prefix = out/f"{model}-{mode}{suffix}"
    prefix.with_suffix(".json").write_text(json.dumps(report, indent=2)+"\n")
    with prefix.with_suffix(".csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    if save_outputs:
        shutil.copytree("output", prefix, dirs_exist_ok=True)
    print(report, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", choices=["1C", "2C"])
    parser.add_argument("mode", choices=["off", "legacy", "lobe"])
    parser.add_argument("--shading-cache", type=Path, help="reuse fitted lobe records in this directory")
    parser.add_argument("--thermal-cache", type=Path, help="directory for reusable zone parameters")
    parser.add_argument("--count", type=int, default=1000)
    parser.add_argument("--summary-only", action="store_true")
    parser.add_argument("--low-memory", action="store_true", help="prepare and solve buildings individually")
    parser.add_argument("--save-outputs", action="store_true")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    cache = args.shading_cache.resolve() if args.shading_cache else None
    thermal = args.thermal_cache.resolve() if args.thermal_cache else None
    output = args.out.resolve()
    output.mkdir(parents=True, exist_ok=True)
    cwd = Path.cwd()
    with tempfile.TemporaryDirectory() as work:
        try:
            os.chdir(work)
            Path("output").mkdir()
            os.environ["NUMBA_CACHE_DIR"] = str(Path(work)/"jit")
            for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "NUMBA_NUM_THREADS"):
                os.environ[key] = "1"
            run(args.model, args.mode, args.count, output, summary_only=args.summary_only,
                save_outputs=args.save_outputs, low_memory=args.low_memory, shading_cache=cache,
                thermal_cache=thermal)
        finally:
            logging.shutdown()
            os.chdir(cwd)
