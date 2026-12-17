"""Compare annual district geometry and shading costs on identical synthetic stock."""
import argparse
from contextlib import ExitStack
import csv
import json
from pathlib import Path
import tempfile
from time import perf_counter
from unittest.mock import patch

from stock import INPUT, generate


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counts", nargs="+", type=int, default=[1, 5, 10, 25, 50, 100])
    parser.add_argument("--repeat", type=int, default=1)
    parser.add_argument("--reference", action="store_true",
                        help="force original SciPy and Shapely lobe fitting")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    from eureca.config import load_config

    with tempfile.TemporaryDirectory() as work, args.out.open("w", newline="") as stream, ExitStack() as stack:
        settings = json.loads((INPUT / "Example_District_Config.json").read_bytes())
        settings["model"]["Output path"] = work
        settings["simulation settings"]["time steps per hour"] = "1"
        load_config(settings)
        from eureca.city.city import City
        from eureca.logs import handler, root_logger
        stack.callback(handler.close)
        stack.callback(root_logger.removeHandler, handler)
        from eureca.city._lobe_shading import DistrictLobeShading

        from eureca.building.geometry import directional_lobes as lobes
        if args.reference:
            stack.enter_context(patch.object(lobes, "_kernels", None))
        elif lobes._kernels is None:
            raise RuntimeError("Install the speed extra or use --reference")

        preprocess = City.geometric_preprocessing
        query = DistrictLobeShading.apply_weather

        def timed_preprocess(city):
            start = perf_counter()
            preprocess(city)
            row["geometry_s"] = perf_counter()-start

        def timed_query(model, data):
            start = perf_counter()
            query(model, data)
            row["query_s"] = perf_counter()-start

        writer = csv.DictWriter(stream, fieldnames=["buildings", "trial", "backend", "geometry_s",
                                                    "query_s", "city_s"])
        writer.writeheader()
        path = Path(work)/"district.geojson"
        for count in args.counts:
            path.write_text(json.dumps(generate(count)))
            for trial in range(args.repeat):
                for backend in ("legacy", "lobe"):
                    row = dict(buildings=count, trial=trial+1, backend=backend)
                    with patch.object(City, "geometric_preprocessing", timed_preprocess), \
                            patch.object(DistrictLobeShading, "apply_weather", timed_query):
                        start = perf_counter()
                        city = City(city_model=str(path), output_folder=work, building_model="1C",
                                    shading_calculation=True, shading_backend=backend,
                                    epw_weather_file=str(INPUT / "ITA_Venezia-Tessera.161050_IGDG.epw"),
                                    end_uses_types_file=str(INPUT / "Schedules_total.xlsx"),
                                    envelope_types_file=str(INPUT / "Materials.xlsx"),
                                    systems_templates_file=str(INPUT / "systems.xlsx"))
                        row["city_s"] = perf_counter()-start
                    assert len(city.buildings_objects) == count
                    assert len(city.weather_file.hourly_data["solar_position_azimuth"]) == 8760
                    del city
                    writer.writerow(row)
                    stream.flush()
                    print(row, flush=True)


if __name__ == "__main__":
    main()
