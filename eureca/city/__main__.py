"""Run the bundled five-building district example."""

import argparse
import json
from pathlib import Path

from eureca.city._shading_policy import BACKENDS


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input-dir",
        type=Path,
        default=Path(__file__).resolve().parents[2] / "examples" / "district" / "inputs",
        help="directory containing the example weather, workbooks, and district model",
    )
    parser.add_argument(
        "--config",
        type=Path,
        help="simulation settings JSON (default: Example_District_Config.json in the input directory)",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("output_folder"),
        help="directory for simulation results and logs (default: ./output_folder)",
    )
    parser.add_argument("--shading-backend", choices=BACKENDS, default="dynamic",
                        help="urban direct-beam shading method (default: dynamic)")
    parser.add_argument("--lobe-min-buildings", type=int,
                        help="in dynamic mode, use lobe at or above this building count")
    args = parser.parse_args(argv)

    input_dir = args.input_dir.resolve()
    config_path = args.config or input_dir / "Example_District_Config.json"
    output_dir = args.output_dir.resolve()
    with config_path.open(encoding="utf-8") as config_file:
        settings = json.load(config_file)
    output_dir.mkdir(parents=True, exist_ok=True)
    settings["model"]["Output path"] = str(output_dir)

    from eureca_building.config import load_config

    # City imports the active configuration when its module is loaded.
    load_config(settings)
    from eureca.city.city import City

    city = City(
        city_model=str(input_dir / "Example_District - Copia.geojson"),
        epw_weather_file=str(input_dir / "ITA_Venezia-Tessera.161050_IGDG.epw"),
        end_uses_types_file=str(input_dir / "Schedules_total.xlsx"),
        envelope_types_file=str(input_dir / "Materials.xlsx"),
        systems_templates_file=str(input_dir / "systems.xlsx"),
        shading_calculation=True,
        shading_backend=args.shading_backend,
        lobe_min_buildings=args.lobe_min_buildings,
        building_model="1C",
        output_folder=str(output_dir),
        _validate_calendar_grid=True,
    )
    print(f"Shading: {city.shading_backend} -> {city.resolved_shading_backend}")
    city.simulate(output_type="csv")


if __name__ == "__main__":
    main()
