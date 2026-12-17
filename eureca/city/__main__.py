"""Run the bundled five-building district example."""

import argparse
import json
from pathlib import Path


def main(argv=None):
    from eureca.city.preprocess.arguments import add_source_options

    parser = argparse.ArgumentParser(description=__doc__, epilog=
        "For a download without running a simulation, use python -m eureca.city.preprocess --help.")
    add_source_options(parser, simulation=True)
    parser.add_argument("--weather", type=Path, help="EPW for the study location (default: bundled Venezia-Tessera)")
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
    parser.add_argument("--shading-backend", choices=("legacy", "lobe"), default="legacy",
                        help="urban direct-beam shading method (default: legacy)")
    args = parser.parse_args(argv)

    input_dir = args.input_dir.resolve()
    config_path = args.config or input_dir / "Example_District_Config.json"
    output_dir = args.output_dir.resolve()
    with config_path.open(encoding="utf-8") as config_file:
        settings = json.load(config_file)
    city_model = args.city_model or input_dir / "Example_District - Copia.geojson"
    if args.boundary or args.draw_boundary:
        from eureca.city.preprocess.workflow import prepare

        args.output = output_dir / "prepared-district.geojson"
        try:
            city_model = prepare(args)
        except (ValueError, OSError, RuntimeError) as error:
            parser.exit(1, f"Preprocessing failed: {error}\n")
    output_dir.mkdir(parents=True, exist_ok=True)
    settings["model"]["Output path"] = str(output_dir)

    from eureca_building.config import load_config

    # City imports the active configuration when its module is loaded.
    load_config(settings)
    from eureca.city.city import City

    city = City(
        city_model=str(city_model),
        epw_weather_file=str(args.weather or input_dir / "ITA_Venezia-Tessera.161050_IGDG.epw"),
        end_uses_types_file=str(input_dir / "Schedules_total.xlsx"),
        envelope_types_file=str(input_dir / "Materials.xlsx"),
        systems_templates_file=str(input_dir / "systems.xlsx"),
        shading_calculation=True,
        shading_backend=args.shading_backend,
        building_model="1C",
        output_folder=str(output_dir),
    )
    city.simulate(output_type="csv")


if __name__ == "__main__":
    main()
