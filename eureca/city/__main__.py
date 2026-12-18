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
    parser.add_argument("--shading-cache", type=Path, help="directory for reusable lobe fits and hourly exposure")
    parser.add_argument("--thermal-cache", type=Path, help="directory for reusable zone parameters")
    parser.add_argument("--shading-backend", choices=BACKENDS, default="dynamic",
                        help="urban direct-beam shading method (default: dynamic)")
    parser.add_argument("--lobe-min-buildings", type=int,
                        help="in dynamic mode, use lobe at or above this building count")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--defer-building-csv", type=Path, metavar="ARCHIVE",
                      help="save hourly building data in a new directory for later CSV export")
    mode.add_argument("--export-building-csv", type=Path, metavar="ARCHIVE",
                      help="export a saved archive without running the simulation")
    mode.add_argument("--summaries-only", action="store_true",
                      help="skip individual building files and discard hourly building data")
    parser.add_argument("--building-id", action="append", help="repeat to export selected IDs")
    parser.add_argument("--no-csv", action="store_true", help="skip CSV output during simulation")
    args = parser.parse_args(argv)
    if args.building_id and not args.export_building_csv:
        parser.error("--building-id requires --export-building-csv")
    if args.export_building_csv:
        if args.no_csv:
            parser.error("--no-csv conflicts with --export-building-csv")
        from eureca.city import export_building_csv
        files = export_building_csv(args.export_building_csv, args.output_dir, args.building_id)
        print(f"Exported {len(files)} building CSV files to {args.output_dir}")
        return

    input_dir = args.input_dir.resolve()
    config_path = args.config or input_dir / "Example_District_Config.json"
    output_dir = args.output_dir.resolve()
    with config_path.open(encoding="utf-8") as config_file:
        settings = json.load(config_file)
    output_dir.mkdir(parents=True, exist_ok=True)
    settings["model"]["Output path"] = str(output_dir)

    from eureca_building.config import load_config

    # City imports the active configuration when its module is loaded.
    config = load_config(settings)
    from eureca.city.city import City

    city = City(
        city_model=str(input_dir / "Example_District - Copia.geojson"),
        epw_weather_file=str(input_dir / "ITA_Venezia-Tessera.161050_IGDG.epw"),
        end_uses_types_file=str(input_dir / "Schedules_total.xlsx"),
        envelope_types_file=str(input_dir / "Materials.xlsx"),
        systems_templates_file=str(input_dir / "systems.xlsx"),
        shading_calculation=True,
        shading_backend=args.shading_backend,
        shading_cache=args.shading_cache,
        thermal_cache=args.thermal_cache,
        lobe_min_buildings=args.lobe_min_buildings,
        building_model="1C",
        output_folder=str(output_dir),
        _validate_calendar_grid=True,
    )
    print(f"Shading: {city.shading_backend} -> {city.resolved_shading_backend}")
    immediate = (config.print_single_building_results and not args.no_csv
                 and not args.summaries_only and not args.defer_building_csv)
    archive = args.defer_building_csv
    if not immediate and not args.summaries_only and archive is None:
        from uuid import uuid4
        archive = output_dir / f"building-results-{uuid4().hex[:12]}"
    city.simulate(low_memory=True, print_single_building_results=immediate, output_type="csv",
                  export_csv=not args.no_csv, archive_dir=archive,
                  retain_building_results=archive is not None)
    if archive:
        print(f"Building archive saved to {archive.resolve()}")


if __name__ == "__main__":
    main()
