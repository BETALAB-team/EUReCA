"""Edit the district inputs below and run this file in Spyder with F5."""

import json
from pathlib import Path
import sys

from eureca.config import load_config


# Choose one solver for all 1,000 buildings, then press F5.
solver = "numba"  # "python" or "numba"
low_memory = True  # Keep geometry and summaries, release annual zone arrays after each building.
full_year = True
print_building_files = False  # District summaries are always written.

# Use filenames inside input_folder or absolute paths.
input_folder = "examples/district/inputs"
config_path = "Example_District_Config.json"
weather_file = "ITA_Venezia-Tessera.161050_IGDG.epw"
schedules_file = "Schedules_total.xlsx"
materials_file = "Materials.xlsx"
city_model_file = "../../../benchmarks/stock-results/synthetic-1000.geojson"
systems_file = "systems.xlsx"
output_folder = "output_folder"

building_model = "1C"  # "1C" (ISO 13790) or "2C" (VDI 6007)
shading_calculation = False
shading_backend = "dynamic"
shading_cache = True  # Reuse lobe fits and exposure for matching sun positions.
thermal_cache = building_model == "2C"  # Calculating 1C parameters is as fast as reading them.
quasi_steady_state = False
output_type = "csv"


def main():
    # Resolve relative folders from the checkout, independent of Spyder's cwd.
    project = Path(__file__).resolve().parents[2]
    inputs = project / input_folder
    if solver not in ("python", "numba"):
        raise ValueError('Choose solver = "python" or "numba"')
    output = project / output_folder / solver
    with (inputs / config_path).open(encoding="utf-8") as file:
        settings = json.load(file)
    settings["model"]["Output path"] = str(output)
    settings["simulation settings"]["Building energy model"] = building_model
    if full_year:
        settings["simulation settings"].update({
            "start date": "01-01 00:00", "final date": "12-31 23:00", "time steps per hour": "1",
        })
    output.mkdir(parents=True, exist_ok=True)

    # Load the calendar before importing the modules that use it.
    load_config(settings)
    from eureca.city.city import City

    city = City(
        city_model=str((inputs / city_model_file).resolve()),
        epw_weather_file=str(inputs / weather_file),
        end_uses_types_file=str(inputs / schedules_file),
        envelope_types_file=str(inputs / materials_file),
        systems_templates_file=str(inputs / systems_file),
        shading_calculation=shading_calculation,
        shading_backend=shading_backend,
        shading_cache=output.parent / "shading-cache" if shading_cache else None,
        thermal_cache=output.parent / "thermal-cache" if thermal_cache else None,
        building_model=building_model,
        output_folder=str(output),
        _validate_calendar_grid=True,
    )
    if quasi_steady_state:
        city.simulate_quasi_steady_state()
    else:
        city.simulate(
            solver=solver,
            low_memory=low_memory,
            print_single_building_results=print_building_files,
            retain_building_results=False,
            output_type=output_type,
        )
    print(f"Results saved in {output}")
    return city


if __name__ == "__main__":
    if len(sys.argv) > 1:
        # Keep existing command-line invocations with flags working.
        from eureca.city.__main__ import main as run_cli
        run_cli()
    else:
        city = main()  # Available in Spyder's Variable Explorer after F5.
