"""Run the historical dev example from its input directory, or the packaged example."""

import sys
from pathlib import Path

from eureca_ubem.__main__ import main as district_main


def main(argv=None):
    if argv is None:
        argv = sys.argv[1:]
    config = Path("Example_District_Config.json")
    materials = Path("materials_and_construction_test.xlsx")
    footprint = Path("Example_District.geojson")
    if argv or not all(path.is_file() for path in (config, materials, footprint)):
        return district_main(argv)

    from eureca_building.config import load_config

    load_config(str(config))
    from eureca_ubem.city import City

    city = City(
        city_model=str(footprint),
        epw_weather_file="ITA_Venezia-Tessera.161050_IGDG.epw",
        end_uses_types_file="Schedules_total.xlsx",
        envelope_types_file=str(materials),
        systems_templates_file="systems.xlsx",
        shading_calculation=True,
        building_model="2C",
        output_folder="Output_folder",
    )
    city.simulate(output_type="csv")


if __name__ == "__main__":
    main()
