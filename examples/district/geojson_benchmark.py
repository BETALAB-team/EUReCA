"""Compare standard City GeoJSON runs to published Italian heating needs."""
import argparse
import json
import shutil
from pathlib import Path
import tempfile

import numpy as np
import pandas as pd

INPUTS = Path(__file__).resolve().parent / "inputs"
# Politecnico di Torino scientific report, Table 33. These values are used
# for reporting. Only the optional height27 case uses net m2 as input.
# Values are net heated m2 and useful kWh/(m2 year).
REFERENCE = {
    "SFH01": (139, 335), "SFH03": (116, 335), "MFH04": (827, 170),
    "AB05": (2450, 134), "AB06": (3506, 67.6), "AB07": (2879, 62.9),
}


def compare(out, model, season):
    buildings = pd.read_csv(out / "Buildings_summary.csv", sep=";").set_index("Name")
    if set(buildings.index) != set(REFERENCE) or not buildings.index.is_unique:
        raise ValueError("Expected one result per residential archetype")
    results = []
    for name, (net, target) in REFERENCE.items():
        building = buildings.loc[name]
        area = building["Zone net floor area [m2]"]
        df = pd.read_csv(out / f"Results Bd {name}.csv", sep=";", skiprows=[1])
        q = df["TZ sensible load [kW]"].to_numpy()
        if len(q) != 8760 or not np.isfinite(q).all() or not area > 0:
            raise ValueError(f"Invalid annual output for {name}")
        heating = q.clip(min=0).sum()
        results.append(dict(
            model=model, season=season, name=name, envelope=building["Envelope"],
            eureca_m2=area, tabula_m2=net, units=building["Number of units [-]"],
            volume_m3=building["Zone volume [m3]"], heating_kwh=heating,
            cooling_kwh=-q.clip(max=0).sum(), reference_kwh=target * net,
            heating_per_eureca_m2=heating / area, heating_per_tabula_m2=heating / net,
            target_per_tabula_m2=target, difference_pct=100 * (heating / (net * target) - 1),
        ))
    return pd.DataFrame(results)


def schedule_input(case, out, *, flow_only=False):
    """Use a separate ordinary workbook for the reference air-exchange case."""
    book = INPUTS / "Schedules_total.xlsx"
    if case != "matched":
        return book
    from openpyxl import load_workbook

    wb = load_workbook(book)
    sheet = wb["residential"]
    column = next(c.column for c in sheet[1] if c.value == "Infiltration FlowRate")
    for row in range(3, 75):  # heading, units, then 3 x 24 hours
        cell = sheet.cell(row, column)
        if cell.value != 1:
            raise ValueError(f"Unexpected baseline air exchange at {cell.coordinate}")
        cell.value = .21 if flow_only else .3
    target = out / book.name
    wb.save(target)
    for suffix in (".iso18523.json", ".residential.json"):
        shutil.copyfile(book.with_suffix(suffix), target.with_suffix(suffix))
    return target


def geojson_input(air_volume, out):
    """Change only the supported VolCoeff property before City reads the file."""
    original = INPUTS / "Turin_residential.geojson"
    if air_volume in ("gross", "flow_only"):
        return original
    from shapely.geometry import shape

    district = json.loads(original.read_text())
    for feature in district["features"]:
        props = feature["properties"]
        gross = shape(feature["geometry"]).area * props["Height"]
        if air_volume == "height27":
            props["VolCoeff"] = 2.7 * REFERENCE[props["Name"]][0] / gross
        else:
            props["VolCoeff"] = .70
    target = out / original.name
    target.write_text(json.dumps(district, indent=2))
    return target


def run(model, epw, season, out, air_volume="gross"):
    from eureca_building.config import load_config

    config = json.loads((INPUTS / "Example_District_Config.json").read_text())
    config["model"]["Output path"] = str(out)
    settings = config["simulation settings"]
    settings.update({"start date": "01-01 00:00", "final date": "12-31 23:00",
                     "Building energy model": model, "time steps per hour": "1"})
    if season in ("national", "matched"):
        settings.update({"heating season start": "10-15 00:00", "heating season end": "04-16 00:00"})
    (out / "config.json").write_text(json.dumps(config, indent=2))
    load_config(config)
    from eureca.city.city import City

    city = City(
        city_model=str(geojson_input(air_volume, out)),
        epw_weather_file=str(epw),
        end_uses_types_file=str(schedule_input(season, out, flow_only=air_volume == "flow_only")),
        envelope_types_file=str(INPUTS / "Materials.xlsx"),
        systems_templates_file=str(INPUTS / "systems.xlsx"),
        shading_calculation=True, building_model=model, output_folder=str(out),
    )
    city.simulate(output_type="csv")
    results = compare(out, model, season)
    if air_volume != "gross":
        results["air_volume"] = air_volume
        results["ach"] = .21 if air_volume == "flow_only" else (.3 if season == "matched" else 1.)
        results["flow_m3_h"] = results.volume_m3 * results.ach
    results.to_csv(out / "geojson_benchmark.csv", index=False, float_format="%.4f")
    print(results.round(2).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", choices=["1C", "2C"])
    parser.add_argument("epw", type=Path, help="Turin-Caselle IGDG weather file")
    parser.add_argument("--season", choices=["default", "national", "matched"], default="default")
    parser.add_argument("--air-volume", choices=["gross", "net70", "height27", "flow_only"],
                        default="gross", help="Air volume sensitivity. flow_only keeps gross volume at 0.21 ACH")
    args = parser.parse_args()
    if args.air_volume == "flow_only" and args.season != "matched":
        parser.error("flow_only requires --season matched")
    output = Path(tempfile.mkdtemp(prefix=f"geojson_{args.model}_{args.season}_"))
    print(output, flush=True)
    run(args.model, args.epw.resolve(), args.season, output, args.air_volume)
