"""Compare URBEM archetypes in Venice and example district PV dispatch in Denver."""
import argparse
import json
from pathlib import Path
import random
import sys
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
INPUT = ROOT / "examples/district/inputs"
URBEM = ROOT / "examples/datasets/envelopes/URBEM_archetypes_EURECA.xlsx"


def run(model, denver, folder):
    from eureca.config import load_config
    config = json.loads((INPUT / "Example_District_Config.json").read_bytes())
    config["model"]["Output path"] = str(folder)
    config["simulation settings"].update({"start date": "01-01 00:00", "final date": "12-31 23:00",
                                          "time steps per hour": "1", "Building energy model": model})
    load_config(config)
    from eureca.city.city import City
    from eureca.city.envelope_types import load_envelopes

    district = INPUT / "Example_District - Copia.geojson"
    stock = json.loads(district.read_bytes())
    props = stock["features"][0]["properties"]
    stock["features"] = []
    for i, name in enumerate(load_envelopes(str(URBEM))):
        x = 726000 + 50*(i % 12)
        y = 5032000 + 50*(i // 12)
        ring = [[x, y], [x+10, y], [x+10, y+10], [x, y+10], [x, y]]
        attributes = dict(props, id=i+1, Name=name, Envelope=name, Height=12., Floors=4,
                          VolCoeff=1., ExtWallCoeff=1.)
        attributes.update({"Lower End Use": "", "Solar Technologies": ""})
        stock["features"].append(dict(type="Feature", properties=attributes,
                                      geometry=dict(type="Polygon", coordinates=[ring])))
    boxes = folder / "archetypes.geojson"
    boxes.write_text(json.dumps(stock))
    results = {}
    for label, path, workbook, weather in (
            ("battery", district, INPUT / "Materials.xlsx", denver),
            ("ceilings", boxes, URBEM, INPUT / "ITA_Venezia-Tessera.161050_IGDG.epw")):
        random.seed(1729)
        np.random.seed(1729)
        city = City(city_model=str(path), epw_weather_file=str(weather),
                    end_uses_types_file=str(INPUT / "Schedules_total.xlsx"),
                    envelope_types_file=str(workbook), systems_templates_file=str(INPUT / "systems.xlsx"),
                    shading_calculation=False, building_model=model, output_folder=str(folder))
        city.loads_calculation(region="Veneto")
        rows = {}
        for key, building in city.buildings_objects.items():
            frame = building.simulate(city.weather_file)
            q = frame["TZ sensible load [kW]"].to_numpy()
            if len(q) != 8760 or not np.isfinite(q).all():
                raise ValueError(f"Invalid loads for {key}")
            row = dict(heat_MWh=float(q.clip(0).sum()/1000), cool_MWh=float(-q.clip(max=0).sum()/1000))
            if label == "battery" and hasattr(building, "pv_system"):
                state = frame["Battery State [%]"].to_numpy()
                row.update(capacity_Ah=float(building.pv_system.battery_parameters["capacity"]),
                           invalid_hours=int((~np.isfinite(state)).sum()),
                           import_kWh=float(frame["Taken from the Gird [kWh]"].to_numpy().sum()),
                           export_kWh=float(frame["Given to Grid [kWh]"].to_numpy().sum()))
            rows[city.buildings_info[key]["Name"]] = row
        results[label] = rows
        print(label, len(rows), [sum(r[k] for r in rows.values()) for k in ("heat_MWh", "cool_MWh")],
              [r for r in rows.values() if "capacity_Ah" in r], flush=True)
        del city
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", choices=["1C", "2C"], required=True)
    parser.add_argument("--denver", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as folder:
        result = run(args.model, args.denver, Path(folder))
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
