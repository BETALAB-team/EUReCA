"""Run one UBEM model per process, with unmodified example inputs and optional EPW."""
import argparse
import json
from pathlib import Path
import random
import sys
import tempfile
from unittest.mock import patch

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
INPUT = ROOT / "examples/district/inputs"


def run(model, epw, output_dir):
    from eureca.config import load_config

    config = json.loads((INPUT / "Example_District_Config.json").read_bytes())
    config["model"]["Output path"] = output_dir
    config["simulation settings"].update({"start date": "01-01 00:00", "final date": "12-31 23:00",
                                          "time steps per hour": "1", "Building energy model": model})
    load_config(config)
    from eureca.city.city import City
    from eureca.building import _annual
    from eureca.building.ventilation import Infiltration

    original_flow = Infiltration.get_flow_rate
    original_run = _annual.run
    report = {}
    for adjust in (False, True):
        random.seed(1729)
        np.random.seed(1729)
        city = City(city_model=str(INPUT / "Example_District - Copia.geojson"),
                    epw_weather_file=str(epw), end_uses_types_file=str(INPUT / "Schedules_total.xlsx"),
                    envelope_types_file=str(INPUT / "Materials.xlsx"),
                    systems_templates_file=str(INPUT / "systems.xlsx"),
                    shading_calculation=False, building_model=model, output_folder=output_dir)
        pressure = np.asarray(city.weather_file.hourly_data["out_air_pressure"])
        if not np.all((pressure > 30000) & (pressure < 110000)):
            raise ValueError("Check EPW pressure before running this sensitivity")
        ratio = float(pressure.mean()/101325.) if adjust else 1.

        def flow(obj, *args, **kwargs):
            air, vapour = original_flow(obj, *args, **kwargs)
            if obj.unit in ("Vol/h", "m3/s", "m3/(m2 s)"):
                return air*ratio, vapour*ratio
            return air, vapour

        with patch.object(Infiltration, "get_flow_rate", flow):
            city.loads_calculation(region="Veneto")
        accepted = []

        def measured(*args):
            used = original_run(*args)
            accepted.append(used)
            return used

        buildings = {}
        with patch.object(_annual, "run", measured):
            for key, building in city.buildings_objects.items():
                frame = building.simulate(city.weather_file)
                q = frame["TZ sensible load [kW]"].to_numpy()
                if len(q) != 8760 or not np.isfinite(q).all():
                    raise ValueError(f"Invalid annual loads for {key}")
                zones = building._thermal_zones_list
                buildings[key] = dict(heating_MWh=float(q.clip(0).sum()/1000),
                                      cooling_MWh=float(-q.clip(max=0).sum()/1000),
                                      area_m2=sum(z._net_floor_area for z in zones),
                                      volume_m3=sum(z._volume for z in zones))
                if model == "1C":
                    buildings[key]["capacity_MJ_K"] = sum(z.Cm for z in zones)/1e6
        totals = {k: sum(row[k] for row in buildings.values()) for k in next(iter(buildings.values()))}
        report["pressure" if adjust else "default"] = dict(
            mean_pressure_Pa=float(pressure.mean()), infiltration_ratio=ratio,
            compiled_buildings=int(sum(accepted)), totals=totals, buildings=buildings)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", choices=["1C", "2C"], required=True)
    parser.add_argument("--epw", type=Path, default=INPUT / "ITA_Venezia-Tessera.161050_IGDG.epw")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as folder:
        result = run(args.model, args.epw, folder)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
