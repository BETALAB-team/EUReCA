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
# for reporting. The height27 and floor area cases also use net m2 as input.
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


def exposed(name):
    """Return outdoor opaque wall area, mean U and glazing, excluding buffered walls."""
    from tabula_it import REF

    ref = REF[name]
    walls = ref.walls if ref.units == 1 else ref.walls[:-1]
    area = sum(w[0] for w in walls)
    return area, sum(w[0] * w[1] for w in walls) / area, sum(ref.windows)


BOUNDARIES = ("factor", "soil_raw", "soil", "shallow", "bridges", "stairs", "stairs_r")


def geojson_input(air_volume, out, sensitivity):
    """Set optional volume and floor area properties before City reads the file."""
    original = INPUTS / "Turin_residential.geojson"
    if air_volume in ("gross", "flow_only") and sensitivity not in ("area", "both", "facade", "opaque", "wwr", *BOUNDARIES):
        return original
    from shapely.geometry import shape

    district = json.loads(original.read_text())
    for feature in district["features"]:
        props = feature["properties"]
        if sensitivity in ("area", "both"):
            props["NetFloorArea"] = REFERENCE[props["Name"]][0]
        polygon = shape(feature["geometry"])
        gross = polygon.area * props["Height"]
        if sensitivity == "factor":
            from tabula_it import REF

            bottom = REF[props["Name"]].bottom
            props["GroundFloorFactor"] = sum(a * b for a, _, b, _ in bottom) / sum(x[0] for x in bottom)
        if sensitivity == "soil_raw":
            props["GroundFloorFactor"] = 1.
        if sensitivity in ("soil", "shallow", "soil_raw"):
            props["GroundDepth_m"] = .5 if sensitivity == "shallow" else 2.
        if sensitivity == "bridges":
            increment = .05 if props["Name"] == "SFH01" else .10
            opaque = polygon.length * props["Height"] * .875 + 2 * polygon.area
            props["AdditionalHeatLoss_W_K"] = increment * opaque
        if sensitivity in ("stairs", "stairs_r"):
            from tabula_it import REF

            ref = REF[props["Name"]]
            if ref.units > 1:
                area, u, *_ = ref.walls[-1]
                props["AdditionalHeatLoss_W_K"] = area * (.5 * u if sensitivity == "stairs" else 1 / (1 / u + .3))
        if sensitivity in ("facade", "opaque", "wwr"):
            wall, _, glass = exposed(props["Name"])
            facade = polygon.length * props["Height"]
            if sensitivity == "wwr":
                props["WindowToWallRatio"] = glass / (wall + glass)
            elif sensitivity == "facade":
                props["FacadeAreaCoeff"] = (wall + glass) / facade
            else:
                fixed_glass = facade * .125
                props["FacadeAreaCoeff"] = (wall + fixed_glass) / facade
                props["WindowToWallRatio"] = fixed_glass / (wall + fixed_glass)
        if air_volume == "height27":
            props["VolCoeff"] = 2.7 * REFERENCE[props["Name"]][0] / gross
        elif air_volume == "net70":
            props["VolCoeff"] = .70
    target = out / original.name
    target.write_text(json.dumps(district, indent=2))
    return target


PARTS = {"wall_u": "ExtWall", "roof": "Roof", "ground": "GroundFloor"}


def component_u(feature, case):
    """Effective U on unchanged GeoJSON surfaces, without thermal bridges."""
    from shapely.geometry import shape
    from tabula_it import REF

    name = feature["properties"]["Name"]
    ref = REF[name]
    if case == "wall_u":
        return exposed(name)[1]
    footprint = shape(feature["geometry"]).area
    if case == "roof":
        area, u = ref.top
        resistance = 0 if ref.units == 1 else .3
        return area / (1 / u + resistance) / footprint
    return sum(a * b / (1 / u + r) for a, u, b, r in ref.bottom) / footprint


def transmission_input(out, baseline, sensitivity):
    """Match one component or whole-building W/K using only opaque layer resistance."""
    from eureca.city.envelope_types import load_envelopes

    book = INPUTS / "Materials.xlsx"
    envelopes = load_envelopes(str(book))
    sheets = pd.read_excel(book, sheet_name=None, index_col=0)
    materials = sheets["Materials"]
    assemblies = sheets["Constructions"]
    if sensitivity not in PARTS:
        measured = pd.read_csv(baseline, index_col="name")
        targets = pd.read_csv(INPUTS.parents[2] / "docs" / "tabula-reproduction.csv")
        targets = targets.query("model == '1C' and stage == 'bridges'").set_index("type").ua
    district = json.loads((INPUTS / "Turin_residential.geojson").read_text())
    for feature in district["features"]:
        props = feature["properties"]
        name, vintage = props["Name"], props["Envelope"]
        if sensitivity not in PARTS:
            row = measured.loc[name]
            scale = (targets[name] - row.Window) / (row.ExtWall + row.Roof + row.GroundFloor)
        envelope = envelopes[vintage]
        idx, = sheets["Envelopes"].index[sheets["Envelopes"].name == vintage]
        for kind, construction in (("ExtWall", envelope.external_wall), ("Roof", envelope.roof),
                                   ("GroundFloor", envelope.ground_floor)):
            if sensitivity in PARTS:
                if kind != PARTS[sensitivity]:
                    continue
                scale = component_u(feature, sensitivity) / construction._u_value
            # The ground multiplier cancels when scaling U. Keep film resistances fixed.
            films = construction._R_si + construction._R_se
            factor = (construction.thermal_resistance / scale - films) / construction.net_thermal_resistance
            if factor <= 0:
                raise ValueError(f"Unreachable U for {name} {kind}")
            original = sheets["Envelopes"].at[idx, kind]
            new_id = assemblies.index.max() + 1
            assemblies.loc[new_id] = assemblies.loc[original].copy()
            sheets["Envelopes"].at[idx, kind] = new_id
            for column in assemblies.columns:
                if not column.startswith("material_") or pd.isna(assemblies.at[new_id, column]):
                    continue
                old = assemblies.at[new_id, column]
                material = materials.index.max() + 1
                materials.loc[material] = materials.loc[old].copy()
                assemblies.at[new_id, column] = material
                if materials.at[material, "Material_type"] == "Opaque":
                    materials.at[material, "Conductivity [W/(m K)]"] /= factor
                else:
                    materials.at[material, "Thermal_resistance [(m2 K)/W]"] *= factor
    target = out / book.name
    with pd.ExcelWriter(target, engine="openpyxl") as writer:
        for sheet, frame in sheets.items():
            frame.to_excel(writer, sheet_name=sheet)
    return target


def run(model, epw, season, out, air_volume="gross", sensitivity="base", baseline_ua=None, solver="auto"):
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

    materials = INPUTS / "Materials.xlsx"
    if sensitivity in ("ua", "both") or sensitivity in PARTS:
        materials = transmission_input(out, baseline_ua, sensitivity)
    city = City(
        city_model=str(geojson_input(air_volume, out, sensitivity)),
        epw_weather_file=str(epw),
        end_uses_types_file=str(schedule_input(season, out, flow_only=air_volume == "flow_only")),
        envelope_types_file=str(materials),
        systems_templates_file=str(INPUTS / "systems.xlsx"),
        shading_calculation=True, building_model=model, output_folder=str(out),
    )
    city.simulate(output_type="csv", solver=solver, print_single_building_results=True)
    conductance = {}
    areas = {}
    for building in city.buildings_objects.values():
        zone, = building._thermal_zones_list
        components = dict(ExtWall=0., GroundFloor=0., Roof=0., Window=0.)
        area = dict.fromkeys(components, 0.)
        for surface in zone._surface_list:
            if surface.surface_type in ("ExtWall", "Roof", "GroundFloor"):
                area[surface.surface_type] += surface._opaque_area
                area["Window"] += surface._glazed_area
                components[surface.surface_type] += surface._opaque_area * surface.construction._u_value
                components["Window"] += surface._glazed_area * surface.window.u_value
        name = building.name.removeprefix("Bd ")
        if sensitivity in BOUNDARIES:
            components["Extra_W_K"] = zone.extra_heat_loss
        conductance[name] = components
        areas[name] = area
    pd.DataFrame.from_dict(areas, orient="index").to_csv(out / "areas.csv", index_label="name")
    pd.DataFrame.from_dict(conductance, orient="index").to_csv(out / "ua.csv", index_label="name")
    results = compare(out, model, season)
    if sensitivity != "base":
        results["sensitivity"] = sensitivity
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
    parser.add_argument("--sensitivity", choices=["base", "area", "ua", "both", "facade", "opaque", "wwr", *PARTS, *BOUNDARIES], default="base")
    parser.add_argument("--baseline-ua", type=Path, help="ua.csv from the base run")
    parser.add_argument("--solver", choices=["auto", "python", "numba"], default="auto")
    args = parser.parse_args()
    if args.sensitivity in ("ua", "both") and args.baseline_ua is None:
        parser.error("ua and both require --baseline-ua")
    if args.air_volume == "flow_only" and args.season != "matched":
        parser.error("flow_only requires --season matched")
    output = Path(tempfile.mkdtemp(prefix=f"geojson_{args.model}_{args.season}_"))
    print(output, flush=True)
    run(args.model, args.epw.resolve(), args.season, output, args.air_volume, args.sensitivity, args.baseline_ua, args.solver)
