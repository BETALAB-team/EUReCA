"""Annual residential sensitivities and Italian TABULA comparisons."""
import argparse
import copy
import json
from pathlib import Path
import tempfile

import numpy as np
import pandas as pd

INPUTS = Path(__file__).resolve().parent / "inputs"
# TABULA national energy balances Table 48, net m2 and QH,nd in kWh/m2/y.
# Floors, footprint width and envelope mappings are representative assumptions.
TYPES = {
    #         area, target, floors, width, Materials.xlsx envelope
    "SFH01": (139, 335, 2, 8, "Before 1930"),
    "SFH03": (116, 335, 2, 7, "1930-1945"),
    "MFH04": (827, 170, 3, 12, "1945-1960"),
    "AB05": (2450, 134, 5, 14, "1961-1970"),
    "AB06": (3506, 67.6, 6, 15, "1981-1990"),
    "AB07": (2879, 62.9, 5, 15, "1991-2000"),
    "control": (1512, None, 4, 18, "1981-1990"),
}
WINDOWS = {
    24: [(0, 24)], 16: [(6, 22)], 14: [(6, 10), (12, 22)],
    10: [(6, 9), (15, 22)], 8: [(6, 9), (17, 22)],
}


def scenarios(turin):
    if turin:
        for code in TYPES:
            if code != "control":
                for ach in (1.0, 0.5, 0.3):
                    yield code, 24, ach, None
    else:
        for hours in WINDOWS:
            yield "control", hours, 1.0, None
        yield "control", 10, 1.0, 18
        for ach in (0.7, 0.5, 0.3):
            yield "control", 24, ach, None


def run(model, turin_epw, out, tabula=False, national_season=False, diagnostics=False):
    from eureca_building.config import load_config

    config = json.loads((INPUTS / "Example_District_Config.json").read_text())
    config["model"]["Output path"] = str(out)
    config["simulation settings"].update({
        "start date": "01-01 00:00", "final date": "12-31 23:00",
        "Building energy model": model, "time steps per hour": "1",
    })
    if national_season:
        config["simulation settings"].update({
            "heating season start": "10-15 00:00", "heating season end": "04-16 00:00",
        })
    load_config(config)
    from eureca.city.city import City

    data = json.loads((INPUTS / "Example_District - Copia.geojson").read_text())
    template = data["features"][0]
    data["features"] = []
    cases = list(scenarios(turin_epw))
    if tabula:
        from tabula_it import REF, apply_reference
        stages = (["national_season", "no_bridges", "buffered"] if national_season
                  else ["geometry", "fabric", "bridges", "full"])
        if diagnostics:
            from tabula_diagnostics import STAGES, prepare
            stages = STAGES
        cases = [(code, 24, .3, None) for code in REF for _ in stages]
    metadata = {}
    for i, (code, hours, ach, setback) in enumerate(cases, 1):
        area, _, floors, width, envelope = TYPES[code]
        if tabula:
            floors = REF[code].floors
            # Long facades face east/west for these predominantly E/W windows.
            width = max(width, area / (floors * width))
        length = area / (floors * width)
        x, y = 726000 + i * 100, 5032700
        feature = copy.deepcopy(template)
        feature["geometry"]["coordinates"] = [[[
            [x, y], [x, y+width], [x+length, y+width], [x+length, y], [x, y],
        ]]]
        feature["properties"].update({
            "ExtWallCoeff": 1., "VolCoeff": 1., "id": i, "Name": f"case{i}",
            "End Use": f"case{i}", "Upper End Use": f"case{i}", "Lower End Use": "",
            "Solar Technologies": "", "Floors": floors, "Height": 3.0 * floors,
            "Envelope": envelope,
        })
        data["features"].append(feature)
    path = out / "district.geojson"
    path.write_text(json.dumps(data))
    city = City(
        city_model=str(path),
        epw_weather_file=str(turin_epw or INPUTS / "ITA_Venezia-Tessera.161050_IGDG.epw"),
        end_uses_types_file=str(INPUTS / "Schedules_total.xlsx"),
        envelope_types_file=str(INPUTS / "Materials.xlsx"),
        systems_templates_file=str(INPUTS / "systems.xlsx"),
        shading_calculation=False, building_model=model, output_folder=str(out),
    )
    city.initializer()
    base = city.end_uses_dict["residential"]
    winter = base.zone_system["temperature_setpoint"].schedule_lower.schedule == 20
    assert winter.sum() > 4000 and np.all(base.infiltration["infiltration"].schedule.schedule == 1)
    if national_season:
        assert winter.sum() == 183 * 24
    hour = np.arange(8760) % 24
    active = {n: np.logical_or.reduce([(hour >= a) & (hour < b) for a, b in spans])
              for n, spans in WINDOWS.items()}
    for i, (code, hours, ach, setback) in enumerate(cases, 1):
        zone, = city.buildings_objects[str(i)]._thermal_zones_list
        assert np.isclose(zone._net_floor_area, TYPES[code][0])
        if code.startswith("SFH"):
            zone.number_of_units = 1
        if tabula:
            stage = stages[(i-1) % len(stages)]
            surfaces = apply_reference(
                zone, code, model, "national_season" if diagnostics else stage,
                diagnostic=stage if diagnostics else None,
            )
            metadata[i] = dict(stage=stage, **surfaces)
        use = copy.deepcopy(base)
        use.zone_system["temperature_setpoint"].schedule_lower.schedule[winter & ~active[hours]] = setback or -100
        use.infiltration["infiltration"].schedule.schedule[:] = ach
        if diagnostics:
            metadata[i].update(prepare(zone, use, city.weather_file, winter, model, stage))
        city.end_uses_dict[f"case{i}"] = use
    city.simulate(output_type="csv")

    rows, controls = [], {}
    for i, (code, hours, ach, setback) in enumerate(cases, 1):
        area, target, _, _, envelope = TYPES[code]
        env = city.envelopes_dict[envelope]
        df = pd.read_csv(out / f"Results Bd case{i}.csv", sep=";", skiprows=[1])
        assert len(df) == 8760 and np.isfinite(df.to_numpy(dtype=float)).all()
        q = df["TZ sensible load [kW]"].to_numpy()
        t = df.filter(regex="^TZ Ta ").iloc[:, 0].to_numpy()
        if not setback:
            assert (q[winter & ~active[hours]] <= 0).all()
        fixed = df[["Appliances electric consumption [kWh]", "TZ DHW demand [kW]"]].values
        if not tabula or metadata[i]["stage"] != "full":
            np.testing.assert_array_equal(controls.setdefault(code, fixed), fixed)
        rows.append(dict(
            model=model, type=code, area=area, envelope=envelope, hours=hours,
            ach=ach, setback=setback, reference=target, heating=q.clip(min=0).sum()/area,
            cooling=-q.clip(max=0).sum()/area, dhw=fixed[:, 1].sum()/area,
            peak_kw=q.max(), min_winter_C=t[winter].min(), below18_h=(t[winter] < 18).sum(),
            wall_U=env.external_wall._u_value, roof_U=env.roof._u_value,
            floor_U=env.ground_floor._u_value, window_U=env.window.u_value,
        ))
        if tabula:
            for field in ("wall_U", "roof_U", "floor_U", "window_U", "envelope"):
                del rows[-1][field]
            rows[-1].update(metadata[i], heating_days=winter.sum() / 24)
            rows[-1]["error_pct"] = 100 * (rows[-1]["heating"] / target - 1)
    results = pd.DataFrame(rows).round(3)
    if diagnostics:
        from tabula_diagnostics import check_pairs
        check_pairs(results)
    results.to_csv(out / "comparison.csv", index=False)
    print(results.to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", choices=["1C", "2C"])
    parser.add_argument("--turin-epw", type=Path, help="Run archetypes with this Turin EPW instead of Venice sensitivity")
    parser.add_argument("--tabula", action="store_true", help="Compare detailed reference surfaces at 0.3 ACH")
    parser.add_argument("--national-season", action="store_true", help="Run full TABULA cases for 183 heating days")
    parser.add_argument("--diagnostics", action="store_true", help="Isolate boundary, solar and internal gain effects")
    args = parser.parse_args()
    if args.diagnostics and not args.national_season:
        parser.error("--diagnostics requires --national-season")
    if args.national_season and not args.tabula:
        parser.error("--national-season requires --tabula")
    if args.tabula and not args.turin_epw:
        parser.error("--tabula requires --turin-epw")
    output = Path(tempfile.mkdtemp(prefix=f"residential_{args.model}_"))
    print(output, flush=True)
    run(args.model, args.turin_epw, output, args.tabula, args.national_season, args.diagnostics)
