"""Run a real district in an isolated interpreter with its own calendar."""
from pathlib import Path
import subprocess
import sys

import pytest


@pytest.mark.parametrize("model", ["1C", "2C"])
def test_streamed_district(tmp_path, model):
    pytest.importorskip("numba")
    subprocess.run([sys.executable, str(Path(__file__).resolve()), model], cwd=tmp_path, check=True)


def check_district(model):
    import json
    import random

    import numpy as np
    import pandas as pd

    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "benchmarks"))
    from stock import INPUT, SEED, generate
    from eureca.config import load_config

    config = json.loads((INPUT / "Example_District_Config.json").read_bytes())
    config["model"]["Output path"] = "output"
    config["simulation settings"].update({
        "start date": "01-01 00:00", "final date": "12-31 23:00",
        "time steps per hour": "1", "Building energy model": model,
    })
    Path("output").mkdir()
    load_config(config)
    from eureca.city.city import City

    Path("stock.geojson").write_text(json.dumps(generate(5)))
    city = City(
        city_model="stock.geojson", building_model=model, output_folder="output",
        epw_weather_file=str(INPUT / "ITA_Venezia-Tessera.161050_IGDG.epw"),
        end_uses_types_file=str(INPUT / "Schedules_total.xlsx"),
        envelope_types_file=str(INPUT / "Materials.xlsx"),
        systems_templates_file=str(INPUT / "systems.xlsx"),
        shading_calculation=True, shading_backend="legacy",
    )
    zones = [z for b in city.buildings_objects.values() for z in b._thermal_zones_list]
    masks = [s.shading_coefficient for z in zones for s in z._surface_list
             if isinstance(getattr(s, "shading_coefficient", None), np.ndarray)]
    assert masks and all(mask.dtype == np.bool_ for mask in masks)

    def simulate(stream, retain=False):
        random.seed(SEED)
        np.random.seed(SEED)
        city.simulate(False, solver="numba", low_memory=stream,
                      export_csv=False, export_geojson=False, retain_building_results=retain)

    simulate(True, retain=True)
    hourly = city.district_hourly_results
    summary = city.buildings_summary
    gain = "phi_ia" if model == "1C" else "Q_il_kon_I"
    for zone in zones:
        assert not zone.internal_loads_list and not zone.infiltration_list
        assert not zone.domestic_hot_water_list
        assert not hasattr(zone, gain)
    key = next(iter(city.buildings_objects))
    files = city.export_csv([key], summaries=False)
    assert len(files) == 1 and len(pd.read_csv(files[0], sep=";", header=[0, 1])) == 8760
    city.release_building_results()

    # Reuse the same geometry and compare direct array aggregation to archived frames.
    for stream in (True, False):
        simulate(stream)
        pd.testing.assert_frame_equal(hourly, city.district_hourly_results, check_exact=True)
        pd.testing.assert_frame_equal(summary, city.buildings_summary, check_exact=True)
    assert all(hasattr(zone, gain) for zone in zones)


if __name__ == "__main__":
    check_district(sys.argv[1])
