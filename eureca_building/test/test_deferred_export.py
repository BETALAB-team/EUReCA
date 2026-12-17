"""Exercise late CSV export without repeating any thermal simulation."""
from types import SimpleNamespace
import json

import geopandas as gpd
import numpy as np
import pandas as pd
import pytest

from eureca.building._result_export import write_building_csv
from eureca_building.test.test_district_timestep_loads import _building_with_loads, SINGLE_ZONE


def test_numeric_csv_matches_pandas(tmp_path):
    frame = pd.DataFrame({("TZ Ta [°C]", "north;room"): [1.125, -0., np.nan, np.inf],
                          ("Energy", ""): [0, 1, 2, 3]})
    frame.to_csv(tmp_path/"expected.csv", index=False, float_format="%.2f", sep=";")
    write_building_csv(frame, tmp_path/"actual.csv")
    assert (tmp_path/"expected.csv").read_bytes() == (tmp_path/"actual.csv").read_bytes()


@pytest.fixture
def district(tmp_path, monkeypatch):
    from eureca.config import CONFIG
    monkeypatch.setattr(CONFIG, "output_path", str(tmp_path))
    from eureca.city import city
    monkeypatch.setattr(city, "CONFIG", SimpleNamespace(
        start_date=pd.Timestamp("2025-01-31 23:45"), number_of_time_steps=2,
        time_step=900, ts_per_hour=4))
    obj = city.City.__new__(city.City)
    obj.buildings_objects = {i: _building_with_loads(f"B{i}", [("zone", SINGLE_ZONE)])
                             for i in [1, 2]}
    for building in obj.buildings_objects.values():
        building._thermal_zones_list[0]._net_floor_area = 10.
    obj.buildings_info = dict.fromkeys(obj.buildings_objects)
    obj.output_geojson = gpd.GeoDataFrame({"new_id": [1, 2]},
                                         geometry=gpd.points_from_xy([0, 1], [1, 2]), crs="EPSG:4326")
    obj.loads_calculation = lambda **kwargs: None
    obj.output_folder = tmp_path
    obj.weather_file = None
    return obj


def test_defer_select_and_release(district, tmp_path):
    district.simulate(False, export_csv=False, export_geojson=False)
    assert not list(tmp_path.glob("*.csv"))
    assert not list(tmp_path.glob("*.geojson"))
    original = district.buildings_objects[1].simulate()
    for b in district.buildings_objects.values():
        b.simulate = lambda *a, **k: pytest.fail("unexpected simulation")
    with pytest.raises(KeyError):
        district.export_csv([1, 404])
    assert not list(tmp_path.glob("*.csv"))
    files = district.export_csv("1")
    assert files == [tmp_path/"Results B1.csv"]
    assert not (tmp_path/"Results B2.csv").exists()
    original.to_csv(tmp_path/"expected", index=False, float_format="%.2f", sep=";")
    assert files[0].read_bytes() == (tmp_path/"expected").read_bytes()
    assert (tmp_path/"District_summary.csv").exists()
    assert len(district.export_csv(summaries=False)) == 2
    assert "new_id" in district.output_geojson
    row = district.buildings_summary.loc[1]
    assert row["January Heating Demand [MWh]"] == pytest.approx(.00125)
    assert row["February Cooling Demand [MWh]"] == pytest.approx(-.001)
    folder = district._building_archive.path
    district.release_building_results()
    assert not folder.exists()
    with pytest.raises(RuntimeError, match="No retained"):
        district.export_csv()
    district.export_csv(buildings=False)


def test_persistent_archive_cli(district, tmp_path):
    from eureca.city.__main__ import main
    path = tmp_path/"archive"
    district.simulate(False, archive_dir=path, export_csv=False, export_geojson=False)
    district.release_building_results()
    main(["--export-building-csv", str(path), "--output-dir", str(tmp_path), "--building-id", "2"])
    assert (tmp_path/"Results B2.csv").exists()
    assert not (tmp_path/"Results B1.csv").exists()
    with pytest.raises(FileExistsError):
        district.simulate(False, archive_dir=path)


def test_no_retention_and_repeat_run(district):
    district.simulate(False, export_csv=False, export_geojson=False)
    previous = district._building_archive.path
    district.simulate(False, retain_building_results=False, export_geojson=False)
    assert not previous.exists()
    assert district._building_archive is None
    assert district.district_hourly_results.shape == (2, 43)


@pytest.mark.parametrize("value, expected", [(0, False), (1, True), ("False", False), (False, False)])
def test_config_export_flag(value, expected, tmp_path):
    from pathlib import Path
    from eureca.config import Config
    settings = json.loads(Path(__file__).with_name("config.json").read_text())
    settings["model"]["Output path"] = str(tmp_path)
    settings["simulation settings"]["Print single building results"] = value
    assert Config.from_json(settings).print_single_building_results is expected
