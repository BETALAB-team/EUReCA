"""Check district load accounting with deterministic building results."""

from types import SimpleNamespace

import geopandas as gpd
import pandas as pd
import pytest


LOAD_FIELDS = (
    "TZ sensible load [kW]",
    "TZ latent load [kW]",
    "TZ AHU pre heater load [kW]",
    "TZ AHU post heater load [kW]",
    "TZ DHW demand [kW]",
)
UPPER_ZONE = [(10, 2, 1, 3, 4), (-8, -1, -2, 0, 0)]
LOWER_ZONE = [(-15, -4, -2, 5, 6), (12, 3, 0, 2, 8)]
SINGLE_ZONE = [(1, 1, 0, 1, 2), (-2, -2, 0, 0, 0)]
DISTRICT_TOTAL = [(-4, -1, -1, 9, 12), (2, 0, -2, 2, 8)]


def _building_with_loads(name, zones):
    samples = len(zones[0][1])
    building_fields = (
        "Heating system gas consumption [Sm3]", "Heating system oil consumption [L]",
        "Heating system wood consumption [kg]", "Heating system electric consumption [kWh]",
        "Cooling system electric consumption [kWh]", "Appliances electric consumption [kWh]",
        "AHU electric consumption [kWh]", "Given to Grid [kWh]", "Primary Energy [kWh]",
        "Primary Non-Renewable Energy [kWh]", "CO2 Emission [kg CO2]",
    )
    columns = {(field, name): [0.0] * samples for field in building_fields}
    for carrier in ("Gas", "Oil", "Wood", "Coal", "Solar", "Grid Electricity"):
        for kind in ("Renewable", "Non-Renewable"):
            owner = "" if carrier == "Grid Electricity" and kind == "Renewable" else name
            columns[f"{carrier} Primary {kind} Energy [kWh]", owner] = [0.0] * samples
        label = "Grid " if carrier == "Grid Electricity" else carrier
        owner = "" if carrier == "Grid Electricity" else name
        for scope in (1, 2, 3):
            columns[f"{label} CO2 Emission Scope {scope} [kg CO2]", owner] = [0.0] * samples
    for zone_name, trace in zones:
        for field, values in zip(LOAD_FIELDS, zip(*trace)):
            columns[field, zone_name] = [float(value) for value in values]
    return SimpleNamespace(
        name=name,
        _thermal_zones_list=[
            SimpleNamespace(name=zone_name, get_zone_info=lambda: {"Floor area": 10.0})
            for zone_name, _ in zones
        ],
        simulate=lambda *args, **kwargs: pd.DataFrame(columns),
    )


@pytest.mark.parametrize("zone_order", [("upper", "lower"), ("lower", "upper"), ()],
                         ids=["upper-first", "lower-first", "single-zone-only"])
def test_district_timestep_loads_sum_all_zones(monkeypatch, tmp_path, zone_order):
    from eureca.config import CONFIG

    monkeypatch.setattr(CONFIG, "output_path", str(tmp_path))
    from eureca.city import city

    index = pd.date_range("2025-07-17", periods=2, freq="15min")
    monkeypatch.setattr(city, "CONFIG", SimpleNamespace(
        start_date=index[0], number_of_time_steps=len(index), time_step=900, ts_per_hour=4,
    ))
    buildings = {1: _building_with_loads("Single", [("single", SINGLE_ZONE)])}
    if zone_order:
        traces = {"upper": UPPER_ZONE, "lower": LOWER_ZONE}
        buildings[2] = _building_with_loads("Mixed", [(name, traces[name]) for name in zone_order])

    district = SimpleNamespace(
        buildings_objects=buildings, buildings_info=dict.fromkeys(buildings),
        output_geojson=gpd.GeoDataFrame(
            {"new_id": list(buildings)},
            geometry=gpd.points_from_xy(list(buildings), [0] * len(buildings)),
            crs="EPSG:4326",
        ),
        weather_file=None, output_folder=tmp_path,
        loads_calculation=lambda **kwargs: None,
        make_district_summary=lambda *args: None,
    )
    city.City.simulate(district)

    expected = pd.DataFrame(DISTRICT_TOTAL if zone_order else SINGLE_ZONE,
                            index=index, columns=list(LOAD_FIELDS), dtype=float)
    for filename in ("District_hourly_summary.csv", "District_hourly_summary2.csv"):
        actual = pd.read_csv(tmp_path / filename, sep=";", index_col=0, parse_dates=True)
        pd.testing.assert_frame_equal(actual[list(LOAD_FIELDS)], expected,
                                      check_exact=True, check_freq=False)

@pytest.mark.parametrize("solver, options", [
    ("python", {"accelerated": False}),
    ("numba", {"require_numba": True}),
    ("auto", {}),
])
@pytest.mark.parametrize("write_files", [False, True])
def test_one_solver_for_every_building(monkeypatch, tmp_path, solver, options, write_files):
    from unittest.mock import Mock
    from eureca.config import CONFIG
    monkeypatch.setattr(CONFIG, "output_path", str(tmp_path))
    from eureca.city import city

    results = Mock()
    results.finish.return_value = (None, None)
    monkeypatch.setattr(city, "DistrictResults", lambda config: results)
    buildings = {i: Mock() for i in range(12)}
    district = SimpleNamespace(
        buildings_objects=buildings, buildings_info=dict.fromkeys(buildings),
        output_geojson=None, weather_file=None, output_folder=tmp_path,
        loads_calculation=lambda **kwargs: None,
    )
    city.City.simulate(district, solver=solver, print_single_building_results=write_files,
                       output_type="parquet", retain_building_results=False,
                       export_csv=False, export_geojson=False)
    for building in buildings.values():
        expected = {"output_folder": tmp_path, "output_type": "parquet"} if write_files else {"output_folder": None}
        building.simulate.assert_called_once_with(None, **expected, **options)
