"""Check scenario reports against the district's existing per-interval accounting."""

from types import SimpleNamespace

import pandas as pd
import pytest


@pytest.mark.parametrize("steps_per_hour", [1, 2, 4])
def test_one_hour_scoped_report(steps_per_hour, tmp_path, monkeypatch):
    from eureca.config import CONFIG

    monkeypatch.setattr(CONFIG, "output_path", str(tmp_path))
    from eureca.city._district_summary import building_emissions_by_scope, district_summary
    from eureca.city.city import City

    # Distribute the same physical activity across hourly or subhourly bins.
    grid_kg = (0, 0.4164, 0.08328)
    gas_district_tonnes = (0.0015, 0, 0.0003)
    columns = {}
    for scope in (1, 2, 3):
        columns[f"Grid  CO2 Emission Scope {scope} [kg CO2]", ""] = grid_kg[scope - 1]
        for fuel in ("Gas", "Oil", "Wood", "Coal", "Solar"):
            columns[f"{fuel} CO2 Emission Scope {scope} [kg CO2]", "Bd fixture"] = (
                gas_district_tonnes[scope - 1] if fuel == "Gas" else 0
            )
    frame = pd.DataFrame([columns] * steps_per_hour) / steps_per_hour
    frame.columns = pd.MultiIndex.from_tuples(frame.columns)
    contributions = dict(building_emissions_by_scope(frame))
    district = pd.DataFrame(contributions)
    for carrier, unit in (("Gas", "Sm3"), ("Oil", "L"), ("Coal", "kg"), ("Wood", "kg")):
        district[f"{carrier} consumption [{unit}]"] = 0
    district["Electric Load [MW]"] = 0
    for carrier in ("Gas", "Oil", "Wood", "Coal", "Solar", "Grid Electricity"):
        for kind in ("Renewable", "Non-Renewable"):
            district[f"{carrier} Primary {kind} Energy [MW]"] = 0
    district["Total Primary Energy [MW]"] = district["Non-Renewable Primary Energy [MW]"] = 0
    expected = sum(grid_kg) / 1000 + sum(gas_district_tonnes)
    reported = district_summary(district, steps_per_hour, 100)
    assert reported.loc[reported[0] == "Total CO2 Emission", 1].item() == pytest.approx(expected)

    building = SimpleNamespace(intervention_cost=0, primary_energy=0, primary_energy_nren=0,
                               co2_emission=99, scenario_co2_tonnes=sum(series.sum() for series in contributions.values()))
    city = City.__new__(City)
    city.no_intervention_buildings = {"a": building}
    city.base_scenarios = {"base_PV": SimpleNamespace(buildings_objects={"a": building})}
    assignments = pd.DataFrame({"id": ["a"], "baseline": [""], "renovated": ["PV"]})
    stats = city.generate_scenario_cost_dataframes({"study": assignments})
    assert stats["study"]["co2_emission"] == pytest.approx([expected, expected])
