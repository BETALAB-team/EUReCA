"""Independent reference checks and known discrepancies awaiting fixes."""

from types import SimpleNamespace

import numpy as np
import pytest

from eureca.building import thermal_zone
from eureca_building.test.test_thermal_zone_state import zone_inputs


def test_closed_zone_vapour_mass_balance(monkeypatch):
    duration = 3600
    volume = 48.0
    dry_air_mass = volume * 1.2
    source = 1e-5
    initial_ratio = 0.0105
    monkeypatch.setattr(thermal_zone, "CONFIG", SimpleNamespace(time_step=duration))
    zone = thermal_zone.ThermalZone("closed zone", [], net_floor_area=16.0, volume=volume)
    zone.reset_init_values(X=initial_ratio)

    final_ratio, _, latent_load = zone.latent_balance(
        "phiset", [0.0, 0.0], 0.0, 0.0, source, 20.0, 101325.0,
    )

    assert dry_air_mass * (final_ratio - initial_ratio) == pytest.approx(source * duration, abs=1e-13)
    assert latent_load == 0.0


@pytest.mark.parametrize("model", ["1C", "2C"])
def test_natural_ventilation_report_units(zone_inputs, model):
    zone, weather, *_ = zone_inputs
    zone.natural_ventilation = SimpleNamespace(
        get_timestep_ventilation_mass_flow=lambda step, *_: [0.02, 0.0][step],
    )
    for step in range(2):
        zone.solve_timestep(step, weather, model)
    airflow = zone.nat_vent_info["airflow_rate"]
    np.testing.assert_array_equal(airflow["L/s"][:2], [20.0, 0.0])
    np.testing.assert_array_equal(airflow["m3/s"][:2], [0.02, 0.0])
    np.testing.assert_array_equal(airflow["m3/h"][:2], [72.0, 0.0])
    np.testing.assert_allclose(airflow["vol/h"][:2], [1.5, 0.0], rtol=1e-14)
    np.testing.assert_array_equal(airflow["kg/s"][:2], [0.024, 0.0])
    np.testing.assert_array_equal(zone.nat_vent_air_flow_rate[:2], airflow["kg/s"][:2])
