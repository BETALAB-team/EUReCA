"""Independent reference checks and known discrepancies awaiting fixes."""

from types import SimpleNamespace

import pytest

from eureca.building import thermal_zone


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
