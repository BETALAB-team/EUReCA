"""Progress reports completed buildings without changing the simulation order."""
from io import StringIO
import sys

import pytest


@pytest.mark.parametrize("target", ["terminal", "spyder", "redirected"])
def test_progress_output(target, monkeypatch, tmp_path):
    from eureca.config import CONFIG
    monkeypatch.setattr(CONFIG, "output_path", str(tmp_path))
    from eureca.city.city import _progress

    class Stream(StringIO):
        def isatty(self):
            return target == "terminal"

    if target == "spyder":
        Stream.__module__ = "ipykernel.iostream"
    stream = Stream()
    monkeypatch.setattr(sys, "stdout", stream)
    items = _progress(["A", "B"], "Building simulation")
    assert next(items) == "A"
    assert "1/2" not in stream.getvalue()
    assert next(items) == "B"
    assert "2/2" not in stream.getvalue()
    assert list(items) == []
    if target == "redirected":
        assert stream.getvalue() == ""
    else:
        assert "0/2" in stream.getvalue()
        assert stream.getvalue().endswith("2/2\n")


@pytest.mark.parametrize("backend", ["legacy", "lobe"])
def test_shading_progress_in_spyder(backend, monkeypatch, tmp_path):
    from types import SimpleNamespace
    import numpy as np
    from eureca.config import CONFIG
    monkeypatch.setattr(CONFIG, "output_path", str(tmp_path))
    from eureca.city.city import City
    from eureca.building.geometry import directional_lobes
    from eureca_building.test.test_directional_shading import wall

    class Stream(StringIO):
        __module__ = "ipykernel.iostream"

    district = City.__new__(City)
    district.shading_calculation = True
    district.resolved_shading_backend = backend
    face = wall(0, 10)
    face._centroid = np.array([0., 0., 5.])
    face._azimuth = 0.
    face.check_surface_coincidence = lambda other: False
    district._City__city_surfaces = [face]
    district._lobe_casters = [("B", wall(2, 8))]
    zone = SimpleNamespace(_surface_list=[face])
    district.buildings_objects = {"A": SimpleNamespace(_thermal_zones_list=[zone])}
    district.weather_file = SimpleNamespace(hourly_data={
        "solar_position_azimuth": np.array([-180.]),
        "solar_position_elevation": np.array([45.]),
    })
    stream = Stream()
    monkeypatch.setattr(sys, "stdout", stream)
    district.geometric_preprocessing()
    if backend == "legacy":
        stages = ["Legacy shading: finding neighbours", "Legacy shading: hourly masks"]
    else:
        stages = ["Lobe shading: caster surfaces", "Lobe shading: hourly exposure"]
        if directional_lobes._kernels:
            stages.append("Lobe shading: fitting faces")
        else:
            stages.append("Lobe shading: fitting buildings")
    for stage in stages:
        updates = [s for s in stream.getvalue().splitlines() if s.startswith(stage)]
        assert updates[0].endswith("0/1")
        assert updates[-1].endswith("1/1")
