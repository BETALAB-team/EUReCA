"""Annual solver equivalence and fallback checks."""
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest

from eureca_building.test.test_building_compatibility import configured_building


def test_array_results_preserve_every_metric(configured_building):
    building, _, _, weather = configured_building
    kwargs = dict(t_start=0, t_stop=3, preprocessing_ts=0)
    frame = building.simulate(weather, **kwargs)
    arrays = building.simulate(weather, return_arrays=True, **kwargs)
    assert set(arrays) == set(frame.columns.get_level_values(0))
    for metric, values in arrays.items():
        np.testing.assert_array_equal(values, frame[metric].to_numpy().reshape(3, -1))


def test_custom_systems_decline_before_mutation(configured_building):
    pytest.importorskip("numba")
    from eureca.building import _annual

    building, _, calls, weather = configured_building
    assert not _annual.run(building, weather, 1200, {})
    assert not calls


@pytest.mark.parametrize("model", ["1C", "2C"])
def test_hourly_building_against_timestep_solver(model):
    pytest.importorskip("numba")
    # Configuration is loaded before importing the simulation modules. Use a
    # fresh interpreter so other tests' global calendars cannot affect the run.
    root = Path(__file__).resolve().parents[2]
    subprocess.run([sys.executable, str(root / "benchmarks/annual_building.py"),
                    model, "--repeat", "2"], check=True, cwd=root)


def test_required_numba_rejects_partial_run(configured_building):
    building, _, calls, weather = configured_building
    with pytest.raises(RuntimeError, match="Numba cannot simulate"):
        building.simulate(weather, t_start=0, t_stop=3, preprocessing_ts=0, require_numba=True)
    assert not calls
