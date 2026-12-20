"""Exercise the same variable hourly flows in the Python and Numba solvers."""
from copy import deepcopy
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest


ROOT = Path(__file__).resolve().parents[2]


@pytest.mark.parametrize("model", ["1C", "2C"])
def test_scheduled_airflow_matches_python(model, tmp_path):
    pytest.importorskip("numba")
    subprocess.run([sys.executable, __file__, model], cwd=tmp_path, check=True)


if __name__ == "__main__":
    sys.path.insert(0, str(ROOT / "benchmarks"))
    from annual_building import prepare

    building, weather = prepare(sys.argv[1])
    hour = np.arange(8760) % 24
    for i, zone in enumerate(building._thermal_zones_list):
        zone.extra_heat_loss = 30. + 10. * i
        ahu = zone.air_handling_unit
        zone.infiltration_air_flow_rate = np.where(hour < 6, 0., 0.1 + i * 0.02)
        ahu.air_flow_rate_kg_S = np.where((hour >= 8) & (hour < 19), 0.25, 0.)
        ahu.electric_consumption_W = ahu.electric_consumption_based_on_mass_flow_rate(ahu.air_flow_rate_kg_S)
    reference = deepcopy(building)
    expected = reference.simulate(weather, accelerated=False)
    actual = building.simulate(weather, require_numba=True)
    pd.testing.assert_frame_equal(actual, expected, atol=1e-9, rtol=1e-10)
    for z, other in zip(building._thermal_zones_list, reference._thermal_zones_list):
        np.testing.assert_allclose([z.Ta0, z.xm0, *z.Tm0], [other.Ta0, other.xm0, *other.Tm0],
                                   atol=1e-9, rtol=1e-10)
