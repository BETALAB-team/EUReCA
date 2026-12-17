"""Compare annual fractional shading against the original SciPy and Shapely path."""
import argparse
from contextlib import ExitStack
import json
from pathlib import Path
import tempfile
from unittest.mock import patch

import numpy as np

from stock import INPUT, generate


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--count", type=int, default=10)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    from eureca.config import load_config

    with tempfile.TemporaryDirectory() as work, ExitStack() as stack:
        settings = json.loads((INPUT / "Example_District_Config.json").read_bytes())
        settings["model"]["Output path"] = work
        settings["simulation settings"]["time steps per hour"] = "1"
        load_config(settings)
        from eureca.city.city import City
        from eureca.logs import handler, root_logger
        stack.callback(handler.close)
        stack.callback(root_logger.removeHandler, handler)
        from eureca.building.geometry import directional_lobes as lobes
        from eureca.city._lobe_shading import DistrictLobeShading

        if lobes._kernels is None:
            raise RuntimeError("Install the speed extra for this comparison")
        path = Path(work)/"district.geojson"
        path.write_text(json.dumps(generate(args.count)))
        city = City(city_model=str(path), output_folder=work, building_model="1C",
                    shading_calculation=True, shading_backend="lobe",
                    epw_weather_file=str(INPUT / "ITA_Venezia-Tessera.161050_IGDG.epw"),
                    end_uses_types_file=str(INPUT / "Schedules_total.xlsx"),
                    envelope_types_file=str(INPUT / "Materials.xlsx"),
                    systems_templates_file=str(INPUT / "systems.xlsx"))
        surfaces = list(city._lobe_shading.receivers)
        fast = np.array([s.direct_sunlit_fraction for s in surfaces])
        with patch.object(lobes, "_kernels", None):
            reference = DistrictLobeShading(city._lobe_casters, city.buildings_objects)
            reference.apply_weather(city.weather_file.hourly_data)
        slow = np.array([s.direct_sunlit_fraction for s in surfaces])
        active = (slow < 1.) | (fast < 1.)
        delta = np.abs(slow[active]-fast[active])
        result = dict(buildings=args.count, surfaces=len(surfaces), affected_hours=int(active.sum()),
                      fractional_hours=int(((fast > 0.) & (fast < 1.)).sum()),
                      mean_abs_fraction=float(delta.mean()), max_abs_fraction=float(delta.max()),
                      p99_abs_fraction=float(np.quantile(delta, .99)),
                      over_001=int((delta > .01).sum()))
        args.out.write_text(json.dumps(result, indent=2)+"\n")
        print(result)


if __name__ == "__main__":
    main()
