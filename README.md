# EUReCA 

![Insert caption here](https://research.dii.unipd.it/betalab/wp-content/uploads/sites/33/2021/03/EUReCA_logo_300x300.jpg)

The Energy Urban Resistance Capacitance Approach provides an efficient and reliable Urban Building Energy Modeling platform, entirely developed in Python, aiming at simulating and predicting cities and urban areas energy consumption. The tool exploits a bottom-up modeling methodology, creating simple and useful dynamic building energy models.

This research project has been developed within the [BETALAB](https://research.dii.unipd.it/betalab/) research group of the University of Padua, Italy.

In order to access the tool's documentation, you can check out [this link](https://eureca.readthedocs.io/en/latest/)

## Python environment set up
The tool is distributed via the GitHub repository. As first step, you must create a new conda or venv environment. You can name it eureca.

`conda create -n eureca python=3.9`

and activate it:

``conda activate eureca``

Then install the following package in the created environment, the user can type:

``
pip install git+https://github.com/BETALAB-team/EUReCA
``

This will install the latest version. 

To install a specific version the user can type something like this:

``
pip install git+https://github.com/BETALAB-team/EUReCA@v1.0.0-beta
``

## Faster hourly building simulations

From a local checkout, install the optional compiler with `python -m pip install -e ".[speed]"`.
Use a Python version supported by Numba. The benchmark was tested with Python 3.12 and Numba 0.61.2.

`Building.simulate(weather)` automatically uses the compiled solver for complete
8,760-hour 1C and 2C runs with prescribed hourly infiltration and mechanical airflow per
zone, a standard air handling unit without humidity control, no natural
ventilation, and parameter-based or EN 15316 heating and cooling. Zone humidity
setpoints, solar thermal, PV and battery dispatch are included. Other configurations
and environments without Numba use the timestep solver. Pass `accelerated=False`
for a reference run or to retain per-hour diagnostic logging and custom hooks.
Floating-point rounding can differ between solvers.

The default result is the same pandas DataFrame. For downstream calculations,
`building.simulate(weather, return_arrays=True)` returns a dictionary keyed by
metric. Each value has one row per timestep and one column per zone in building
order, or one column for building totals. This avoids DataFrame construction
unless file export is requested.

Run the two benchmarks from the checkout root.

```sh
python benchmarks/annual_building.py 1C
python benchmarks/annual_building.py 2C
```

Each command sets up the example district's two-zone RB3 building, checks all
hourly outputs against the timestep solver, and times 31 warm runs. Timings
include 1,200 warm-up steps and 8,760 reported hours. Weather and building setup,
load preparation and file export are outside the timed call. The first call
can take several seconds to compile. Keep the process alive across buildings to
reuse the compiled functions.

## Preparing and run a simulation
### Input files

The [five-building example](examples/district/inputs) contains a complete set of simulation inputs.
To simulate cities energy consumption in EUReCA, some input files must be prepared:
 - A `weather_data.epw` weather file. These files are available at the [EnergyPlus](https://www.energyplus.net/weather) website.
 - A `EnvelopeTypes.xlsx` spreadsheet. It includes the thermo-physic properties of building envelopes. An example is available in the `materials_and_construction_test.xlsx`
 - A `Schedules.xlsx` spreadsheet. It includes the operational schedules of occupancy, appliances, temperature, humidity setpoints, HVAC usage for different end-uses. Example in `Schedules.xlsx`.
 - A `Systems.xlsx` spreadsheet. It includes data about the systems types that the user can apply. Example in `Systems.xlsx`.
 - A JSON configuration file defining simulation parameters, such as [Example_District_Config.json](examples/district/inputs/Example_District_Config.json).
 - The `city.geojson` model. See the next section for further info on the alternatives.

### The JSON city model
Currently, EUReCA can handle geojson shapefiles. 

The required attributes are:
- GeoJSON: 
  ```
  "id": integer, 
  "Name": "name", 
  "End Use": "schedule_archetype_name", 
  "Envelope": "envelope_archetype_name", 
  "Height": float, "Nfloors": integer, 
  "Floors": float, 
  "Heating System": "heating_system_name", 
  "Cooling System": "cooling_system_name",
  "Lower End Use": "schedule_archetype_name for ground floor",   # Optional (altrenative to end use)
  "Upper End Use": "schedule_archetype_name for upper floors",   # Optional (altrenative to end use)
  "Solar technologies": ["PV", "ST", "PV; ST"],                  # Optional
  ```
  
The strings in the city model's attribute table (`End Use` and `Envelope`) must match the labels of the End Uses and Envelope types listed in the `Schedules.xlsx` and `EnvelopeTypes.xlsx`.

`Heating System` and `Cooling System` must match one of the names given to the systems in the `Systems.xlsx` file, or chosen from the following items:
List of available heating systems:
- IdealLoad
- CondensingBoiler
- TraditionalBoiler
- A-W HP Staffel, Centralized, Low Temp Radiator
- A-W HP Staffel, Centralized, High Temp Radiator
- A-W HP Staffel, Centralized, Fan coil
- A-W HP Staffel, Centralized, Radiant surface
- G-W HP Staffel, Centralized, Low Temp Radiator
- G-W HP Staffel, Centralized, High Temp Radiator
- G-W HP Staffel, Centralized, Fan coil
- G-W HP Staffel, Centralized, Radiant surface
- Traditional Gas Boiler, Centralized, Low Temp Radiator
- Traditional Gas Boiler, Single, Low Temp Radiator
- Traditional Gas Boiler, Centralized, High Temp Radiator
- Traditional Gas Boiler, Single, High Temp Radiator
- Traditional Gas Boiler, Centralized, Fan coil
- Traditional Gas Boiler, Single, Fan coil
- Traditional Gas Boiler, Centralized, Radiant surface
- Traditional Gas Boiler, Single, Radiant surface
- Condensing Gas Boiler, Centralized, Low Temp Radiator
- Condensing Gas Boiler, Single, Low Temp Radiator
- Condensing Gas Boiler, Centralized, High Temp Radiator
- Condensing Gas Boiler, Single, High Temp Radiator
- Condensing Gas Boiler, Centralized, Fan coil
- Condensing Gas Boiler, Single, Fan coil
- Condensing Gas Boiler, Centralized, Radiant surface
- Condensing Gas Boiler, Single, Radiant surface
- Oil Boiler, Centralized, High Temp Radiator
- Oil Boiler, Single, High Temp Radiator
- Coal Heater, Centralized, High Temp Radiator
- Coal Heater, Single, High Temp Radiator
- District Heating, Centralized, Low Temp Radiator
- District Heating, Centralized, High Temp Radiator
- District Heating, Centralized, Fan coil
- District Heating, Centralized, Radiant surface
- Stove
- A-W Heat Pump, Centralized, Low Temp Radiator
- A-W Heat Pump, Single, Low Temp Radiator
- A-W Heat Pump, Centralized, Fan coil
- A-W Heat Pump, Single, Fan coil
- A-W Heat Pump, Centralized, Radiant surface
- A-W Heat Pump, Single, Radiant surface
- Electric Heater

List of available cooling systems:
- IdealLoad
- SplitAirCooler
- ChillerAirtoWater
- SplitAirConditioner
- A-A split
- A-W chiller, Centralized, Fan coil
- A-W chiller, Centralized, Radiant surface
- A-W chiller, Single, Fan coil
- A-W chiller, Single, Radiant surface

### Simulation

Run the bundled five-building example from the repository root:

```sh
python -m eureca_ubem --output-dir output_folder
```

The runner reads from [examples/district/inputs](examples/district/inputs) and
writes results and logs to the selected output directory. Use `--config` to
select a different simulation settings JSON. If running from an installed
package, pass `--input-dir` with the path to a copy of the example inputs.

#### Choose CSV files after simulation

For a district run, defer the hourly building CSVs and keep the standard
district summaries. Each call to `export_csv` reads the saved results without
running a solver. IDs are the keys in `city.buildings_objects`.

~~~python
city.simulate(print_single_building_results=False)
city.export_csv(building_ids=["18"], summaries=False)  # one building
city.export_csv(output_folder="all-results")           # all buildings and summaries
city.release_building_results()                        # remove the temporary archive
~~~

* Set `low_memory=True` on a fresh City to prepare and simulate one building
  at a time. This keeps geometry, summaries and optional CSV archives available.
  Annual zone arrays and final HVAC states are discarded. Leave the Python API
  default (`False`) if you need to inspect those states. The district CLI and
  the Spyder example use low-memory mode for dynamic simulations.
  To measure peak process memory, run
  `python benchmarks/benchmark_district.py 1C off --summary-only --low-memory --out results`
  and repeat without `--low-memory` for comparison.
* Set `export_csv=False` in `simulate` to skip summary CSVs as well. Use
  `export_geojson=False` to skip the GeoJSON. Summary tables remain available
  as `city.district_hourly_results` and `city.buildings_summary`.
* Use `city.export_csv(buildings=False)` for just the summaries.
* With individual files disabled, the default temporary archive lasts until
  the next successful run, explicit release or destruction of the City object.
  Allow about 1.4 GB of free temporary storage for the 1,000-building example.
  Set `retain_building_results=False` to skip the archive when only summaries
  are needed. Discarded building traces require a new simulation to recover.
* Pass `archive_dir="run-01"` for a **new** directory that survives process
  exit. Later use `from eureca.city import export_building_csv` and call
  `export_building_csv("run-01", "selected", building_ids=["18"])`.
  Omit the IDs to write all building files. Persistent archives contain
  building traces only. Keep the summary files if needed after process exit.

The CLI supports the same workflow. The second command reads the archive
without requiring weather or model inputs. Repeat `--building-id` for several
buildings or omit it for all. Use `--summaries-only` for a run without an
archive. With the configuration's `Print single building results` disabled
or `--no-csv`, the CLI prints the generated archive path unless summaries-only
mode is selected.

~~~sh
python -m eureca.city --defer-building-csv run-01 --output-dir summaries
python -m eureca.city --export-building-csv run-01 --building-id 18 --output-dir selected
~~~

#### Urban shading

When shading is enabled, choose `shading_backend` in Python or
`--shading-backend` on the district CLI.

* `dynamic` (default) uses legacy below 75 buildings and fractional lobe
  shading from 75 buildings with Numba enabled. Without Numba it uses legacy.
* `legacy` forces the original binary shading calculation.
* `lobe` forces fractional direct-beam shading at any size. Install
  `pip install -e ".[speed]"` for compiled fitting and queries.

~~~sh
python -m eureca.city --shading-backend lobe --output-dir output_lobe
python -m eureca.city --shading-backend dynamic --lobe-min-buildings 5
~~~

In Python, pass `shading_calculation=True, shading_backend="dynamic"` to
`City`. Set `lobe_min_buildings` to override the inclusive dynamic threshold,
even without Numba. Read `city.resolved_shading_backend` for the method used
(`None` if disabled). Neighbouring buildings count even if they only cast shadows.
To reproduce earlier results, explicitly select `legacy`. The two methods
produce different solar gains. See the [timings and accuracy checks](benchmarks/shading.md)
for warm and first-run costs, the crossover and limitations.

#### Repeating district simulations

Pass `shading_cache="run-cache"` and/or `thermal_cache="run-cache"` to
`City`. The CLI accepts `--shading-cache run-cache` and `--thermal-cache run-cache`.
The Python API and CLI default to no disk cache. The Spyder example saves
reusable files under the selected output folder. It enables thermal caching
for 2C by default. In the 1,000-building test, calculating 1C parameters took
about as long as validating and reading them.

| City flag after initialization | Reused data | When to recalculate |
| --- | --- | --- |
| `shading_cache_hit` | Lobe fits | Changes to vertices, normals, holes, ownership relationships or fitting backend |
| `exposure_cache_hit` | Hourly sunlit fractions | New fit geometry or different ordered solar azimuths or elevations |
| `thermal_cache_hit` | Zone heat transfer, resistance and capacity parameters | Changes to model, surface areas after overlap correction, construction or window thermal properties |

Only lobe shading uses the two shading caches. Hourly exposure stores exact
float64 fractions for samples below full exposure and restores other hours
as fully sunlit. In memory, each surface uses whichever takes less space,
sparse samples or a full array. The simulation expands sparse samples only
while using them. Reading `surface.direct_sunlit_fraction` directly keeps a
writable full array for that surface. Existing cache files remain compatible.

Legacy and disabled shading can still reuse thermal parameters.
The thermal cache excludes weather, schedules, internal gains, airflows, HVAC
sizing and simulation state. These are prepared for each run. Cache entries
are numeric NPZ files and can be removed to reclaim disk space.

To compare initial and repeat runs, use the same cache directory and two
different output directories. `exposure_s` and `thermal_parameters_s` are
already included in `city_s`. Exposure is also included in `geometry_s`.

~~~sh
python benchmarks/benchmark_district.py 2C lobe --low-memory --summary-only --shading-cache cache --thermal-cache cache --out first
python benchmarks/benchmark_district.py 2C lobe --low-memory --summary-only --shading-cache cache --thermal-cache cache --out repeat
~~~

For a series of schedule scenarios with fixed geometry, envelope and weather,
construct one fresh City and call `city.simulate(low_memory=True,
print_single_building_results=False, retain_building_results=False)` for each
scenario. This reuses the existing geometry, thermal parameters and hourly
shading. Save each run's summaries before the next call. Reset random seeds
between scenarios if the sampled residential loads must be identical.
Summary-only runs aggregate NumPy arrays directly. Individual files and
deferred export still use the full building output format.

#### Lobe geometry

During lobe initialization EUReCA fits
one record per convex receiver piece from nearby walls and roofs of other
buildings, then queries those records on the weather time grid. Geometry must
use metre coordinates with x east, y north and z up. GeoJSON courtyard openings
are preserved. Partition CityJSON faces containing inner rings before loading.
The geometry adapter uses EUReCA's envelope directly as the caster geometry.

For each window and opaque surface the sunlit fraction scales direct beam once.
Diffuse shortwave and sky longwave keep their usual treatment. Windows on a
given surface share its area-average exposure. The calibration uses a 250 m
horizontal search radius, up to 160 caster lobes, a biweight kernel and
overlap parameter 0.6. [Article code and frozen reference data](https://github.com/Mohamad-k97/Voxel_Shading_for_UBEM/tree/bda9e7306292e95e0d040fb80623fa7c1ca664e9)

### Example inputs and legacy datasets

| Location | Contents |
| --- | --- |
| [District inputs](examples/district/inputs) | The complete five-building example used by `python -m eureca_ubem`. |
| [Padua variants](examples/district/variants/padua) | An alternate district footprint and a QGIS-exported schedule workbook. These are sample inputs for the Python API. |
| [Envelope datasets](examples/datasets/envelopes) | The URBEM and Swedish TABULA archetype workbooks. |
| [Templates](examples/templates) | The blank envelope input workbook. |

`eureca_ubem/Input` retains byte-identical copies of the five legacy datasets
for callers using those paths. When updating a dataset, update its compatibility
copy as well. `Input/Main.py` forwards to the package entry point.
`Input/simulation.py` remains the older integration for callers that supply
their own input paths and optional local `appsettings.json`.

### Python API

For a custom district model, use the Python API:

```
import os


# CONFIG FILE LOADING
from eureca_building.config import load_config
load_config("path_to_your_config\\config.json")

from eureca.city.city import City

# SET INPUT FILES
weather_file = os.path.join(".","path_to_you_input","weather_file.epw")
schedules_file = os.path.join(".","path_to_you_input","Schedules.xlsx")
materials_file = os.path.join(".","path_to_you_input","materials_and_construction_test.xlsx")
city_model_file = os.path.join(".","path_to_you_input","citymodel.geojson")
systems_file = os.path.join(".","systems.xlsx")

# Creation of the City object and simulation
city_geojson = City(
    city_model=city_model_file,
    epw_weather_file=weather_file,
    end_uses_types_file=schedules_file,
    envelope_types_file=materials_file,
    systems_templates_file=systems_file,
)
city_geojson.simulate(print_single_building_results=True, output_type="csv")
```

The `eureca` package groups code by domain. City simulation lives in
`eureca.city`, and the first building modules are grouped under
`eureca.building.system` and `eureca.building.occupant`. Existing imports
from `eureca_ubem.city`, `eureca_building.systems`, and
`eureca_building.internal_load` resolve to the same modules.

### Output report
If `output_folder=os.path.join(".","your_output_folder")` is set, outputs are printed in the output folder.
Each file is a csv or a parquet with the main output variables of each building.

### How to cite EUReCA
In case you want to use EUReCA for your own research project, please cite the following paper: 

@article{\
PRATAVIERA2021544,\
title = {EUReCA: An open-source urban building energy modelling tool for the efficient evaluation of cities energy demand},\
journal = {Renewable Energy},\
volume = {173},\
pages = {544-560},\
year = {2021},\
issn = {0960-1481},\
doi = {https://doi.org/10.1016/j.renene.2021.03.144}, \
url = {https://www.sciencedirect.com/science/article/pii/S0960148121005085}, \
author = {Enrico Prataviera and Pierdonato Romano and Laura Carnieletto and Francesco Pirotti and Jacopo Vivian and Angelo Zarrella},\
keywords = {Urban building energy modelling, Lumped-capacitance thermal networks, Semantic georeferenced data, EUReCA, District simulation}\
}
