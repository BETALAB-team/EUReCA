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

#### Download buildings for your own district

Install the optional geodata dependencies in your EUReCA environment with
`python -m pip install ".[geodata]"` from the repository root. To select a
Veneto district and simulate it in one run, use either option below. The
launcher saves `prepared-district.geojson` in the chosen results directory.
A Shapefile boundary needs its companion files, including the `.prj`.

```sh
python -m eureca.city --draw-boundary --census-region 5 --output-dir results_drawn
python -m eureca.city --boundary study-area.shp --census-region 5 --output-dir results_file
```

To prepare the data for inspection before starting a simulation, run either:

```sh
python -m eureca.city.preprocess --draw-boundary --census-region 5 --output padova.geojson
python -m eureca.city.preprocess --boundary study-area.geojson --census-region 5 --output padova.geojson
```

In the map, pan or zoom to the site, click the corners and select **Use boundary**.
The map opens in your browser and sends the polygon to EUReCA on localhost.
The basemap uses OpenStreetMap tiles and loads Leaflet from a CDN. File input
also accepts multiple polygons and holes. The output preserves whole building
footprints intersecting the study area and uses a local metric UTM projection.

Run the prepared district with your site's weather and model inputs:

```sh
python -m eureca.city --city-model padova.geojson --weather site.epw --input-dir path/to/inputs --output-dir results_padova
```

The existing example weather and workbooks remain the defaults. The output
archetypes match the bundled workbooks. Review them when supplying custom
workbooks. Supply `--shading-backend lobe` if you want directional-lobe shading.

**Data and assumptions**

- **Footprints and use.** The downloader queries OpenStreetMap via Overpass, reconstructs member ways and courtyard rings, and excludes duplicate geometries, huts, roof-only features and footprints under 50 m². `--min-area` changes the threshold. Amenity, shop, cuisine and office evidence and mapped building types supply schedule labels. Raw OSM identifiers are retained. The workflow adapts the method from the 53rd AiCARR conference. [Khajedehi et al. (2024)](https://doi.org/10.1051/e3sconf/202452305007) · [OSM attribution and ODbL](https://www.openstreetmap.org/copyright)
- **Italian census.** `--census-region` takes an ISTAT region code (1–20). EUReCA downloads the official 2011 section geometries and counts, joins them by `SEZ2011`, and locates each building by an interior point. Missing end use is sampled from E3/E1, missing construction class from E8–E16, and missing floors use the modal E17–E20 class (four floors for “four or more”; ties use the lower class). These are tract estimates. The residential age distribution also serves as a proxy for buildings with other uses. The 1919–1945 and post-2005 census classes are mapped to the bundled 1930–1945 and 2005–2010 envelopes respectively. A four-digit OSM construction date takes precedence. `--seed` reproduces sampled assignments independently of input order. Omit the region outside Italy. [ISTAT boundaries and variables](https://www.istat.it/notizia/basi-territoriali-e-variabili-censuarie/)
- **Height.** Supply a local survey with `--height-layer heights.gpkg --height-field altezza`. The field must be height **above ground in metres**. The preprocessor averages positive heights of survey polygons whose interior points lie in the footprint. The national layer used in the paper covers provincial capitals as of 2003. Elsewhere, or without a matching survey value, EUReCA uses OSM height, then floor count times an assumed storey height (3 m by default). [National height layer catalogue](https://geodati.gov.it/geoportale/visualizzazione-metadati/scheda-metadati?metadataid=m_amte:299FN3:24d2c4ab-0036-4be0-c803-f1eded63c3fb)
- **Fallbacks.** Without usable evidence the defaults are two floors, residential use and a 1981–1990 envelope. Override them with `--default-floors`, `--default-use`, `--default-envelope` and `--storey-height`. Heating and cooling are assigned `IdealLoad` for demand studies. Specify real systems before interpreting equipment consumption. Inspect each feature’s `height_source`, `floors_source`, `use_source` and `envelope_source` to see which attributes were observed, inferred or assumed.
- **Repeat runs.** `--cache-dir` controls the download cache. The GeoJSON records the source, downloaded file hashes, boundary and assumptions in `eureca_preprocessing`. To request fresh data, choose a new cache directory. Use `--osm-file district.osm.pbf` for an offline district extract and prepopulate the census cache if using ISTAT offline. The public query is intended for district extents up to 100 km²; larger areas require a local extract. An existing output file is preserved.

#### Directional-lobe shading

The default urban shading method is `legacy`. To run the five-building example
with the article's directional-lobe model, use a separate output directory.

```sh
python -m eureca.city --shading-backend lobe --output-dir output_lobe
```

In Python, pass `shading_calculation=True, shading_backend="lobe"` to `City`.
Scenario cities inherit the selected method. During initialization EUReCA fits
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
copy as well. From the historical `dev` input directory, running `Main.py`
without arguments selects the original 2C example and its local inputs. With
launcher options or outside that input layout, it runs the packaged example.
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

### District scenarios

Constructing a `City` records its inputs. Call `initializer()` to inspect geometry
or weather before running. Both simulation modes initialize the city on demand.
The original `dev` example configuration, weather and workbooks remain available
under `eureca_ubem/Input` for scripts that supply those paths.

After simulating the baseline city, run an intervention study from a dedicated
working directory. The scenario runner creates temporary `Output_folderbase_*`
directories there and removes them after simulation.

```python
from eureca_ubem.Report import generate_summary_pdf

scenarios = {"solar": {"PV": 30, "TS": 5}}
stats = city_geojson.scenario_analysis(scenarios, output_folder="scenarios", n_assignment=25)
generate_summary_pdf("scenario_report.pdf", scenarios, stats)
```

Scenario energy totals use the building export's primary and non-renewable
primary energy columns in kWh. Scenario CO₂ totals use the same carrier contributions and scopes 1–3 as
`Total CO2 Emission` in `District_summary.csv`, expressed in tonnes.
The historical unscoped CO₂ column remains in the per-building export.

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
