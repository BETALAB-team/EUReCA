"""CLI options shared by the simulator and standalone preprocessing."""
from pathlib import Path


OVERPASS = "https://overpass.openstreetmap.fr/api/interpreter"


def add_source_options(command, *, simulation=False):
    """Add the same source choices to both district preparation and simulation."""
    boundary = command.add_mutually_exclusive_group(required=not simulation)
    if simulation:
        boundary.add_argument("--city-model", type=Path, help="existing GeoJSON or CityJSON (default: bundled example)")
    boundary.add_argument("--boundary", type=Path, help="district boundary (.shp with CRS, or GeoJSON)")
    boundary.add_argument("--draw-boundary", action="store_true", help="draw a polygon in the browser")
    command.add_argument("--cache-dir", type=Path, default=Path.home()/".cache"/"eureca"/"geodata")
    osm = command.add_mutually_exclusive_group()
    osm.add_argument("--osm-file", type=Path, help="use a local .osm or .pbf extract covering the boundary")
    osm.add_argument("--overpass-url", default=OVERPASS, help="Overpass interpreter endpoint")
    command.add_argument("--census-region", type=int, choices=range(1, 21), metavar="1..20",
                         help="download ISTAT 2011 sections and counts for this Italian region (Veneto: 5)")
    command.add_argument("--height-layer", type=Path, help="optional polygon survey with above-ground heights in metres")
    command.add_argument("--height-field", default="altezza")
    command.add_argument("--seed", type=int, default=0, help="seed for census-based assignments")
    command.add_argument("--min-area", type=float, default=50., help="minimum footprint area in square metres")
    command.add_argument("--storey-height", type=float, default=3., help="metres per floor when deriving missing values")
    command.add_argument("--default-floors", type=int, default=2)
    command.add_argument("--default-envelope", default="1981-1990", help="fallback archetype from the envelope workbook")
    command.add_argument("--default-use", default="residential", help="fallback archetype from the schedules workbook")
