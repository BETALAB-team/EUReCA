"""Prepare EUReCA building footprints for a supplied or hand-drawn district."""
import json
import math

import geopandas as gpd
import pandas as pd

from . import sources
from .district import PAPER, district_features, study_boundary
from .map import draw_boundary


def prepare(args):
    if args.output.suffix.lower() != ".geojson":
        raise ValueError("Choose a .geojson output for EUReCA.")
    if args.output.exists():
        raise FileExistsError(f"Output already exists: {args.output}. Choose a new filename.")
    if not (math.isfinite(args.min_area) and args.min_area >= 0 and math.isfinite(args.storey_height)
            and args.storey_height > 0 and args.default_floors > 0):
        raise ValueError("Minimum area must be nonnegative and floor height and count must be positive.")
    region = draw_boundary() if args.draw_boundary else study_boundary(gpd.read_file(args.boundary))
    geographic = gpd.GeoSeries([region], crs=4326)
    crs = geographic.estimate_utm_crs()
    projected = geographic.to_crs(crs).iloc[0]
    # Query an expanded bounding box so crossing ways can be assembled before the exact AOI test.
    search_area = gpd.GeoSeries([projected.buffer(100)], crs=crs).to_crs(4326).iloc[0]
    if not args.osm_file and projected.envelope.area > 100e6:
        raise ValueError("For extents above 100 km² supply a regional .osm.pbf with --osm-file.")
    print("Reading OpenStreetMap buildings and points of interest…", flush=True)
    osm_file = args.osm_file or sources.fetch_osm(search_area, args.cache_dir, args.overpass_url)
    polygons, points = sources.osm_layers(osm_file, crs, search_area)
    metadata = {
        "method": PAPER, "boundary_wgs84": region.__geo_interface__, "source_osm": {
            "attribution": "© OpenStreetMap contributors, ODbL 1.0", "license": "https://www.openstreetmap.org/copyright",
            "location": str(args.osm_file) if args.osm_file else args.overpass_url,
            "file": osm_file.name, "sha256": sources.digest(osm_file),
        },
        "assumptions": {"seed": args.seed, "min_footprint_m2": args.min_area, "storey_height_m": args.storey_height,
                        "default_floors": args.default_floors, "default_envelope": args.default_envelope,
                        "default_use": args.default_use, "heating_and_cooling": "IdealLoad"},
    }
    sections = heights = None
    if args.census_region:
        print(f"Reading ISTAT 2011 census sections for region {args.census_region}…", flush=True)
        sections, metadata["source_istat_2011"] = sources.census_sections(args.census_region, args.cache_dir, search_area, crs)
    if args.height_layer:
        heights = sources.local_vectors(args.height_layer, search_area, crs, [args.height_field])
        heights["height_m"] = pd.to_numeric(heights[args.height_field], errors="coerce")
        if not heights.geom_type.isin(["Polygon", "MultiPolygon"]).all():
            raise ValueError("The height survey must contain polygons.")
        heights = heights[heights.height_m.between(0, float("inf"), inclusive="neither")].copy()
        heights.geometry = heights.representative_point()
        metadata["source_height"] = {"file": str(args.height_layer), "field_metres": args.height_field}
    features = list(district_features(region, crs, polygons, points, sections, heights, seed=args.seed,
                                      min_area=args.min_area, floor_height=args.storey_height,
                                      default_floors=args.default_floors, default_use=args.default_use,
                                      default_envelope=args.default_envelope))
    if not features:
        raise ValueError("No eligible buildings in the boundary. Check the extract coverage and --min-area.")
    result = {"type": "FeatureCollection", "crs": {"type": "name", "properties": {"name": crs.to_string()}},
              "eureca_preprocessing": metadata, "features": features}
    encoded = json.dumps(result, ensure_ascii=False, allow_nan=False)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("x", encoding="utf-8") as file:
        file.write(encoded)
    assumed = sum("assumed" in (f["properties"]["envelope_source"], f["properties"]["use_source"],
                                f["properties"]["floors_source"]) for f in features)
    noun = "building" if len(features) == 1 else "buildings"
    print(f"Prepared {len(features)} {noun} in {crs.to_string()}. Buildings using fallback archetypes or floor counts: {assumed}.")
    print(args.output.resolve())
    return args.output
