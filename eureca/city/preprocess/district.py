"""Convert observed footprints and tract-level estimates into EUReCA building inputs."""
import hashlib
import math
import random
import re
from itertools import chain

import geopandas as gpd
import numpy as np
import pandas as pd
from shapely.geometry import mapping
from shapely.ops import unary_union


PAPER = "https://doi.org/10.1051/e3sconf/202452305007"
CENSUS_AGES = ("Before 1930", "1930-1945", "1945-1960", "1961-1970", "1971-1980",
               "1981-1990", "1991-2000", "2000-2005", "2005-2010")
AMENITIES = {
    "school": "school", "kindergarten": "school", "college": "school", "university": "university",
    "hospital": "medical", "clinic": "medical", "doctors": "medical", "pharmacy": "shop",
    "restaurant": "food", "cafe": "food", "fast_food": "food", "bar": "food", "pub": "food",
    "place_of_worship": "worship", "theatre": "cultural", "cinema": "cultural", "library": "cultural",
    "bank": "services", "post_office": "services", "townhall": "services",
}
BUILDING_USES = {
    **AMENITIES, "church": "worship", "retail": "shop", "commercial": "services", "office": "services",
    "warehouse": "industrial", "industrial": "industrial", "apartments": "residential",
    "residential": "residential", "house": "residential", "detached": "residential",
    "terrace": "residential", "dormitory": "residential", "semidetached_house": "residential",
}


def study_boundary(frame):
    if frame.crs is None:
        raise ValueError("The boundary needs a CRS. Include the .prj file with a Shapefile.")
    if frame.empty or not frame.geom_type.isin(["Polygon", "MultiPolygon"]).all():
        raise ValueError("Provide a nonempty Polygon or MultiPolygon boundary.")
    geographic = frame.to_crs(4326)
    if not geographic.is_valid.all() or geographic.is_empty.any():
        raise ValueError("The boundary is empty or invalid. Check for crossing edges.")
    region = unary_union(geographic.geometry)
    west, south, east, north = region.bounds
    if not (-180 <= west < east <= 180 and -80 <= south < north <= 84 and east - west < 180):
        raise ValueError("Expected a district in the UTM latitude range, away from the antimeridian.")
    return region


def use_from_tags(tags):
    """Rank OSM evidence consistently when several uses occur in one building."""
    if tags.get("amenity") in AMENITIES:
        return 0, AMENITIES[tags["amenity"]]
    if tags.get("shop") not in (None, "no", "vacant"):
        return 1, "shop"
    if tags.get("cuisine"):
        return 2, "food"
    if tags.get("office") not in (None, "no", "vacant"):
        return 3, "services"
    return None


def height_value(value):
    match = re.fullmatch(r"(\d+(?:\.\d+)?)\s*(?:m)?", str(value).strip())
    if match:
        number = float(match[1])
        if math.isfinite(number) and number > 0:
            return number
    return None


def weighted_class(row, fields, labels, seed, source_id):
    weights = np.array([row[k] for k in fields], dtype=float)
    if not np.all(np.isfinite(weights)) or min(weights) < 0 or sum(weights) <= 0:
        return None
    # Each choice depends only on the building, seed and field. Reordering the
    # extract or selecting adjacent buildings cannot change the assigned class.
    key = hashlib.sha256(f"{seed}/{source_id}/{fields[0]}".encode()).digest()
    return random.Random(key).choices(labels, weights=weights, k=1)[0]


def age_from_year(year):
    if not re.fullmatch(r"\d{4}", str(year)):
        return None
    for end, label in zip((1929, 1945, 1960, 1970, 1980, 1990, 2000, 2005, 2010), CENSUS_AGES):
        if int(year) <= end:
            return label
    return "After 2010"


def nearby(frame, geometry, predicate):
    if frame is None or frame.empty:
        return ()
    return (frame.iloc[i] for i in frame.sindex.query(geometry, predicate=predicate))


def district_features(region, crs, polygons, nodes, sections=None, heights=None, *,
                      min_area=50., floor_height=3., default_floors=2, seed=0,
                      default_envelope="1981-1990", default_use="residential"):
    area = gpd.GeoSeries([region], crs=4326).to_crs(crs).iloc[0]
    poi_records = []
    for source_id, geom, tags in chain(nodes, polygons):
        use = use_from_tags(tags)
        if use and geom is not None and not geom.is_empty:
            poi_records.append((source_id, *use, geom.representative_point()))
    pois = gpd.GeoDataFrame(poi_records, columns=["source_id", "priority", "use", "geometry"],
                            geometry="geometry", crs=crs)
    seen = set()
    for source_id, geom, tags in sorted(polygons, key=lambda record: record[0]):
        if tags.get("building") in (None, "no", "hut", "roof") or geom is None or geom.is_empty:
            continue
        if geom.geom_type not in ("Polygon", "MultiPolygon") or not geom.is_valid or geom.area < min_area:
            continue
        if not area.intersects(geom) or area.touches(geom):
            continue
        key = geom.normalize().wkb
        if key in seen:
            continue
        seen.add(key)
        # A boundary building keeps its entire footprint for area, volume and shading.
        center = geom.representative_point()
        tracts = list(nearby(sections, center, "intersects"))
        tract = min(tracts, key=lambda r: r["SEZ2011"]) if tracts else None
        evidence = [(r.priority, r.source_id, r.use) for r in nearby(pois, geom, "covers")]
        own = use_from_tags(tags)
        if own:
            evidence.append((own[0], source_id, own[1]))
        if evidence:
            _, poi_id, use = min(evidence, key=lambda x: (x[0], x[1] != source_id, x[1]))
            use_source = f"OSM {poi_id}"
        else:
            use = BUILDING_USES.get(tags["building"])
            use_source = "OSM building"
        if use is None and tract is not None and pd.notna(tract.E1) and 0 <= tract.E3 <= tract.E1:
            use = weighted_class({"res": tract.E3, "other": tract.E1-tract.E3},
                                 ["res", "other"], ["residential", "services"], seed, source_id)
            use_source = "ISTAT 2011 sample"
        envelope = age_from_year(tags.get("start_date"))
        age_source = "OSM start_date"
        if envelope is None and tract is not None:
            envelope = weighted_class(tract, [f"E{i}" for i in range(8, 17)], CENSUS_AGES, seed, source_id)
            age_source = "ISTAT 2011 sample"

        measured = [r.height_m for r in nearby(heights, geom, "covers")]
        height = float(np.mean(measured)) if measured else height_value(tags.get("height"))
        height_source = "height layer mean" if measured else "OSM height"
        levels = str(tags.get("building:levels", "")).strip()
        floors = int(levels.partition(".")[0]) if re.fullmatch(r"[1-9]\d*(?:\.0+)?", levels) else None
        floor_source = "OSM building:levels"
        if floors is None and height is not None:
            floors = max(1, math.floor(height / floor_height + .5))
            floor_source = "derived from height"
        if floors is None and tract is not None:
            weights = np.array([tract[f"E{i}"] for i in range(17, 21)], dtype=float)
            if np.isfinite(weights).all() and min(weights) >= 0 and max(weights) > 0:
                floors = int(weights.argmax()) + 1
                floor_source = "ISTAT 2011 modal floors"
        if floors is None:
            floors, floor_source = default_floors, "assumed"
        if height is None:
            height, height_source = floors * floor_height, "floors x assumed storey height"
        properties = {
            "id": source_id.replace("/", "-"), "Name": source_id.replace("/", "-"),
            "osm_name": tags.get("name", ""), "osm_id": source_id, "Height": height, "Floors": floors,
            "Envelope": envelope or default_envelope, "End Use": use or default_use,
            "Heating System": "IdealLoad", "Cooling System": "IdealLoad", "Solar technologies": "",
            "height_source": height_source, "floors_source": floor_source,
            "envelope_source": age_source if envelope else "assumed",
            "use_source": use_source if use else "assumed",
            "SEZ2011": str(int(tract.SEZ2011)) if tract is not None else "",
        }
        yield {"type": "Feature", "properties": properties, "geometry": mapping(geom)}
