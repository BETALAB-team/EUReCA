"""OSM extracts, ISTAT 2011 census sections and user-supplied height surveys."""

import hashlib
import json
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path
from zipfile import BadZipFile, ZipFile

import geopandas as gpd
import pandas as pd
import pyogrio
import requests


from .arguments import OVERPASS

ISTAT = "https://www.istat.it/storage/cartografia"
VARIABLES = ISTAT + "/variabili-censuarie/dati-cpa_2011.zip"
HEADERS = {"User-Agent": "EUReCA-DistrictPreprocessor/1.0 (+https://github.com/BETALAB-team/EUReCA)"}


def digest(path):
    checksum = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            checksum.update(block)
    return checksum.hexdigest()


def download(url, path, params=None):
    """Publish a complete file in the cache only after the response finishes."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as target:
        temporary = Path(target.name)
    try:
        with requests.get(url, params=params, headers=HEADERS, timeout=(10, 95), stream=True) as response:
            response.raise_for_status()
            with temporary.open("wb") as target:
                for block in response.iter_content(512 * 1024):
                    target.write(block)
        if path.suffix == ".zip":
            with ZipFile(temporary) as archive:
                if not archive.namelist():
                    raise ValueError(f"Empty archive from {url}")
        elif path.suffix == ".osm":
            # Overpass can return a partial result with a runtime error and HTTP 200.
            with temporary.open("rb") as stream:
                parser = ET.iterparse(stream, events=("start", "end"))
                if next(parser)[1].tag != "osm":
                    raise ValueError(f"{url} did not return OSM XML")
                for event, elem in parser:
                    if event == "end":
                        if elem.tag == "remark":
                            raise ValueError(f"Overpass: {elem.text}")
                        elem.clear()
        temporary.replace(path)
    except (ET.ParseError, BadZipFile, StopIteration) as error:
        raise ValueError(f"Incomplete or unexpected geodata from {url}. Retry or supply a local extract.") from error
    finally:
        if temporary.exists():
            temporary.unlink()


def fetch_osm(boundary, cache, endpoint=OVERPASS):
    """Fetch complete ways and relation members in one district-sized request."""
    west, south, east, north = boundary.bounds
    bounds = f"{south:.8f},{west:.8f},{north:.8f},{east:.8f}"
    selectors = "".join(f'nwr["{key}"]({bounds});' for key in ("building", "amenity", "shop", "cuisine", "office"))
    query = f"[out:xml][timeout:60];({selectors});(._;>>;);out body;"
    key = hashlib.sha256((endpoint + query).encode()).hexdigest()[:20]
    path = cache / f"osm-{key}.osm"
    if not path.exists():
        download(endpoint, path, {"data": query})
    return path


def osm_layers(path, crs, extent):
    """GDAL assembles member ways and inner rings before exposing multipolygons."""
    if pyogrio.__gdal_version__ < (3, 7, 0) or "OSM" not in pyogrio.list_drivers():
        raise ValueError("OSM input requires a pyogrio build with GDAL 3.7+ and the OSM driver.")
    layers = []
    for name in ("multipolygons", "points"):
        frame = pyogrio.read_dataframe(path, layer=name, TAGS_FORMAT="JSON")
        # Assemble the complete OSM topology before spatial filtering. A node-level
        # filter during the GDAL read can drop outer ways and courtyard rings.
        west, south, east, north = extent.bounds
        frame = frame.cx[west:east, south:north]
        frame = frame.to_crs(crs)
        records = []
        for row in frame.to_dict("records"):
            geom = row.pop("geometry")
            other = row.pop("other_tags", None)
            tags = json.loads(other) if isinstance(other, str) else {}
            tags.update({k: str(v) for k, v in row.items() if pd.notna(v)})
            if name == "points":
                source_id = "node/" + tags["osm_id"]
            elif "osm_way_id" in tags:
                source_id = "way/" + tags["osm_way_id"]
            else:
                source_id = "relation/" + tags["osm_id"]
            records.append((source_id, geom, tags))
        layers.append(records)
    return layers


def local_vectors(path, boundary, crs, columns):
    """Filter large layers in their native CRS before projecting the features."""
    info = pyogrio.read_info(path)
    if not info["crs"]:
        raise ValueError(f"Missing CRS in {path}")
    missing = set(columns) - set(info["fields"])
    if missing:
        raise ValueError(f"Missing fields in {path}: {sorted(missing)}")
    bbox = tuple(gpd.GeoSeries([boundary], crs=4326).to_crs(info["crs"]).total_bounds)
    return pyogrio.read_dataframe(path, columns=columns, bbox=bbox).to_crs(crs)


def census_sections(region, cache, boundary, crs):
    """Join ISTAT's regional boundaries and national count archive by SEZ2011."""
    code = f"R{region:02d}"
    stem = f"{code}_11_WGS84"
    urls = [f"{ISTAT}/basi_territoriali/WGS_84_UTM/2011/{stem}.zip", VARIABLES]
    paths = [cache / url.rsplit("/", 1)[1] for url in urls]
    for url, path in zip(urls, paths):
        if not path.exists():
            download(url, path)
    with ZipFile(paths[0]) as archive:
        [member] = [n for n in archive.namelist() if Path(n).name.lower() == stem.lower() + ".shp"]
    sections = local_vectors(f"/vsizip/{paths[0].resolve().as_posix()}/{member}", boundary, crs, ["SEZ2011"])
    if sections.empty:
        raise ValueError(f"No ISTAT sections intersect the study extent in region {region}.")
    fields = ["SEZ2011", "E1", "E3"] + [f"E{i}" for i in range(8, 21)]
    with ZipFile(paths[1]) as archive:
        [member] = [n for n in archive.namelist() if Path(n).name == f"{code}_indicatori_2011_sezioni.csv"]
        with archive.open(member) as stream:
            counts = pd.read_csv(stream, encoding="latin1", sep=";", usecols=fields)
    sections["SEZ2011"] = pd.to_numeric(sections["SEZ2011"]).astype("int64")
    sections = sections.merge(counts, on="SEZ2011", how="left", validate="one_to_one")
    provenance = [{"url": url, "sha256": digest(path)} for url, path in zip(urls, paths)]
    return sections, provenance
