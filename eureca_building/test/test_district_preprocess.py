"""Offline tests for district preparation. Public servers are never required."""
import json
import threading
from urllib.parse import urlsplit
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import geopandas as gpd
import pytest
import requests
from shapely.geometry import Point, Polygon, box, shape

pytest.importorskip("pyogrio")
from eureca.city.preprocess import sources
from eureca.city.preprocess.__main__ import main
from eureca.city.preprocess.district import district_features, study_boundary
from eureca.city.preprocess.map import draw_boundary


@pytest.mark.parametrize("ext", [".shp", ".geojson"])
def test_offline_file_preparation(tmp_path, ext, monkeypatch):
    outline = box(11.8801, 45.4001, 11.8804, 45.4004)
    boundary = tmp_path / ("boundary" + ext)
    aoi = gpd.GeoDataFrame(geometry=[outline], crs=4326)
    (aoi.to_crs(32632) if ext == ".shp" else aoi).to_file(boundary)
    xml = ET.Element("osm", version="0.6")
    shell = box(11.88, 45.40, 11.8805, 45.4005)
    for i, (x, y) in enumerate(shell.exterior.coords[:-1], 1):
        ET.SubElement(xml, "node", id=str(i), lat=str(y), lon=str(x))
    node = ET.SubElement(xml, "node", id="5", lat="45.4002", lon="11.8802")
    ET.SubElement(node, "tag", k="amenity", v="school")
    way = ET.SubElement(xml, "way", id="42")
    for i in [1, 2, 3, 4, 1]:
        ET.SubElement(way, "nd", ref=str(i))
    for k, v in {"building": "yes", "height": "12 m", "start_date": "1962"}.items():
        ET.SubElement(way, "tag", k=k, v=v)
    osm = tmp_path/"input.osm"
    ET.ElementTree(xml).write(osm, encoding="utf-8", xml_declaration=True)
    monkeypatch.setattr(sources.requests, "get", lambda *a, **k: pytest.fail("unexpected download"))
    out = tmp_path/"district.geojson"
    args = ["--boundary", str(boundary), "--osm-file", str(osm), "--output", str(out)]
    main(args)
    data = json.loads(out.read_text(encoding="utf-8"))
    [feature] = data["features"]
    props = feature["properties"]
    assert (props["id"], props["Floors"], props["Height"]) == ("way-42", 4, 12.)
    assert (props["Envelope"], props["End Use"], props["use_source"]) == ("1961-1970", "school", "OSM node/5")
    assert props["Heating System"] == props["Cooling System"] == "IdealLoad"
    assert gpd.read_file(out).crs.to_epsg() == 32632
    expected_area = gpd.GeoSeries([shell], crs=4326).to_crs(32632).area.iloc[0]
    assert shape(feature["geometry"]).area == pytest.approx(expected_area)
    with pytest.raises(SystemExit):
        main(args)
    assert json.loads(out.read_text(encoding="utf-8")) == data


def test_region_holes_duplicates_and_seeded_census(tmp_path):
    region = Polygon(box(450000, 5000000, 450100, 5000100).exterior.coords,
                     [box(450010, 5000010, 450030, 5000030).exterior.coords])
    region_wgs = gpd.GeoSeries([region], crs=32632).to_crs(4326).iloc[0]
    building = box(450040, 5000040, 450060, 5000060)
    buildings = [
        ("way/1", building, {"building": "yes"}), ("way/2", building, {"building": "yes"}),
        ("way/3", box(450015, 5000015, 450025, 5000025), {"building": "yes"}),
        ("way/4", box(450065, 5000050, 450066, 5000051), {"building": "yes"}),
        ("way/5", box(450070, 5000050, 450080, 5000060), {"building": "roof"}),
    ]
    attrs = {f"E{i}": 0 for i in range(8, 21)}
    attrs.update(SEZ2011=280600000123, E1=10, E3=10, E12=5, E20=8)
    sections = gpd.GeoDataFrame([attrs], geometry=[region], crs=32632)
    def run(items, heights=None):
        return list(district_features(region_wgs, 32632, items, [], sections, heights, seed=7))
    [feature] = run(buildings)
    props = feature["properties"]
    assert props["id"] == "way-1" and props["End Use"] == "residential"
    assert (props["Envelope"], props["Floors"], props["Height"]) == ("1971-1980", 4, 12.)
    assert run(list(reversed(buildings))) == [feature]
    heights = gpd.GeoDataFrame({"height_m": [8., 10., 50.]}, crs=32632,
                               geometry=[Point(450041, 5000041), Point(450045, 5000045), Point(450005, 5000005)])
    [surveyed] = run(buildings, heights)
    assert surveyed["properties"]["Height"] == 9.
    assert surveyed["properties"]["floors_source"] == "derived from height"


def test_census_archive_join(tmp_path):
    region = box(11.8, 45.4, 11.81, 45.41)
    stem = "R05_11_WGS84"
    sections = gpd.GeoDataFrame({"SEZ2011": [280600000001]}, geometry=[region], crs=4326)
    sections.to_crs(32632).to_file(tmp_path/f"{stem}.shp")
    with ZipFile(tmp_path/f"{stem}.zip", "w") as archive:
        for path in tmp_path.glob(stem + ".*"):
            if path.suffix != ".zip":
                archive.write(path, f"{stem}/{path.name}")
    fields = ["SEZ2011", "E1", "E3"] + [f"E{i}" for i in range(8, 21)]
    with ZipFile(tmp_path/"dati-cpa_2011.zip", "w") as archive:
        archive.writestr("Sezioni di Censimento/R05_indicatori_2011_sezioni.csv",
                         ";".join(fields)+"\n"+";".join(["280600000001"]+["2"]*(len(fields)-1)))
    rows, provenance = sources.census_sections(5, tmp_path, region, 32632)
    assert rows.SEZ2011.tolist() == [280600000001] and rows.E16.tolist() == [2]
    assert len(provenance) == 2 and all(len(source["sha256"]) == 64 for source in provenance)


def test_invalid_or_unreferenced_boundary():
    with pytest.raises(ValueError, match="CRS"):
        study_boundary(gpd.GeoDataFrame(geometry=[box(0, 0, 1, 1)]))
    with pytest.raises(ValueError, match="crossing"):
        study_boundary(gpd.GeoDataFrame(geometry=[Polygon([(0, 0), (1, 1), (0, 1), (1, 0)])], crs=4326))


def test_map_accepts_only_valid_geometry_from_its_session():
    import queue
    urls = queue.Queue()
    result = queue.Queue()
    thread = threading.Thread(target=lambda: result.put(draw_boundary(urls.put)), daemon=True)
    thread.start()
    url = urls.get(timeout=5)
    origin = "http://" + urlsplit(url).netloc
    assert "Use boundary" in requests.get(url, timeout=5).text
    headers = {"Origin": origin}
    assert requests.post(url+"boundary", headers=headers, json={"type":"Point","coordinates":[0,0]}, timeout=5).status_code == 400
    polygon = box(11.88, 45.40, 11.89, 45.41)
    assert requests.post(url+"boundary", json=polygon.__geo_interface__, timeout=5).status_code == 403
    assert requests.post(url+"boundary", headers=headers, json=polygon.__geo_interface__, timeout=5).status_code == 200
    assert result.get(timeout=5).equals(polygon)
    thread.join(timeout=5)
    assert not thread.is_alive()


def test_incomplete_overpass_response_cannot_enter_cache(tmp_path, monkeypatch):
    class Response:
        def __enter__(self):
            return self

        def __exit__(self, *args):
            pass

        def raise_for_status(self):
            pass

        def iter_content(self, size):
            yield b"<osm><remark>query timed out</remark></osm>"

    monkeypatch.setattr(sources.requests, "get", lambda *args, **kwargs: Response())
    with pytest.raises(ValueError, match="timed out"):
        sources.fetch_osm(box(11, 45, 11.01, 45.01), tmp_path)
    assert list(tmp_path.iterdir()) == []
