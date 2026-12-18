"""Build receiver records from the district envelope and evaluate them on its weather grid."""
from concurrent.futures import ThreadPoolExecutor
import os

import numpy as np
from scipy.spatial import cKDTree

from eureca.city import _lobe_cache
from eureca.city._progress import _progress
from eureca.building.geometry import directional_lobes as lobes
from eureca.building.geometry.surface import store_sunlit
from eureca.building.geometry.directional_lobes import RADIUS_M, fit_record, sun_directions, surface_faces


class DistrictLobeShading:
    def __init__(self, physical_surfaces, buildings, *, cache_dir=None):
        self.cache_hit = False
        self.exposure_cache_hit = False
        self._fit_path = None
        path = None
        if cache_dir is not None:
            receivers = {}
            for owner, building in buildings.items():
                for zone in building._thermal_zones_list:
                    for surface in zone._surface_list:
                        if surface.surface_type in ("ExtWall", "Roof"):
                            receivers.setdefault(surface, owner)
            if receivers:
                ordered = [(owner, surface) for surface, owner in receivers.items()]
                path = _lobe_cache.cache_path(cache_dir, physical_surfaces, ordered)
                self._fit_path = path
                cached = _lobe_cache.load(path, ordered)
                if cached is not None:
                    self.receivers = cached
                    self.cache_hit = True
                    return

        # The physical envelope casts once per building. Thermal zones may split
        # the same facade into multiple receivers with different sunlit fractions.
        casters = [(owner, face)
                   for owner, surface in _progress(physical_surfaces, "Lobe shading: caster surfaces")
                   for face in surface_faces(surface)]
        tree = cKDTree([face.center[:2] for _, face in casters]) if casters else None
        self.receivers = {}
        jobs = []
        targets = []
        batch = lobes.CasterBatch([face for _, face in casters]) if casters and lobes._kernels else None
        label = "Lobe shading: fitting buildings" if batch is None else "Lobe shading: preparing buildings"
        for owner, building in _progress(buildings.items(), label):
            for zone in building._thermal_zones_list:
                for surface in zone._surface_list:
                    if surface.surface_type not in ("ExtWall", "Roof") or surface in self.receivers:
                        continue
                    pieces = surface_faces(surface)
                    area = sum(piece.area for piece in pieces)
                    records = []
                    for piece in pieces:
                        nearby = tree.query_ball_point(piece.center[:2], RADIUS_M) if tree is not None else []
                        ids = [i for i in nearby if casters[i][0] != owner]
                        if batch is None:
                            candidates = [(i, casters[i][1]) for i in ids]
                            records.append((piece.area/area, fit_record(piece, candidates)))
                        else:
                            jobs.append((piece, ids))
                            targets.append((records, piece.area/area))
                    self.receivers[surface] = (pieces[0].normal, records)

        if jobs:
            # Compiled fitting releases the GIL. Keep stable piece order for summation.
            with ThreadPoolExecutor(max_workers=min(8, os.cpu_count() or 1)) as pool:
                results = zip(targets, pool.map(batch.record, jobs))
                for (records, weight), record in _progress(
                        results, "Lobe shading: fitting faces", total=len(jobs)):
                    records.append((weight, record))

        if path is not None:
            _lobe_cache.save(path, self.receivers)

    def apply_weather(self, hourly_data):
        # EUReCA's weather azimuth has zero at south. The paper uses zero at north.
        azimuth = (np.asarray(hourly_data["solar_position_azimuth"]) + 180.) % 360.
        elevation = np.asarray(hourly_data["solar_position_elevation"])
        self.exposure_cache_hit = False
        path = None
        if self._fit_path is not None:
            path = _lobe_cache.exposure_path(self._fit_path, azimuth, elevation)
            if _lobe_cache.load_exposure(path, self.receivers, len(azimuth)):
                self.exposure_cache_hit = True
                return
        directions = sun_directions(azimuth, elevation)
        label = "Lobe shading: hourly exposure" + (" (cached fits)" if self.cache_hit else "")
        for surface, (normal, records) in _progress(self.receivers.items(), label):
            front_daylight = np.flatnonzero((elevation > 0.) & (directions @ normal > 1e-6))
            a, e = azimuth[front_daylight], elevation[front_daylight]
            shaded = np.zeros_like(e, dtype=float)
            for weight, record in records:
                shaded += weight * record.shaded_fraction(a, e)
            sunlit = 1. - np.clip(shaded, 0., 1.)
            changed = sunlit != 1.
            store_sunlit(surface, len(azimuth), front_daylight[changed], sunlit[changed])
        if path is not None:
            _lobe_cache.save_exposure(path, self.receivers)
