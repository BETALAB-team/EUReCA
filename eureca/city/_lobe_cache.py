"""Persistent, weather-independent lobe fits. Never deserialize Python objects."""
import hashlib
import os
from pathlib import Path
import tempfile
from zipfile import BadZipFile

import numpy as np

from eureca.building.geometry import directional_lobes as lobes


def cache_path(directory, casters, receivers):
    # Bump the format version when the fitting algorithm or packing changes.
    version = (1, lobes.RADIUS_M, lobes.MAX_CASTERS, lobes.PLANE_EPS, lobes._kernels is not None)
    digest = hashlib.sha256(repr(version).encode())
    owners = {}
    for group in (casters, receivers):
        digest.update(len(group).to_bytes(8, "little"))
        for owner, surface in group:
            # Only owner equality affects self-shadow exclusion.
            digest.update(owners.setdefault(owner, len(owners)).to_bytes(8, "little"))
            rings = (surface._vertices, *getattr(surface, "_shading_holes", ()))
            digest.update(len(rings).to_bytes(8, "little"))
            for values in (surface._normal, *rings):
                array = np.asarray(values, dtype="<f8")
                digest.update(repr(array.shape).encode())
                digest.update(array.tobytes())
    return Path(directory) / (digest.hexdigest() + ".npz")


def save(path, receivers):
    """Atomically publish flat arrays, with offsets for pieces and their casters."""
    normals, pieces, weights, azimuths, counts, ids, packed = [], [], [], [], [], [], []
    for normal, records in receivers.values():
        normals.append(normal)
        pieces.append(len(records))
        for weight, record in records:
            weights.append(weight)
            azimuths.append(record.normal_azimuth)
            counts.append(len(record.caster_ids))
            ids.append(record.caster_ids)
            packed.append(record.packed)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as tmp:
        name = Path(tmp.name)
    try:
        with name.open("wb") as stream:
            np.savez(stream, key=path.stem, normals=normals, pieces=pieces, weights=weights,
                     azimuths=azimuths, counts=counts, ids=np.concatenate(ids),
                     packed=np.concatenate(packed))
        os.replace(name, path)
    finally:
        name.unlink(missing_ok=True)


def load(path, receivers):
    """Return a cache miss for incomplete, damaged or incompatible records."""
    try:
        with np.load(path, allow_pickle=False) as data:
            if data["key"].item() != path.stem:
                return None
            normals, pieces, weights, azimuths, counts, ids, packed = (
                data[k] for k in ("normals", "pieces", "weights", "azimuths", "counts", "ids", "packed"))
        n = len(receivers)
        if (normals.shape != (n, 3) or pieces.shape != (n,) or pieces.dtype.kind != "i"
                or np.any(pieces < 1) or weights.shape != (pieces.sum(),)
                or azimuths.shape != weights.shape or counts.shape != weights.shape
                or counts.dtype.kind != "i" or np.any(counts < 0) or np.any(counts > lobes.MAX_CASTERS)
                or ids.shape != (counts.sum(),) or packed.shape != (len(ids), 5)
                or packed.dtype != np.int16):
            return None
        result = {}
        i = j = 0
        for (_, surface), normal, size in zip(receivers, normals, pieces):
            records = []
            for _ in range(size):
                end = j + counts[i]
                record = lobes.LobeRecord(azimuths[i], ids[j:end], packed[j:end])
                records.append((weights[i], record))
                i += 1
                j = end
            result[surface] = (normal, records)
        return result
    except (OSError, EOFError, TypeError, ValueError, KeyError, BadZipFile):
        return None
