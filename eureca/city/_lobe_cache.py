"""Cache geometry fits and sun-dependent exposure separately as numeric arrays."""
import hashlib
from pathlib import Path
from zipfile import BadZipFile, ZipFile

import numpy as np

from eureca.city._cache_io import atomic_file
from eureca.city._progress import _progress
from eureca.building.geometry import directional_lobes as lobes
from eureca.building.geometry.surface import store_sunlit, sunlit_samples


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
    with atomic_file(path) as stream:
        np.savez(stream, key=path.stem, normals=normals, pieces=pieces, weights=weights,
                 azimuths=azimuths, counts=counts, ids=np.concatenate(ids),
                 packed=np.concatenate(packed))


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


def exposure_path(fit_path, azimuth, elevation):
    """Sun angles include calendar, location and timestep effects, in order."""
    digest = hashlib.sha256(repr((1, fit_path.stem, lobes.GAMMA)).encode())
    for angles in (azimuth, elevation):
        digest.update(repr((angles.shape, angles.dtype.str)).encode())
        digest.update(angles.tobytes())
    return fit_path.with_name("exposure-" + digest.hexdigest() + ".npz")


_BLOCK = 128


def _blocks(receivers):
    surfaces = list(receivers)
    for start in range(0, len(surfaces), _BLOCK):
        yield str(start), surfaces[start:start + _BLOCK]


def save_exposure(path, receivers):
    """Store only non-unit samples. Limit temporary storage to 128 surfaces."""
    with atomic_file(path) as stream, ZipFile(stream, "w") as archive:
        archive.writestr("key", path.stem)
        for key, block in _blocks(receivers):
            samples = [sunlit_samples(s) for s in block]
            indices = np.concatenate([idx.astype(np.uint32, copy=False) + i * steps
                                      for i, (steps, idx, _) in enumerate(samples)])
            values = np.concatenate([v for _, _, v in samples])
            with archive.open(key + "-index.npy", "w") as entry:
                np.save(entry, indices, allow_pickle=False)
            with archive.open(key + "-values.npy", "w") as entry:
                np.save(entry, values, allow_pickle=False)


def load_exposure(path, receivers, steps):
    """Split sorted block coordinates without expanding a dense district."""
    try:
        with np.load(path, allow_pickle=False) as data:
            if data["key"] != path.stem.encode():
                return False
            for key, block in _progress(_blocks(receivers), "Lobe shading: loading exposure blocks",
                                        total=(len(receivers) + _BLOCK - 1) // _BLOCK):
                indices, values = data[key + "-index"], data[key + "-values"]
                if (indices.dtype != np.uint32 or indices.ndim != 1
                        or values.dtype != np.float64 or values.shape != indices.shape
                        or np.any(indices >= len(block) * steps)):
                    return False
                if np.any(indices[1:] <= indices[:-1]):
                    return False
                bounds = np.searchsorted(indices, np.arange(len(block) + 1) * steps)
                for i, surface in enumerate(block):
                    part = slice(bounds[i], bounds[i + 1])
                    store_sunlit(surface, steps, indices[part] - i * steps, values[part])
        return True
    except (OSError, EOFError, TypeError, ValueError, KeyError, BadZipFile):
        return False
