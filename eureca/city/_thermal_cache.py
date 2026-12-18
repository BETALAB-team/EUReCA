"""Numeric cache for envelope-dependent zone parameters, independent of operation."""
import hashlib
from pathlib import Path
from struct import Struct
from zipfile import BadZipFile

import numpy as np

from eureca.city._cache_io import atomic_file
from eureca.city._progress import _progress


_COMMON = ("Htr_w", "Htr_op", "UA_tot", "ext_wall_opaque_area", "ext_wall_glazed_area", "ext_roof_area")
_FIELDS = {
    "1C": _COMMON + ("Htr_is", "Htr_ms", "Htr_em", "Cm", "DenAm", "Atot", "htr_ms", "h_is", "Am"),
    "2C": _COMMON + ("Araum_tot", "Aaw_tot", "Araum_opaque", "Aaw_opaque", "R1AW", "C1AW", "R1IW",
                     "C1IW", "RgesAW", "RrestAW", "RalphaStarIL", "RalphaStarAW", "RalphaStarIW"),
}


def _key(zones, model):
    # Hash actual post-overlap areas and material properties in calculation order.
    # Bump the version if the thermal equations or stored fields change.
    digest = hashlib.sha256(repr((2, model, _FIELDS[model])).encode())
    assemblies = {}
    areas = Struct("<ddd")
    for zone in zones:
        digest.update(len(zone._surface_list).to_bytes(8, "little"))
        for face in zone._surface_list:
            c = face.construction
            window = getattr(face, "window", None)
            assembly = (type(face).__name__, face.surface_type, id(c), id(window))
            if assembly not in assemblies:
                glass = (getattr(window, "_u_value", None), getattr(window, "Rl_w", None),
                         getattr(window, "Ri_w", None))
                if model == "1C":
                    properties = (c.construction_type, c._u_value, c.k_int, c.k_est)
                else:
                    properties = (c._u_value, c._conv_heat_trans_coef_int, c.rad_heat_trans_coef,
                                  tuple(c.thermal_resistances), tuple(c.omega_bt))
                # Object identities deduplicate this traversal only. The persistent
                # key contains physical properties and no process-specific IDs.
                material = hashlib.sha256(repr((assembly[:2], properties, glass)).encode())
                if model == "2C":
                    material.update(c._A1n_t2.tobytes())
                    material.update(c._A1n_t7.tobytes())
                assemblies[assembly] = material.digest()
            digest.update(assemblies[assembly])
            digest.update(areas.pack(face._area, face._opaque_area, face._glazed_area))
    return digest.hexdigest()


def prepare(buildings, model, directory):
    """Populate only scalar envelope coefficients. Never restore zone state."""
    zones = [zone for building in buildings.values() for zone in building._thermal_zones_list]
    fields = _FIELDS[model]
    if directory is not None and zones:
        key = _key(zones, model)
        path = Path(directory) / f"thermal-{model}-{key}.npz"
        try:
            with np.load(path, allow_pickle=False) as data:
                values = data["values"]
                if (data["key"].item() == key and values.dtype == np.float64
                        and values.shape == (len(zones), len(fields)) and np.isfinite(values).all()):
                    for zone, row in zip(_progress(zones, "Cached thermal parameters"), values):
                        vars(zone).update(zip(fields, row))
                    return True
        except (OSError, EOFError, ValueError, TypeError, KeyError, BadZipFile):
            pass

    for building in _progress(buildings.values(), "Thermal parameters"):
        for zone in building._thermal_zones_list:
            if model == "1C":
                zone._ISO13790_params()
            else:
                zone._VDI6007_params()
    if directory is not None and zones:
        values = np.array([[getattr(z, field) for field in fields] for z in zones], dtype=float)
        with atomic_file(path) as stream:
            np.savez(stream, key=key, values=values)
    return False
