"""Direct-beam model from 'A compact directional-lobe representation for repeated urban shading queries'.

Calibration and quantisation follow Voxel_Shading_for_UBEM, commit bda9e73.
Geometry uses metres in east/north/up coordinates. Angles here are degrees
clockwise from north. The result of a lobe query is the shaded area fraction.
"""
from dataclasses import dataclass

import numpy as np
import shapely
from scipy.optimize import least_squares
from shapely.geometry import Polygon
from shapely.ops import triangulate

try:
    from numba import config as _numba_config
    if _numba_config.DISABLE_JIT:
        _kernels = None
    else:
        from . import _lobe_kernels as _kernels
except ImportError:
    _kernels = None

RADIUS_M = 250.0
MAX_CASTERS = 160
GAMMA = 0.6
PLANE_EPS = 1e-9
_SCALE = np.array([10., 10., 10., 10., 1000.])


def _signed_angle(angle):
    return (angle + 180.0) % 360.0 - 180.0


def _angles(vectors):
    x, y, z = np.asarray(vectors).T
    azimuth = np.where(np.hypot(x, y) < 1e-10, 0., np.degrees(np.arctan2(x, y)) % 360.)
    return azimuth, np.degrees(np.arctan2(z, np.hypot(x, y)))


def sun_directions(azimuth, elevation):
    az, el = np.radians(azimuth), np.radians(elevation)
    return np.column_stack((np.cos(el)*np.sin(az), np.cos(el)*np.cos(az), np.sin(el)))


def _plane_basis(normal):
    n = np.asarray(normal) / np.linalg.norm(normal)
    axis = [0., 0., 1.] if abs(n[2]) < 0.9 else [1., 0., 0.]
    u = np.cross(axis, n)
    u /= np.linalg.norm(u)
    return np.column_stack((u, np.cross(n, u), n))


@dataclass(eq=False)
class Face:
    vertices: np.ndarray
    normal: np.ndarray
    center: np.ndarray
    area: float


def surface_faces(surface):
    """Partition a wall or roof into convex, positive-area receiver/caster faces."""
    vertices = np.asarray(surface._vertices, dtype=float)
    origin = vertices.mean(axis=0)
    basis = _plane_basis(surface._normal)
    rings = [(np.asarray(ring) - origin) @ basis
             for ring in (vertices, *getattr(surface, "_shading_holes", ()))]
    if any(np.max(np.abs(ring[:, 2])) > 0.02 for ring in rings):
        raise ValueError(f"Nonplanar lobe shading surface: {surface.name}")
    polygon = Polygon(rings[0][:, :2], [ring[:, :2] for ring in rings[1:]])
    if not polygon.is_valid or polygon.area <= PLANE_EPS:
        raise ValueError(f"Invalid lobe shading polygon: {surface.name}")
    if not polygon.interiors and polygon.convex_hull.area - polygon.area < 1e-8:
        return [Face(vertices, basis[:, 2], origin, polygon.area)]

    # Each Delaunay triangle has no interior ring vertex. Intersecting it with
    # the footprint preserves courtyards and cuts concavities at the boundary.
    faces = []
    for triangle in triangulate(polygon):
        clipped = triangle.intersection(polygon)
        for part in getattr(clipped, "geoms", (clipped,)):
            if part.geom_type != "Polygon" or part.area <= PLANE_EPS:
                continue
            if part.interiors or part.convex_hull.area - part.area > 1e-8:
                raise ValueError(f"Nonconvex lobe shading piece: {surface.name}")
            xy = np.asarray(part.exterior.coords)[:-1]
            xyz = origin + xy @ basis[:, :2].T
            faces.append(Face(xyz, basis[:, 2], xyz.mean(axis=0), part.area))
    if not np.isclose(sum(face.area for face in faces), polygon.area, rtol=1e-8, atol=1e-8):
        raise ValueError(f"Lobe shading partition lost area: {surface.name}")
    return faces


def _sunward_vertices(vertices):
    """Clip the polygon to the front half-space, retaining crossing edges."""
    clipped = []
    a = vertices[-1]
    for b in vertices:
        if (a[2] >= PLANE_EPS) != (b[2] >= PLANE_EPS):
            clipped.append(a + (PLANE_EPS-a[2])/(b[2]-a[2]) * (b-a))
        if b[2] >= PLANE_EPS:
            clipped.append(b)
        a = b
    return np.asarray(clipped)


class ReceiverPlane:
    def __init__(self, face):
        self.face = face
        self.basis = _plane_basis(face.normal)
        xy = (face.vertices-face.center) @ self.basis[:, :2]
        self.xy = xy
        self.polygon = Polygon(xy)

    def caster_fractions(self, caster, directions):
        """Project one clipped caster for all front-facing training directions."""
        vertices = _sunward_vertices((caster.vertices-self.face.center) @ self.basis)
        local_sun = directions @ self.basis
        front = local_sun[:, 2] > PLANE_EPS
        result = np.zeros(len(directions))
        if len(vertices) >= 3 and front.any():
            if _kernels is not None:
                return _kernels.project(self.xy, vertices, local_sun, self.polygon.area, PLANE_EPS)
            slopes = local_sun[front, :2] / local_sun[front, 2, None]
            xy = vertices[:, :2] - slopes[:, None, :] * vertices[:, 2, None]
            projected = shapely.polygons(xy)
            result[front] = np.clip(shapely.area(shapely.intersection(projected, self.polygon))
                                    / self.polygon.area, 0., 1.)
        return result


def _biweight(azimuth, elevation, params):
    az, el, width_az, width_el, amplitude = params.T
    radius2 = (_signed_angle(azimuth-az)/np.maximum(.05, width_az))**2
    radius2 += ((elevation-el)/np.maximum(.05, width_el))**2
    return amplitude * np.maximum(0., 1.-radius2)**2


def _fit_pair(plane, caster, global_az, global_el):
    """Fit one biweight to projected area on the local 5×5 grid and receiver-wide grid."""
    face = plane.face
    az0, el0 = _angles(caster.center-face.center)
    if (np.max((caster.vertices-face.center) @ face.normal) <= PLANE_EPS or
            caster.vertices[:, 2].max() <= face.vertices[:, 2].min() + PLANE_EPS):
        return [az0, np.clip(el0, 2., 88.), 1., 1., 0.], 0., 0.
    delta = (caster.vertices[None, :, :] - face.vertices[:, None, :]).reshape(-1, 3)
    az, el = _angles(delta[np.linalg.norm(delta, axis=1) > 1e-10])
    da = _signed_angle(az-az0)
    left, right = max(-90., da.min()), min(90., da.max())
    low, high = max(2., el.min()), min(88., el.max())
    if right-left < .75:
        mid = (right+left)/2
        left, right = mid-.375, mid+.375
    if high-low < .75:
        mid = (high+low)/2
        low, high = max(2., mid-.375), min(88., mid+.375)
    span_az, span_el = max(.75, right-left), max(.75, high-low)
    pad_az, pad_el = max(.25, .15*span_az), max(.25, .15*span_el)
    a, e = np.meshgrid((az0+np.linspace(left-pad_az, right+pad_az, 5)) % 360.,
                       np.linspace(max(2., low-pad_el), min(88., high+pad_el), 5))
    az, el = np.r_[a.ravel(), global_az], np.r_[e.ravel(), global_el]
    values = plane.caster_fractions(caster, sun_directions(az, el))
    # Rank by the peak on both grids and the shadow mass on the common grid.
    peak, mass = values.max(), values[25:].sum()
    if peak <= 1e-8:
        return [az0, el0, max(.5, span_az/2), max(.5, span_el/2), 0.], peak, mass
    angles = np.radians(az)
    mean_az = np.degrees(np.arctan2(np.sum(values*np.sin(angles)), np.sum(values*np.cos(angles)))) % 360.
    mean_el = np.sum(values*el)/values.sum()
    active = values > max(1e-8, .02*peak)
    width_az = max(.75*span_az, 1.55*np.max(np.abs(_signed_angle(az[active]-mean_az))))
    width_el = max(.75*span_el, 1.55*np.max(np.abs(el[active]-mean_el)))
    lo = np.array([az0-180., 2., .20, .20, 0.])
    hi = np.array([az0+180., 88., 180., 90., 1.])
    start = [az0+_signed_angle(mean_az-az0), mean_el, max(.5, width_az), max(.5, width_el), peak]
    initial = np.clip(start, lo+1e-8, hi-1e-8)

    if _kernels is not None:
        return _kernels.fit(az, el, values, initial, lo, hi), peak, mass

    def residual(params):
        return (1.+4.*values)*(_biweight(az, el, params)-values)

    fitted = least_squares(residual, initial, bounds=(lo, hi), max_nfev=120).x
    return fitted, peak, mass


@dataclass
class LobeRecord:
    """Caster IDs and packed angle, angular widths and amplitude for each lobe."""

    normal_azimuth: np.float32
    caster_ids: np.ndarray
    packed: np.ndarray

    def shaded_fraction(self, azimuth, elevation):
        """Query the quantised article record at north-clockwise sun positions."""
        azimuth = np.asarray(azimuth, dtype=float)
        elevation = np.asarray(elevation, dtype=float)
        if azimuth.ndim != 1 or azimuth.shape != elevation.shape:
            raise ValueError("Sun angles must be matching one-dimensional arrays")
        params = self.packed[self.packed[:, 4] > 0].astype(float) / _SCALE
        params[:, 0] = (params[:, 0] + float(self.normal_azimuth)) % 360.
        result = np.zeros(len(azimuth))
        if not len(params):
            return result
        if _kernels is not None:
            return _kernels.query(azimuth, elevation, params, GAMMA)
        for start in range(0, len(result), 512):
            chunk = slice(start, start+512)
            marginal = _biweight(azimuth[chunk, None], elevation[chunk, None], params)
            # Bound the overlapping area between the largest shadow and their sum.
            union = -np.expm1(GAMMA * np.log1p(-np.clip(marginal, 0., 1.-1e-12)).sum(axis=1))
            result[chunk] = np.clip(union, marginal.max(axis=1), np.minimum(1., marginal.sum(axis=1)))
        return result


def fit_record(receiver, candidates):
    """Fit all in-radius candidates before ranking by peak, mass, score and ID."""
    plane = ReceiverPlane(receiver)
    az, el = np.meshgrid(np.arange(11.25, 360., 22.5), [7., 17., 27., 38., 52., 67., 82.])
    az, el = az.ravel(), el.ravel()
    front = sun_directions(az, el) @ receiver.normal > .02
    fits = []
    for sid, caster in candidates:
        delta = caster.center-receiver.center
        if np.hypot(*delta[:2]) <= RADIUS_M:
            params, peak, mass = _fit_pair(plane, caster, az[front], el[front])
            score = caster.area/max(1e-10, float(np.sum(delta**2)))
            fits.append(((-peak, -mass, -score, sid), params))
    fits.sort(key=lambda item: item[0])
    selected = fits[:MAX_CASTERS]
    ids = np.array([key[3] for key, _ in selected], dtype=np.int64)
    params = np.array([row for _, row in selected], dtype=float).reshape(-1, 5)
    return _pack(receiver, ids, params)


def _pack(receiver, ids, params):
    normal_az, _ = _angles(receiver.normal)
    params[:, 0] = _signed_angle(params[:, 0]-normal_az)
    packed = np.rint(np.clip(params, [-180.,-90.,0.,0.,0.], [180.,90.,180.,90.,1.])*_SCALE)
    return LobeRecord(np.float32(normal_az), ids, packed.astype(np.int16))


class CasterBatch:
    """Shared contiguous geometry for independent compiled receiver fits."""

    def __init__(self, faces):
        self.vertices = np.concatenate([f.vertices for f in faces])
        self.offsets = np.cumsum([0]+[len(f.vertices) for f in faces])
        self.centers = np.array([f.center for f in faces])
        self.areas = np.array([f.area for f in faces])
        a, e = np.meshgrid(np.arange(11.25, 360., 22.5), [7., 17., 27., 38., 52., 67., 82.])
        self.az, self.el = a.ravel(), e.ravel()
        self.directions = sun_directions(self.az, self.el)

    def record(self, job):
        receiver, ids = job
        ids = np.asarray(ids, dtype=np.int64)
        if not len(ids):
            return _pack(receiver, ids, np.empty((0, 5)))
        basis = _plane_basis(receiver.normal)
        xy = (receiver.vertices-receiver.center) @ basis[:, :2]
        front = self.directions @ receiver.normal > .02
        fits = _kernels.fit_batch(receiver.vertices, receiver.center, basis, xy, receiver.area,
                                  self.vertices, self.offsets, self.centers, ids,
                                  self.az[front], self.el[front], PLANE_EPS)
        delta = self.centers[ids]-receiver.center
        score = self.areas[ids]/np.maximum(1e-10, (delta*delta).sum(axis=1))
        order = np.lexsort((ids, -score, -fits[:, 6], -fits[:, 5]))[:MAX_CASTERS]
        return _pack(receiver, ids[order], fits[order, :5])
