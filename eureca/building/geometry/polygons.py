"""
Internal module with auxiliary functions for polygon geometry calculations.

Includes:
- Normal vector estimation
- Polygon area and centroid
- Coplanarity checks
"""

__author__ = "Enrico Prataviera"
__credits__ = ["Enrico Prataviera"]
__license__ = "MIT"
__version__ = "0.1"
__maintainer__ = "Enrico Prataviera"

import logging

import numpy as np


def normal_versor(a, b, c):
    """Return the unit normal of the plane through three points.

    Parameters
    ----------
    a, b, c : list or tuple
        Three vertices in winding order, with three coordinates each.

    Returns
    -------
    tuple
        Three components of the unit normal.

    Raises
    ------
    TypeError
        If a vertex has the wrong type or number of coordinates.
    ValueError
        If a coordinate cannot be converted to float.
    """

    for point in (a, b, c):
        if not isinstance(point, (list, tuple)):
            raise TypeError(
                f"ERROR normal_versor function, an input is not a list: input {point}"
            )
        if len(point) != 3:
            raise TypeError(
                f"ERROR normal_versor function, a vertex is not a list of 3 components: input {point}"
            )
        try:
            point = list(point)
            point[0] = float(point[0])
            point[1] = float(point[1])
            point[2] = float(point[2])
        except ValueError:
            raise ValueError(
                f"ERROR normal_versor function, a coordinate is not a float: input {point}"
            )

    # Each determinant gives one component of the plane normal.
    x = np.linalg.det([[1, a[1], a[2]], [1, b[1], b[2]], [1, c[1], c[2]]])
    y = np.linalg.det([[a[0], 1, a[2]], [b[0], 1, b[2]], [c[0], 1, c[2]]])
    z = np.linalg.det([[a[0], a[1], 1], [b[0], b[1], 1], [c[0], c[1], 1]])
    magnitude = (x ** 2 + y ** 2 + z ** 2) ** 0.5
    return (x / magnitude, y / magnitude, z / magnitude)


def normal_versor_2(vert_list):
    """Return the unit normal from the polygon's oriented edges.

    Parameters
    ----------
    vert_list : tuple
        Vertex tuples with three coordinates each.

    Returns
    -------
    numpy.ndarray
        Three components of the unit normal.

    Raises
    ------
    TypeError
        If the polygon or a vertex is not a tuple, or a vertex has the
        wrong number of coordinates.
    ValueError
        If a coordinate cannot be converted to float.
    """

    if not isinstance(vert_list, tuple):
        raise TypeError(
            f"ERROR normal_versor_2 function, the input is not a tuple: input {vert_list}"
        )
    for vertex in vert_list:
        if not isinstance(vertex, tuple):
            raise TypeError(
                f"ERROR normalAlternative function, an input is not a tuple: input {vertex}"
            )
        if len(vertex) != 3:
            raise TypeError(
                f"ERROR normalAlternative function, a vertex is not a tuple of 3 components: input {vertex}"
            )
        try:
            float(vertex[0])
            float(vertex[1])
            float(vertex[2])
        except ValueError:
            raise ValueError(
                f"ERROR normalAlternative function, a coordinate is not a float: input {vertex}"
            )

    polygon_centroid = centroid(vert_list)
    normal_sum = np.array([0.0, 0, 0])
    for index in range(len(vert_list)):
        previous_offset = np.array(vert_list[index - 1]) - polygon_centroid
        current_offset = np.array(vert_list[index]) - polygon_centroid
        normal_sum += np.cross(previous_offset, current_offset)
    return normal_sum / np.linalg.norm(normal_sum)


def polygon_area(poly):
    """Return the area of a polygon in square metres.

    Parameters
    ----------
    poly : tuple
        Ordered vertices with three coordinates each.

    Returns
    -------
    float
        Area in square metres.

    Raises
    ------
    TypeError
        If the polygon is not a tuple or a vertex has the wrong type or
        number of coordinates.
    ValueError
        If a coordinate cannot be converted to float.
    """

    if not isinstance(poly, tuple):
        raise TypeError(
            f"ERROR polygon_area function, the input is not a list: input {poly}"
        )
    for vertex in poly:
        if not isinstance(vertex, (list, tuple)):
            raise TypeError(
                f"ERROR polygon_area function, an input is not a list: input {vertex}"
            )
        if len(vertex) != 3:
            raise TypeError(
                f"ERROR polygon_area function, a vertex is not a list of 3 components: input {vertex}"
            )
        try:
            vertex = list(vertex)
            vertex[0] = float(vertex[0])
            vertex[1] = float(vertex[1])
            vertex[2] = float(vertex[2])
        except ValueError:
            raise ValueError(
                f"ERROR unit_normal function, a coordinate is not a float: input {vertex}"
            )

    if len(poly) < 3:
        logging.error("WARNING number of vertices lower than 3, the area will be zero")
        return 0
    cross_product_sum = [0, 0, 0]
    vertex_count = len(poly)
    for index in range(vertex_count):
        vertex = poly[index]
        next_vertex = poly[(index + 1) % vertex_count]
        cross_product = np.cross(vertex, next_vertex)
        cross_product_sum[0] += cross_product[0]
        cross_product_sum[1] += cross_product[1]
        cross_product_sum[2] += cross_product[2]

    plane_normal = normal_versor_2((poly[0], poly[1], poly[2]))
    signed_double_area = np.dot(cross_product_sum, plane_normal)
    return float(abs(signed_double_area / 2))


def check_complanarity(vert_list_tot, precision=1):
    """Check plane residuals for consecutive groups of four vertices.

    Parameters
    ----------
    vert_list_tot : sequence
        Ordered vertices with three coordinates each.
    precision : float
        Exclusive tolerance for the absolute plane residual.

    Returns
    -------
    bool
        Whether every consecutive group passes the tolerance check.

    Raises
    ------
    ValueError
        If the tolerance cannot be converted to float.
    """

    try:
        precision = float(precision)
    except ValueError:
        raise ValueError(
            f"ERROR check_complanarity function, precision is not a float: precision {precision}"
        )
    are_coplanar = True
    for index in range(len(vert_list_tot) - 3):
        points = vert_list_tot[index:index + 4]
        origin, first, second, candidate = points[0], points[1], points[2], points[3]
        first_dx = first[0] - origin[0]
        first_dy = first[1] - origin[1]
        first_dz = first[2] - origin[2]
        second_dx = second[0] - origin[0]
        second_dy = second[1] - origin[1]
        second_dz = second[2] - origin[2]

        # The first three points define the plane a*x + b*y + c*z + d = 0.
        a = first_dy * second_dz - second_dy * first_dz
        b = second_dx * first_dz - first_dx * second_dz
        c = first_dx * second_dy - first_dy * second_dx
        d = -a * origin[0] - b * origin[1] - c * origin[2]
        plane_residual = a * candidate[0] + b * candidate[1] + c * candidate[2] + d
        if not (np.abs(plane_residual) < precision):
            are_coplanar = False
    return are_coplanar


def centroid(vert_list):
    """Return the arithmetic mean of the vertices.

    Parameters
    ----------
    vert_list : tuple
        Vertex tuples with three coordinates each.

    Returns
    -------
    numpy.ndarray
        Three coordinates of the vertex centroid.
    """

    if not isinstance(vert_list, tuple):
        raise TypeError(
            f"ERROR centroid function, the input is not a list: input {vert_list}"
        )
    for vertex in vert_list:
        if not isinstance(vertex, tuple):
            raise TypeError(
                f"ERROR centroid function, an input is not a list: input {vertex}"
            )
        if len(vertex) != 3:
            raise TypeError(
                f"ERROR centroid function, a vertex is not a list of 3 components: input {vertex}"
            )
        try:
            float(vertex[0])
            float(vertex[1])
            float(vertex[2])
        except ValueError:
            raise ValueError(
                f"ERROR centroid function, a coordinate is not a float: input {vertex}"
            )

    coordinate_sum = np.array([0.0, 0, 0], dtype=float)
    for vertex in vert_list:
        coordinate_sum += np.array(vertex)
    return coordinate_sum / len(vert_list)


def _project(x, proj_axis):
    """Project a vertex onto a coordinate plane by dropping one axis.

    https://stackoverflow.com/questions/39003450/transform-3d-polygon-to-2d-perform-clipping-and-transform-back-to-3d


    Parameters
    ----------
    x : sequence
        Three coordinates of the original point.
    proj_axis : int
        Index of the omitted coordinate (0 for x, 1 for y, 2 for z).

    Returns
    -------
    tuple
        Two coordinates of the projected point.

    """
    return tuple(coordinate for axis, coordinate in enumerate(x) if axis != proj_axis)


def _project_inv(x, proj_axis, a, v):
    """Recover a point in the wall plane from its projected coordinates.

    https://stackoverflow.com/questions/39003450/transform-3d-polygon-to-2d-perform-clipping-and-transform-back-to-3d


    Parameters
    ----------
    x : sequence
        Two coordinates of the projected point.
    proj_axis : int
        Index of the coordinate to recover (0 for x, 1 for y, 2 for z).
    a : float
        Constant in the wall plane equation v[0]*x + v[1]*y + v[2]*z = a.
    v : sequence
        Three components of the plane normal.

    Returns
    -------
    tuple
        Three coordinates of the point in the wall plane.

    """
    point = list(x)
    point[proj_axis:proj_axis] = [0.0]
    missing_coordinate = a
    for axis in range(3):
        missing_coordinate -= point[axis] * v[axis]
    missing_coordinate /= v[proj_axis]
    point[proj_axis] = missing_coordinate
    return tuple(point)
