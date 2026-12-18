"""Benchmark-only thermal surfaces for six Italian TABULA reference buildings.

See docs/tabula-reproduction.md for source versions, units and approximations.
"""
import copy
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Reference:
    floors: int
    units: int
    gross_volume: float
    windows: tuple  # East, South, West, North (m2)
    window_u: float
    g: float
    walls: tuple  # (net area, U, equivalent core thickness, density)
    top: tuple  # area and U of roof or ceiling under attic
    bottom: tuple  # (area, U, boundary factor, extra R) per floor segment


# Last wall in each multifamily building faces unconditioned space.
REF = {
    "SFH01": Reference(2, 1, 533.3, (5.21, 6.95, 5.21, 0), 5.7, .85,
                       ((224.89, 1.61, .40, 2100),), (89, 1.80), ((77.3, 2, .5, 0),)),
    "SFH03": Reference(2, 1, 455, (4.36, 5.81, 4.36, 0), 4.9, .85,
                       ((212, 1.48, .38, 1700),), (76, 1.80), ((65.9, 2, .5, 0),)),
    "MFH04": Reference(3, 12, 3076, (71.1, 0, 78.5, 0), 4.9, .85,
                       ((586.1, 1.48, .38, 1700), (192.6, 1.70, .25, 1700)),
                       (320.4, 1.65), ((320.4, 1.30, .5, .3),)),
    "AB05": Reference(8, 40, 9438, (105.04, 57.08, 124.64, 33.92), 4.9, .85,
                      ((2239, 1.10, .40, 800), (1033, 1.13, .40, 800)),
                      (358.2, 1.65), ((299.2, 1.56, 1, 0), (59, 1.30, .5, .3))),
    "AB06": Reference(6, 48, 12685, (163.5, 4.5, 185.9, 8.9), 3.7, .75,
                      ((2119.2, .76, .40, 800), (863.5, .76, .18, 2200)),
                      (687.5, .97), ((687.5, .98, .5, .3),)),
    "AB07": Reference(6, 36, 9912.1, (263.88, 0, 233.64, 0), 3.4, .75,
                      ((440.44, .60, .30, 2200), (1328.48, .59, .40, 800),
                       (760, .59, .19, 2200)), (679.15, .69), ((544.57, .77, .5, .3),)),
}


def assembly(name, kind, u, thickness, density, shaded=False):
    """Match effective U in the actual solver, including its ground adjustment."""
    from eureca.building.physics.construction import Construction
    from eureca.building.physics.material import Material

    films = (1 / Construction.tot_heat_trans_coef.loc[kind]).sum()
    core_r = (.7 if kind == "GroundFloor" else 1) / u - films - .015 / .7
    core = Material(name, thick=thickness, cond=thickness / core_r, dens=density,
                    spec_heat=1500 if density < 600 else 900,
                    thermal_absorptance=0 if shaded else .6)
    finish = Material("Internal finish", thick=.015, cond=.7, dens=1300, spec_heat=1000)
    result = Construction(name, [core, finish], kind)
    assert np.isclose(result._u_value, u)
    return result


def apply_reference(zone, code, model, stage, diagnostic=None):
    """Replace the proxy's thermal areas after extrusion and before load calculation."""
    from eureca.building.physics.window import SimpleWindow

    ref = REF[code]
    house = ref.units == 1
    fabric = stage != "geometry"
    bridge = 0
    if stage in ("bridges", "full", "national_season", "buffered"):
        bridge = .05 if code == "SFH01" else .1
    if stage in ("full", "national_season", "no_bridges", "buffered"):
        zone.number_of_units = ref.units
    # The source reports gross volume. Air exchange acts on room air only.
    zone._volume = zone._net_floor_area * 2.7
    walls = [s for s in zone._surface_list if s.surface_type == "ExtWall"]
    roof, = [s for s in zone._surface_list if s.surface_type == "Roof"]
    floor, = [s for s in zone._surface_list if s.surface_type == "GroundFloor"]
    surfaces = [s for s in zone._surface_list if s.surface_type.startswith("Int")]
    window = SimpleWindow(code, ref.window_u, ref.g, frame_factor=.2,
                          shading_coef_int=1., shading_coef_ext=.8)
    if diagnostic:
        from tabula_diagnostics import window_case
        window_case(window, ref.g, diagnostic)
    boundary = diagnostic in ("boundary", "combined")
    buffered_surfaces = []
    by_direction = dict(zip((-90, 0, 90, 180), ref.windows))
    perimeter_area = sum(s._area for s in walls)
    assert len(walls) == 4

    def add(source, area, glass=0, construction=None):
        s = copy.copy(source)
        s.name = f"{source.name}-{len(surfaces)}"
        s._area = area + glass
        s._wwr = glass / s._area
        if fabric:
            s.window = window
            s.construction = construction
        surfaces.append(s)

    for j, (area, u, depth, density) in enumerate(ref.walls):
        sheltered = not house and j == len(ref.walls) - 1
        effective = 1 / (1 / u + (.3 if sheltered else 0)) + bridge
        if sheltered and (stage == "buffered" or boundary):
            # Alternative indoor-to-unheated temperature difference, not an extra R.
            effective = .5 * u + bridge
        wall = assembly(f"{code} wall {j+1}", "ExtWall", effective, depth, density, sheltered)
        for s in walls:
            azimuth = round(s._azimuth)
            glass = by_direction[180 if azimuth == -180 else azimuth] if j == 0 else 0
            add(s, area * s._area / perimeter_area, glass, wall)
            if sheltered:
                buffered_surfaces.append(surfaces[-1])
    if house:
        add(walls[0], 2.4, construction=assembly("Door", "ExtWall", 3 + bridge, .04, 550))
    top_area, top_u = ref.top
    top_u = 1 / (1 / top_u + (0 if house else .3)) + bridge
    if boundary and not house:
        top_u = ref.top[1] * (.7 if code == "AB07" else .9) + bridge
    add(roof, top_area, construction=assembly("Upper boundary", "Roof", top_u,
                                             .06 if house else .22, 500 if house else 1250, not house))
    if not house:
        buffered_surfaces.append(surfaces[-1])
    for area, u, factor, extra_r in ref.bottom:
        if boundary:
            extra_r = 0
        effective = factor / (1 / u + extra_r) + bridge
        add(floor, area, construction=assembly("Lower boundary", "GroundFloor", effective,
                                              .20, 2100 if house else 1250))
    zone._surface_list = surfaces
    (zone._ISO13790_params if model == "1C" else zone._VDI6007_params)()
    assert np.isclose(zone.ext_wall_glazed_area, sum(ref.windows))
    assert np.isclose(zone.ext_wall_opaque_area, sum(w[0] for w in ref.walls) + (2.4 if house else 0))
    if boundary or diagnostic == "sky":
        # After constructing the RC network, select the non-radiating outdoor
        # temperature path for opaque sheltered surfaces. Keep their U and mass.
        for s in buffered_surfaces:
            assert s._glazed_area == 0 and s.construction.ext_absorptance == 0
            s.surface_type = "GroundFloor"
    return dict(units=zone.number_of_units, volume=zone._volume, gross_volume=ref.gross_volume,
                windows=zone.ext_wall_glazed_area, walls=zone.ext_wall_opaque_area,
                top=zone.ext_roof_area, bottom=sum(f[0] for f in ref.bottom),
                ua=sum(s._opaque_area * s.construction._u_value + s._glazed_area * s.window.u_value
                       for s in surfaces if not s.surface_type.startswith("Int")))
