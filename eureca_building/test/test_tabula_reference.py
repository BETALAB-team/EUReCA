"""Independent checks for the benchmark-only TABULA geometry and conductances."""
import pytest

from examples.district.tabula_it import REF, assembly


@pytest.mark.parametrize("code,compactness,windows", [
    ("SFH01", .77, 17.37), ("SFH03", .81, 14.53), ("MFH04", .51, 149.6),
    ("AB05", .46, 320.68), ("AB06", .37, 362.8), ("AB07", .43, 497.52),
])
def test_tabula_dimensions(code, compactness, windows):
    ref = REF[code]
    assert sum(ref.windows) == pytest.approx(windows)
    area = sum(w[0] for w in ref.walls) + ref.top[0] + sum(b[0] for b in ref.bottom)
    area += windows + (2.4 if ref.units == 1 else 0)
    assert area / ref.gross_volume == pytest.approx(compactness, abs=.0051)


@pytest.mark.parametrize("kind,u", [("ExtWall", 1.61), ("Roof", 1.8), ("GroundFloor", .5)])
def test_equivalent_construction(kind, u):
    element = assembly("test", kind, u, .20, 1250)
    assert element._u_value == pytest.approx(u)
    assert element.k_int > 0
    assert element.materials_list[-1].name == "Internal finish"
