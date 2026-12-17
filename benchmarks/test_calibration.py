"""Offline checks for the hourly calibration benchmark."""
import numpy as np
import pandas as pd
import pytest

pytest.importorskip("numba")
from calibration import calibrate, fetch, flexlab, predict, simulate


@pytest.mark.parametrize("model", ["1C", "2C"])
def test_compiled_loads_match_timestep(model, monkeypatch):
    from eureca.building import thermal_zone

    # Other test modules load a quarter-hour grid during collection. Match
    # the fixed hourly network used by calibration.simulate in both solvers.
    monkeypatch.setattr(thermal_zone.CONFIG, "time_step", 3600)
    zone = flexlab()
    zone.reset_init_values(T=20.)
    outdoor = np.array([20., -10., 35., 15., 30.])
    gains = (np.array([0., 0., 8000., 150., 300.]), np.arange(5.)*20, np.arange(5.)*10)
    low, high = np.full(5, 20.), np.full(5, 27.)
    power = simulate(zone, model, outdoor, outdoor, 20., gains, low, high)
    assert power[1] > 0 and power[2] < 0
    for i, t in enumerate(outdoor):
        def solve(mode, target):
            q = tuple(g[i] for g in gains)
            if model == "1C":
                return zone.sensible_balance_1C(mode, [0., 20.], t, 26., q,
                                                sigma=(0., 1.), T_set=target)
            return zone.sensible_balance_2C(mode, [0., 20.], t, t, 26., q,
                                            sigma=(0., 0., 1.), T_set=target)

        air, load = (1, 0) if model == "1C" else (3, 4)
        result = solve("phiset", 0.)
        if result[air] < low[i] or result[air] > high[i]:
            result = solve("Tset", np.clip(result[air], low[i], high[i]))
        zone.Ta0 = result[air]
        zone.Tm0 = [result[-1] if model == "1C" else result[0], result[-1]]
        assert power[i] == pytest.approx(result[load], abs=1e-7)


@pytest.mark.parametrize("model", ["1C", "2C"])
def test_fit_recovers_parameters_and_ignores_excluded_targets(model):
    data = pd.DataFrame(index=pd.date_range("2021-06-22", periods=120, freq="h"))
    t = np.arange(len(data))
    for name in ["SouthWall", "EastWall", "TemporaryNorthWall", "WestWall",
                 "DropCeiling", "Floor", "outdoor"]:
        data[name] = 18. + 5*np.sin(t/4)
    data["air"] = 20. + np.cos(t/5)
    data["vent"] = -30.
    data["internal"] = 400. + 800.*(t % 8 < 3)
    data["coverage"] = 60
    data.iloc[18, data.columns.get_loc("coverage")] = 44
    data["cooling"] = predict(flexlab(), model, data, [1.25, .65])
    data.loc[data.index[72:], "cooling"] += 500.
    data.loc[data.index[18], "cooling"] += 1e5
    result, _ = calibrate(data, model)
    assert result["train"]["fit"]["hours"] == 59
    assert result["capacity_multiplier"] == pytest.approx(1.25)
    assert result["convective_fraction"] == pytest.approx(.65)
    assert result["holdout"]["fit"]["rmse_W"] == pytest.approx(500.)


def test_corrupt_cache(tmp_path):
    (tmp_path / "denver.epw").write_bytes(b"wrong station")
    with pytest.raises(ValueError, match="Checksum mismatch"):
        fetch(tmp_path, "denver.epw")


def test_tabulated_window_components_and_independent_optics():
    from heating_bias import WindowSolar

    inputs = {"AOI": np.array([0., 45., 90.])}
    base = WindowSolar()
    original, diffuse = base.glazing(inputs, base.original)
    beam_only, unchanged = WindowSolar(beam=True).glazing(inputs, base.original)
    np.testing.assert_allclose(beam_only, [.769, .733, 0.])
    assert unchanged == diffuse
    unchanged, diffuse_only = WindowSolar(diffuse=True).glazing(inputs, base.original)
    np.testing.assert_array_equal(unchanged, original)
    assert diffuse_only == pytest.approx(.670)
    for solar in (base, WindowSolar(beam=True, diffuse=True)):
        total, d = solar.glazing(inputs, base.original)
        rad, dr = solar.glazing(inputs, base.original, "_rad")
        conv, dc = solar.glazing(inputs, base.original, "_conv")
        np.testing.assert_allclose(rad + conv, total, atol=1e-12)
        assert dr + dc == pytest.approx(d)


def test_heating_attribution_shares_interactions():
    from heating_bias import attribution

    # A two-unit solar effect plus a six-unit glazing/floor interaction.
    result = attribution([10., 8., 10., 8., 10., 8., 4., 2.])
    assert result == pytest.approx({"solar": 2., "glazing": 3., "floor": 3.})


@pytest.mark.parametrize("model", ["1C", "2C"])
def test_free_float_ignores_thermostat(model):
    zone = flexlab()
    zone.reset_init_values(T=20.)
    outdoor = np.full(12, 20.)
    zeros = np.zeros(12)
    args = (zone, model, outdoor, outdoor, 20.)
    limits = (outdoor + 4, outdoor + 5)
    air = simulate(*args, (zeros, zeros, zeros), *limits, free_float=True)
    np.testing.assert_allclose(air, outdoor, atol=1e-8)
    warmed = simulate(*args, (zeros + 100., zeros, zeros), *limits, free_float=True)
    assert 20. < warmed[0] < warmed[-1] < 24.


@pytest.mark.parametrize("model", ["1C", "2C"])
def test_interior_solar_budget(model):
    from types import SimpleNamespace
    from solar_distribution import interior_solar

    south = SimpleNamespace(_area=21.6, _glazed_area=12., window=SimpleNamespace(_frame_factor=0.))
    zone = SimpleNamespace(_surface_list=[south], Araum_tot=171.6, Aaw_tot=123.6,
                           Htr_w=32.4, Atot=171.6)
    weather = SimpleNamespace(hourly_data_irradiances={0: {90: {}}})
    solar = SimpleNamespace(transmitted=lambda *args: (np.array([0., 100.]), np.ones(2)))
    light = np.array([0., 1200.])
    loss = zone.Htr_w / (9.1 * zone.Atot) if model == "1C" else 0.
    share = .5 if model == "1C" else 48 / 150
    forcing = (80., 30. + (1 - share - loss)*light, 90. + share*light)
    air, surface, mass = interior_solar(zone, model, weather, solar, forcing)
    assert air == 80.
    np.testing.assert_allclose(surface + mass, 120. + .965*light)
    np.testing.assert_allclose(mass, 90. + (.5 if model == "1C" else .642)*light)


@pytest.mark.parametrize("case", [600, 900])
@pytest.mark.parametrize("film", [0., 1/6.7])
@pytest.mark.parametrize("back", [0., 1/25.])
def test_floor_daily_storage_against_finite_volumes(case, film, back):
    """Solve a unit daily sinusoid with a separate cell-centred conduction model."""
    from scipy.linalg import solve_banded
    from floor_storage import daily_capacity, floor_finish

    finish = floor_finish(case)
    depth, conductivity, cp, rho = finish
    cells = 256
    dx = depth / cells
    g = conductivity / dx
    front = 1 / (film + .5/g)
    rear = back / (1 + .5*back/g)
    capacity = dx*cp*rho
    matrix = np.zeros((3, cells), dtype=complex)
    matrix[0, 1:] = matrix[2, :-1] = -g
    matrix[1] = 2*g + 2j*np.pi*capacity/86400
    matrix[1, 0] += front - g
    matrix[1, -1] += rear - g
    rhs = np.zeros(cells)
    rhs[0] = front
    temperatures = solve_banded((1, 1), matrix, rhs)
    stored = abs(capacity * temperatures.sum())
    assert daily_capacity(finish, film=film, back=back) == pytest.approx(stored, rel=1e-5)


@pytest.mark.parametrize("case", [600, 900])
def test_mirrored_finish_matches_insulated_back_with_air_film(case):
    from floor_storage import capacities

    values = capacities(case)
    assert values["mirror"] == pytest.approx(values["adiabatic_air"], rel=1e-10)
    assert 0 < values["insulated_air"] < values["insulated_surface"] < values["physical_limit"]
