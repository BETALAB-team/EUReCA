"""Verify the opt-in inverse cache through ThermalZone's sensible solvers."""

import numpy as np
import pytest

from eureca.building import thermal_zone


SOLVE_MODES = [("1C", "Tset"), ("1C", "phiset"), ("2C", "Tset"), ("2C", "phiset")]


def _zone():
    zone = thermal_zone.ThermalZone("cache zone", [], net_floor_area=40.0, volume=100.0)
    zone.Htr_is, zone.Htr_w, zone.Htr_ms, zone.Htr_em = 160.0, 23.0, 320.0, 17.0
    zone.Cm = 840_000.0
    zone.RrestAW, zone.R1AW, zone.R1IW = 0.13, 0.018, 0.019
    zone.RalphaStarAW, zone.RalphaStarIL, zone.RalphaStarIW = 0.015, 0.011, 0.014
    zone.C1AW, zone.C1IW = 720_000.0, 540_000.0
    zone.reset_init_values()
    return zone


def _solve(zone, model, flag, outdoor=8.0, airflow=(20.0, 35.0)):
    if model == "1C":
        return zone.sensible_balance_1C(
            flag, airflow, outdoor, 17.0, (100.0, 120.0, 140.0),
        )
    return zone.sensible_balance_2C(
        flag, airflow, outdoor, 7.0, 17.0, (100.0, 120.0, 140.0),
    )


@pytest.fixture
def inversions(monkeypatch):
    matrices = []
    invert = np.linalg.inv

    def tracked(matrix):
        matrices.append(matrix.copy())
        return invert(matrix)

    monkeypatch.setattr(np.linalg, "inv", tracked)
    return matrices


def test_cache_is_off_by_default(monkeypatch, inversions):
    def unexpected_key(*args):
        pytest.fail("The default solve should not build a cache key")

    monkeypatch.setattr(thermal_zone, "_matrix_key", unexpected_key)
    zone = _zone()
    first = _solve(zone, "1C", "Tset")
    np.testing.assert_array_equal(_solve(zone, "1C", "Tset"), first)
    assert len(inversions) == 2


@pytest.mark.parametrize(("model", "flag"), SOLVE_MODES)
def test_hits_rebuild_forcing_and_misses_evict_the_previous_inverse(model, flag, inversions):
    zone = _zone()
    zone.enable_sensible_inverse_cache()
    default = _zone()

    first = _solve(zone, model, flag)
    changed_forcing = _solve(zone, model, flag, outdoor=12.0)
    assert len(inversions) == 1
    assert first.tobytes() != changed_forcing.tobytes()
    assert changed_forcing.tobytes() == _solve(default, model, flag, outdoor=12.0).tobytes()

    coefficient = "Cm" if model == "1C" else "C1AW"
    original = getattr(zone, coefficient)
    setattr(zone, coefficient, original * 1.25)
    _solve(zone, model, flag)
    setattr(zone, coefficient, original)
    assert _solve(zone, model, flag).tobytes() == first.tobytes()
    assert len(inversions) == 4
    assert len(zone._sensible_inverse_cache) == 1


def test_cache_is_independent_for_each_zone_and_solve_mode(inversions):
    first_zone = _zone()
    second_zone = _zone()
    first_zone.enable_sensible_inverse_cache()
    second_zone.enable_sensible_inverse_cache()
    for zone in (first_zone, second_zone, first_zone, second_zone):
        for model, flag in SOLVE_MODES:
            _solve(zone, model, flag)

    assert len(inversions) == 8
    assert set(first_zone._sensible_inverse_cache) == set(SOLVE_MODES)
    assert set(second_zone._sensible_inverse_cache) == set(SOLVE_MODES)


@pytest.mark.parametrize("reset", ["reset_init_values", "reset_init_values_VDI"])
@pytest.mark.parametrize("temperature_only", [False, True], ids=["both", "temperature-only"])
def test_reset_discards_all_entries_but_keeps_opt_in(reset, temperature_only, inversions):
    zone = _zone()
    zone.enable_sensible_inverse_cache(temperature_only=temperature_only)
    for model, flag in SOLVE_MODES:
        _solve(zone, model, flag)

    getattr(zone, reset)()
    assert zone._sensible_inverse_cache == {}
    for model, flag in SOLVE_MODES:
        _solve(zone, model, flag)
        _solve(zone, model, flag)
    expected_modes = {mode for mode in SOLVE_MODES if not temperature_only or mode[1] == "Tset"}
    assert set(zone._sensible_inverse_cache) == expected_modes
    assert len(inversions) == (10 if temperature_only else 8)


@pytest.mark.parametrize("model", ["1C", "2C"])
def test_temperature_only_skips_load_keys_and_matches_uncached_results(model, monkeypatch, inversions):
    build_key = thermal_zone._matrix_key

    def temperature_key(model, flag, matrix):
        assert flag == "Tset"
        return build_key(model, flag, matrix)

    monkeypatch.setattr(thermal_zone, "_matrix_key", temperature_key)
    zone = _zone()
    zone.enable_sensible_inverse_cache(temperature_only=True)
    default = _zone()
    first_airflow = (20.0, 35.0)
    second_airflow = (28.0, 31.0)

    _solve(zone, model, "Tset", airflow=first_airflow)
    temperature = _solve(zone, model, "Tset", airflow=second_airflow)
    assert len(inversions) == 1
    assert temperature.tobytes() == _solve(default, model, "Tset", airflow=second_airflow).tobytes()

    first_load = _solve(zone, model, "phiset", airflow=second_airflow)
    second_load = _solve(zone, model, "phiset", airflow=second_airflow)
    assert len(inversions) == 4
    assert first_load.tobytes() == second_load.tobytes()
    assert second_load.tobytes() == _solve(default, model, "phiset", airflow=second_airflow).tobytes()
    assert set(zone._sensible_inverse_cache) == {(model, "Tset")}


def test_switching_cache_policy_discards_entries(inversions):
    zone = _zone()
    zone.enable_sensible_inverse_cache()
    _solve(zone, "1C", "Tset")
    _solve(zone, "1C", "phiset")

    zone.enable_sensible_inverse_cache(temperature_only=True)
    assert zone._sensible_inverse_cache == {}
    _solve(zone, "1C", "Tset")
    zone.enable_sensible_inverse_cache(temperature_only=True)
    _solve(zone, "1C", "Tset")
    assert len(inversions) == 3

    zone.enable_sensible_inverse_cache()
    assert zone._sensible_inverse_cache == {}
    _solve(zone, "1C", "phiset")
    _solve(zone, "1C", "phiset")
    assert len(inversions) == 4
    assert set(zone._sensible_inverse_cache) == {("1C", "phiset")}


def test_disabling_discards_entries_and_restores_uncached_solves(inversions):
    zone = _zone()
    zone.enable_sensible_inverse_cache()
    _solve(zone, "1C", "Tset")
    zone.enable_sensible_inverse_cache()
    _solve(zone, "1C", "Tset")
    assert len(inversions) == 1

    zone.enable_sensible_inverse_cache(False)
    _solve(zone, "1C", "Tset")
    _solve(zone, "1C", "Tset")
    assert len(inversions) == 3

    zone.enable_sensible_inverse_cache()
    _solve(zone, "1C", "Tset")
    _solve(zone, "1C", "Tset")
    assert len(inversions) == 4


def test_cache_matches_identical_matrix_bytes_across_input_changes(inversions):
    zone = _zone()
    zone.enable_sensible_inverse_cache()
    first = _solve(zone, "1C", "phiset", airflow=(20.0, 35.0))
    changed = _solve(zone, "1C", "phiset", airflow=(25.0, 30.0))
    assert len(inversions) == 1
    assert first.tobytes() != changed.tobytes()
    baseline = _solve(_zone(), "1C", "phiset", airflow=(25.0, 30.0))
    assert baseline.tobytes() == changed.tobytes()


def test_signed_zero_is_a_cache_miss(inversions):
    zone = _zone()
    zone.enable_sensible_inverse_cache()
    matrix = np.eye(3)
    zone._sensible_inverse("1C", "Tset", matrix)
    matrix[0, 1] = -0.0
    zone._sensible_inverse("1C", "Tset", matrix)
    assert len(inversions) == 2
    assert not np.signbit(inversions[0][0, 1])
    assert np.signbit(inversions[1][0, 1])


def test_singular_and_nonfinite_matrices_do_not_replace_cached_inverse(inversions):
    zone = _zone()
    zone.enable_sensible_inverse_cache()
    matrix = np.eye(3)
    zone._sensible_inverse("1C", "Tset", matrix)

    singular = np.zeros((3, 3))
    nonfinite = np.diag([np.inf, 1.0, 1.0])
    for _ in range(2):
        with pytest.raises(np.linalg.LinAlgError, match="Singular matrix"):
            zone._sensible_inverse("1C", "Tset", singular)
        zone._sensible_inverse("1C", "Tset", nonfinite)

    zone._sensible_inverse("1C", "Tset", matrix)
    assert len(inversions) == 5


def test_nonfinite_inverse_is_never_reused(monkeypatch):
    zone = _zone()
    zone.enable_sensible_inverse_cache()
    calls = []

    def nonfinite_inverse(matrix):
        calls.append(matrix)
        return np.full_like(matrix, np.nan)

    monkeypatch.setattr(np.linalg, "inv", nonfinite_inverse)
    matrix = np.eye(3)
    for _ in range(2):
        assert np.isnan(zone._sensible_inverse("1C", "Tset", matrix)).all()
    assert len(calls) == 2
    assert zone._sensible_inverse_cache == {}
