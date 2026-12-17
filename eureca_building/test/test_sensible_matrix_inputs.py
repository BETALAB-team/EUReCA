"""Characterize byte identity of the four sensible-balance matrices."""

import numpy as np
import pytest

from eureca.building.physics import _sensible_balance as balance


COEFFICIENTS_1C = balance._Coefficients1C(
    Htr_is=160.0, Htr_w=23.0, Htr_ms=320.0, Htr_em=17.0,
    Cm=840_000.0, air_capacity=92_000.0, tau=3600,
)
COEFFICIENTS_2C = balance._Coefficients2C(
    RrestAW=0.13, R1AW=0.018, RalphaStarAW=0.015, RalphaStarIL=0.011,
    RalphaStarIW=0.014, R1IW=0.019, C1AW=720_000.0, C1IW=540_000.0,
    air_capacity=92_000.0, tau=3600,
)


@pytest.mark.parametrize(
    ("model", "flag", "builder", "inputs"),
    [
        (
            "1C", "Tset",
            balance._matrix_1c_temperature,
            balance._Matrix1CTemperatureInputs.from_coefficients(COEFFICIENTS_1C, 0.25, 0.75),
        ),
        (
            "1C", "phiset",
            balance._matrix_1c_load,
            balance._Matrix1CLoadInputs.from_coefficients(COEFFICIENTS_1C, 35.0, 20.0),
        ),
        (
            "2C", "Tset",
            balance._matrix_2c_temperature,
            balance._Matrix2CTemperatureInputs.from_coefficients(COEFFICIENTS_2C, 0.15, 0.25, 0.60),
        ),
        (
            "2C", "phiset",
            balance._matrix_2c_load,
            balance._Matrix2CLoadInputs.from_coefficients(COEFFICIENTS_2C, 0.03, 0.05),
        ),
    ],
    ids=["1C-temperature", "1C-load", "2C-temperature", "2C-load"],
)
def test_each_matrix_input_can_change_the_byte_exact_key(model, flag, builder, inputs):
    baseline = balance._matrix_key(model, flag, builder(inputs))
    for field in inputs._fields:
        changed = inputs._replace(**{field: getattr(inputs, field) * 1.125})
        assert balance._matrix_key(model, flag, builder(changed)) != baseline, field


@pytest.mark.parametrize(
    ("coefficients", "temperature_inputs", "load_inputs", "distribution", "airflow"),
    [
        (COEFFICIENTS_1C, balance._Matrix1CTemperatureInputs, balance._Matrix1CLoadInputs,
         (0.25, 0.75), (35.0, 20.0)),
        (COEFFICIENTS_2C, balance._Matrix2CTemperatureInputs, balance._Matrix2CLoadInputs,
         (0.15, 0.25, 0.60), (0.03, 0.05)),
    ],
    ids=["1C", "2C"],
)
def test_air_capacity_is_only_projected_into_prescribed_load(
    coefficients, temperature_inputs, load_inputs, distribution, airflow,
):
    changed = coefficients._replace(air_capacity=2 * coefficients.air_capacity)
    assert temperature_inputs.from_coefficients(coefficients, *distribution) == (
        temperature_inputs.from_coefficients(changed, *distribution)
    )
    assert load_inputs.from_coefficients(coefficients, *airflow) != (
        load_inputs.from_coefficients(changed, *airflow)
    )


@pytest.mark.parametrize(
    ("model", "flag", "builder", "inputs", "change"),
    [
        (
            "1C", "Tset", balance._matrix_1c_temperature,
            balance._Matrix1CTemperatureInputs.from_coefficients(COEFFICIENTS_1C, 0.0, 1.0),
            {"rad_factor": -0.0},
        ),
        (
            "1C", "phiset", balance._matrix_1c_load,
            balance._Matrix1CLoadInputs.from_coefficients(
                COEFFICIENTS_1C._replace(Htr_is=0.0), 35.0, 20.0,
            ),
            {"Htr_is": -0.0},
        ),
        (
            "2C", "Tset", balance._matrix_2c_temperature,
            balance._Matrix2CTemperatureInputs.from_coefficients(COEFFICIENTS_2C, 0.0, 0.25, 0.75),
            {"sigma_inner": -0.0},
        ),
        (
            "2C", "phiset", balance._matrix_2c_load,
            balance._Matrix2CLoadInputs.from_coefficients(
                COEFFICIENTS_2C._replace(R1AW=np.inf), 0.03, 0.05,
            ),
            {"R1AW": -np.inf},
        ),
    ],
    ids=["1C-temperature", "1C-load", "2C-temperature", "2C-load"],
)
def test_signed_zero_matrix_entries_distinguish_keys(model, flag, builder, inputs, change):
    matrix = builder(inputs)
    changed = builder(inputs._replace(**change))

    np.testing.assert_array_equal(matrix, changed)
    assert balance._matrix_key(model, flag, matrix) != balance._matrix_key(model, flag, changed)


@pytest.mark.parametrize(
    ("model", "flag", "builder", "inputs", "change"),
    [
        (
            "1C", "Tset", balance._matrix_1c_temperature,
            balance._Matrix1CTemperatureInputs.from_coefficients(COEFFICIENTS_1C, 0.25, 0.75),
            {"Cm": 2 * COEFFICIENTS_1C.Cm, "tau": 2 * COEFFICIENTS_1C.tau},
        ),
        (
            "1C", "phiset", balance._matrix_1c_load,
            balance._Matrix1CLoadInputs.from_coefficients(COEFFICIENTS_1C, 35.0, 20.0),
            {"Hve_inf": 30.0, "Hve_vent": 25.0},
        ),
        (
            "2C", "Tset", balance._matrix_2c_temperature,
            balance._Matrix2CTemperatureInputs.from_coefficients(COEFFICIENTS_2C, 0.15, 0.25, 0.60),
            {
                "C1AW": 2 * COEFFICIENTS_2C.C1AW, "C1IW": 2 * COEFFICIENTS_2C.C1IW,
                "tau": 2 * COEFFICIENTS_2C.tau,
            },
        ),
        (
            "2C", "phiset", balance._matrix_2c_load,
            balance._Matrix2CLoadInputs.from_coefficients(COEFFICIENTS_2C, 0.03, 0.05),
            {
                "C1AW": 2 * COEFFICIENTS_2C.C1AW, "C1IW": 2 * COEFFICIENTS_2C.C1IW,
                "air_capacity": 2 * COEFFICIENTS_2C.air_capacity, "tau": 2 * COEFFICIENTS_2C.tau,
            },
        ),
    ],
    ids=["1C-temperature", "1C-load", "2C-temperature", "2C-load"],
)
def test_different_inputs_with_identical_matrix_bytes_share_a_key(model, flag, builder, inputs, change):
    changed = inputs._replace(**change)
    assert inputs != changed
    assert balance._matrix_key(model, flag, builder(inputs)) == (
        balance._matrix_key(model, flag, builder(changed))
    )


def test_matrix_key_includes_mode_and_array_metadata():
    matrix = np.arange(9, dtype=np.float64).reshape(3, 3)
    key = balance._matrix_key("1C", "Tset", matrix)

    assert key == balance._matrix_key("1C", "Tset", np.asfortranarray(matrix))
    assert key != balance._matrix_key("1C", "phiset", matrix)
    assert key != balance._matrix_key("2C", "Tset", matrix)
    assert key != balance._matrix_key("1C", "Tset", matrix.reshape(1, 9))
    assert key != balance._matrix_key("1C", "Tset", matrix.view(np.int64))

    matrix[0, 0] = 1.0
    assert key != balance._matrix_key("1C", "Tset", matrix)
