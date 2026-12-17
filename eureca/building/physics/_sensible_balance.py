"""Build matrices and forcing vectors for the ISO 13790 and VDI 6007 balances.

ThermalZone supplies numeric records for the zone coefficients and timestep
forcing. Each solve mode projects its matrix inputs into a separate numeric
record. Each builder returns a fresh NumPy array.
"""

from typing import NamedTuple

import numpy as np


class _MatrixKey(NamedTuple):
    """Byte identity of an assembled matrix within one sensible solve mode."""

    model: str
    flag: str
    shape: tuple
    dtype: str
    values: bytes


def _matrix_key(model: str, flag: str, matrix: np.ndarray) -> _MatrixKey:
    """Snapshot a numeric matrix in row order, independent of array layout."""
    return _MatrixKey(model, flag, matrix.shape, matrix.dtype.str, matrix.tobytes(order="C"))


class _Coefficients1C(NamedTuple):
    """Zone conductances, heat capacities, and timestep for the 1C balance."""

    Htr_is: float
    Htr_w: float
    Htr_ms: float
    Htr_em: float
    Cm: float
    air_capacity: float
    tau: float


class _Forcing1C(NamedTuple):
    """Previous temperatures, airflow, boundary temperatures, and gains for 1C."""

    previous_air_temperature: float
    mass_temperature_0: float
    Hve_inf: float
    Hve_vent: float
    T_e: float
    T_sup_AHU: float
    phi_ia: float
    phi_st: float
    phi_m: float


class _Coefficients2C(NamedTuple):
    """Zone resistances, heat capacities, and timestep for the 2C balance."""

    RrestAW: float
    R1AW: float
    RalphaStarAW: float
    RalphaStarIL: float
    RalphaStarIW: float
    R1IW: float
    C1AW: float
    C1IW: float
    air_capacity: float
    tau: float


class _Forcing2C(NamedTuple):
    """Previous temperatures, airflow resistances, boundary temperatures, and gains for 2C."""

    previous_air_temperature: float
    mass_temperature_0: float
    mass_temperature_1: float
    R_lue_inf: float
    R_lue_ve: float
    theta_A_eq: float
    theta_lue: float
    theta_sup: float
    Q_il_kon: float
    Q_il_str_aw: float
    Q_il_str_iw: float


class _Matrix1CTemperatureInputs(NamedTuple):
    """Inputs used by the 1C coefficient matrix for prescribed temperature."""

    Htr_is: float
    Htr_w: float
    Htr_ms: float
    Htr_em: float
    Cm: float
    tau: float
    rad_factor: float
    conv_factor: float

    @classmethod
    def from_coefficients(cls, coefficients: _Coefficients1C, rad_factor, conv_factor):
        return cls(
            coefficients.Htr_is, coefficients.Htr_w, coefficients.Htr_ms, coefficients.Htr_em,
            coefficients.Cm, coefficients.tau, rad_factor, conv_factor,
        )


class _Matrix1CLoadInputs(NamedTuple):
    """Inputs used by the 1C coefficient matrix for prescribed load."""

    Htr_is: float
    Htr_w: float
    Htr_ms: float
    Htr_em: float
    Cm: float
    tau: float
    air_capacity: float
    Hve_inf: float
    Hve_vent: float

    @classmethod
    def from_coefficients(cls, coefficients: _Coefficients1C, Hve_inf, Hve_vent):
        return cls(
            coefficients.Htr_is, coefficients.Htr_w, coefficients.Htr_ms, coefficients.Htr_em,
            coefficients.Cm, coefficients.tau, coefficients.air_capacity, Hve_inf, Hve_vent,
        )


class _Matrix2CTemperatureInputs(NamedTuple):
    """Inputs used by the 2C coefficient matrix for prescribed temperature."""

    RrestAW: float
    R1AW: float
    RalphaStarAW: float
    RalphaStarIL: float
    RalphaStarIW: float
    R1IW: float
    C1AW: float
    C1IW: float
    tau: float
    sigma_inner: float
    sigma_outer: float
    sigma_air: float

    @classmethod
    def from_coefficients(cls, coefficients: _Coefficients2C, sigma_inner, sigma_outer, sigma_air):
        return cls(
            coefficients.RrestAW, coefficients.R1AW, coefficients.RalphaStarAW,
            coefficients.RalphaStarIL, coefficients.RalphaStarIW, coefficients.R1IW,
            coefficients.C1AW, coefficients.C1IW, coefficients.tau, sigma_inner, sigma_outer,
            sigma_air,
        )


class _Matrix2CLoadInputs(NamedTuple):
    """Inputs used by the 2C coefficient matrix for prescribed load."""

    RrestAW: float
    R1AW: float
    RalphaStarAW: float
    RalphaStarIL: float
    RalphaStarIW: float
    R1IW: float
    C1AW: float
    C1IW: float
    tau: float
    air_capacity: float
    R_lue_inf: float
    R_lue_ve: float

    @classmethod
    def from_coefficients(cls, coefficients: _Coefficients2C, R_lue_inf, R_lue_ve):
        return cls(
            coefficients.RrestAW, coefficients.R1AW, coefficients.RalphaStarAW,
            coefficients.RalphaStarIL, coefficients.RalphaStarIW, coefficients.R1IW,
            coefficients.C1AW, coefficients.C1IW, coefficients.tau, coefficients.air_capacity,
            R_lue_inf, R_lue_ve,
        )


def _matrix_1c_temperature(inputs: _Matrix1CTemperatureInputs):
    """Build the 1C coefficient matrix for prescribed temperature."""
    Y = np.zeros((3, 3))

    Y[0, 0] = inputs.conv_factor
    Y[0, 1] = inputs.Htr_is
    Y[1, 0] = inputs.rad_factor
    Y[1, 1] = -(inputs.Htr_is + inputs.Htr_w + inputs.Htr_ms)
    Y[1, 2] = inputs.Htr_ms
    Y[2, 1] = inputs.Htr_ms
    Y[2, 2] = -inputs.Cm / inputs.tau - inputs.Htr_em - inputs.Htr_ms

    return Y


def _rhs_1c_temperature(coefficients: _Coefficients1C, forcing: _Forcing1C, T_set):
    return np.array(_rhs_1c_temperature_values(coefficients, forcing, T_set), dtype=float)


def _rhs_1c_temperature_values(coefficients: _Coefficients1C, forcing: _Forcing1C, T_set):
    """Build the 1C forcing vector for prescribed temperature."""

    q0 = (
        forcing.Hve_inf * (T_set - forcing.T_e)
        + forcing.Hve_vent * (T_set - forcing.T_sup_AHU)
        - forcing.phi_ia
        + coefficients.Htr_is * T_set
        + coefficients.air_capacity * (T_set - forcing.previous_air_temperature) / coefficients.tau
    )
    q1 = -coefficients.Htr_is * T_set - forcing.phi_st - coefficients.Htr_w * forcing.T_e
    q2 = (
        -coefficients.Htr_em * forcing.T_e - forcing.phi_m
        - coefficients.Cm * forcing.mass_temperature_0 / coefficients.tau
    )

    return q0, q1, q2


def _matrix_1c_load(inputs: _Matrix1CLoadInputs):
    """Build the 1C coefficient matrix for prescribed load."""
    Y = np.zeros((3, 3))

    Y[0, 0] = -(inputs.Htr_is + inputs.Hve_inf + inputs.Hve_vent) - inputs.air_capacity / inputs.tau
    Y[0, 1] = inputs.Htr_is
    Y[1, 0] = inputs.Htr_is
    Y[1, 1] = -(inputs.Htr_is + inputs.Htr_w + inputs.Htr_ms)
    Y[1, 2] = inputs.Htr_ms
    Y[2, 1] = inputs.Htr_ms
    Y[2, 2] = -inputs.Cm / inputs.tau - inputs.Htr_em - inputs.Htr_ms

    return Y


def _rhs_1c_load(
    coefficients: _Coefficients1C, forcing: _Forcing1C, rad_factor, conv_factor, phi_HC_set,
):
    return np.array(_rhs_1c_load_values(coefficients, forcing, rad_factor, conv_factor, phi_HC_set), dtype=float)


def _rhs_1c_load_values(
    coefficients: _Coefficients1C, forcing: _Forcing1C, rad_factor, conv_factor, phi_HC_set,
):
    """Build the 1C forcing vector for prescribed load."""

    q0 = (
        -phi_HC_set * conv_factor
        - forcing.Hve_inf * forcing.T_e
        - forcing.Hve_vent * forcing.T_sup_AHU
        - forcing.phi_ia
        - coefficients.air_capacity * forcing.previous_air_temperature / coefficients.tau
    )
    q1 = -phi_HC_set * rad_factor - forcing.phi_st - coefficients.Htr_w * forcing.T_e
    q2 = (
        -coefficients.Htr_em * forcing.T_e - forcing.phi_m
        - coefficients.Cm * forcing.mass_temperature_0 / coefficients.tau
    )

    return q0, q1, q2


def _matrix_2c_temperature(inputs: _Matrix2CTemperatureInputs):
    """Build the 2C coefficient matrix for prescribed temperature."""
    Y = np.zeros((6, 6))

    Y[0, 0] = -1 / inputs.RrestAW - 1 / inputs.R1AW - inputs.C1AW / inputs.tau
    Y[0, 1] = 1 / inputs.R1AW

    Y[1, 0] = 1 / inputs.R1AW
    Y[1, 1] = -1 / inputs.R1AW - 1 / inputs.RalphaStarAW
    Y[1, 2] = 1 / inputs.RalphaStarAW
    Y[1, 3] = inputs.sigma_outer

    Y[2, 1] = 1 / inputs.RalphaStarAW
    Y[2, 2] = -1 / inputs.RalphaStarAW - 1 / inputs.RalphaStarIL - 1 / inputs.RalphaStarIW
    Y[2, 4] = 1 / inputs.RalphaStarIW

    Y[3, 2] = 1 / inputs.RalphaStarIL
    Y[3, 3] = inputs.sigma_air

    Y[4, 2] = 1 / inputs.RalphaStarIW
    Y[4, 3] = inputs.sigma_inner
    Y[4, 4] = -1 / inputs.RalphaStarIW - 1 / inputs.R1IW
    Y[4, 5] = 1 / inputs.R1IW

    Y[5, 4] = 1 / inputs.R1IW
    Y[5, 5] = -1 / inputs.R1IW - inputs.C1IW / inputs.tau

    return Y


def _rhs_2c_temperature(coefficients: _Coefficients2C, forcing: _Forcing2C, T_set):
    return np.array(_rhs_2c_temperature_values(coefficients, forcing, T_set), dtype=float)


def _rhs_2c_temperature_values(coefficients: _Coefficients2C, forcing: _Forcing2C, T_set):
    """Build the 2C forcing vector for prescribed temperature."""
    theta_I_lu = T_set

    q0 = (
        -forcing.theta_A_eq / coefficients.RrestAW
        - coefficients.C1AW * forcing.mass_temperature_0 / coefficients.tau
    )
    q1 = -forcing.Q_il_str_aw
    q2 = -theta_I_lu / coefficients.RalphaStarIL
    q3 = (
        theta_I_lu / coefficients.RalphaStarIL - forcing.Q_il_kon
        - (forcing.theta_lue - theta_I_lu) / forcing.R_lue_inf
        - (forcing.theta_sup - theta_I_lu) / forcing.R_lue_ve
        + coefficients.air_capacity * (theta_I_lu - forcing.previous_air_temperature) / coefficients.tau
    )
    q4 = -forcing.Q_il_str_iw
    q5 = -coefficients.C1IW * forcing.mass_temperature_1 / coefficients.tau

    return q0, q1, q2, q3, q4, q5


def _matrix_2c_load(inputs: _Matrix2CLoadInputs):
    """Build the 2C coefficient matrix for prescribed load."""
    Y = np.zeros((6, 6))

    Y[0, 0] = -1 / inputs.RrestAW - 1 / inputs.R1AW - inputs.C1AW / inputs.tau
    Y[0, 1] = 1 / inputs.R1AW

    Y[1, 0] = 1 / inputs.R1AW
    Y[1, 1] = -1 / inputs.R1AW - 1 / inputs.RalphaStarAW
    Y[1, 2] = 1 / inputs.RalphaStarAW

    Y[2, 1] = 1 / inputs.RalphaStarAW
    Y[2, 2] = -1 / inputs.RalphaStarAW - 1 / inputs.RalphaStarIL - 1 / inputs.RalphaStarIW
    Y[2, 3] = 1 / inputs.RalphaStarIL
    Y[2, 4] = 1 / inputs.RalphaStarIW

    Y[3, 2] = 1 / inputs.RalphaStarIL
    Y[3, 3] = (
        -1 / inputs.RalphaStarIL - 1 / inputs.R_lue_inf - 1 / inputs.R_lue_ve
        - inputs.air_capacity / inputs.tau
    )

    Y[4, 2] = 1 / inputs.RalphaStarIW

    Y[4, 4] = -1 / inputs.RalphaStarIW - 1 / inputs.R1IW
    Y[4, 5] = 1 / inputs.R1IW

    Y[5, 4] = 1 / inputs.R1IW
    Y[5, 5] = -1 / inputs.R1IW - inputs.C1IW / inputs.tau

    return Y


def _rhs_2c_load(
    coefficients: _Coefficients2C, forcing: _Forcing2C, Q_hk_iw, Q_hk_aw, Q_hk_kon,
):
    return np.array(_rhs_2c_load_values(coefficients, forcing, Q_hk_iw, Q_hk_aw, Q_hk_kon), dtype=float)


def _rhs_2c_load_values(
    coefficients: _Coefficients2C, forcing: _Forcing2C, Q_hk_iw, Q_hk_aw, Q_hk_kon,
):
    """Build the 2C forcing vector for prescribed load."""

    q0 = (
        -forcing.theta_A_eq / coefficients.RrestAW
        - coefficients.C1AW * forcing.mass_temperature_0 / coefficients.tau
    )
    q1 = -Q_hk_aw - forcing.Q_il_str_aw
    q2 = 0.0
    q3 = (
        -Q_hk_kon - forcing.Q_il_kon
        - forcing.theta_lue / forcing.R_lue_inf
        - forcing.theta_sup / forcing.R_lue_ve
        - coefficients.air_capacity * forcing.previous_air_temperature / coefficients.tau
    )
    q4 = -Q_hk_iw - forcing.Q_il_str_iw
    q5 = -coefficients.C1IW * forcing.mass_temperature_1 / coefficients.tau

    return q0, q1, q2, q3, q4, q5
