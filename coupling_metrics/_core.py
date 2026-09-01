"""Shared numerical helpers for the public metric functions."""

from __future__ import annotations

import numpy as np

RD = 287.04
CP = 1005.7
RV = 461.5
LV = 2.5e6
GRAVITY = 9.81
EPSILON = 0.622
R_CP = RD / CP


def array(value: object, *, ndim: int | None = None) -> np.ndarray:
    result = np.asarray(value, dtype=float)
    if ndim is not None and result.ndim != ndim:
        raise ValueError(f"expected a {ndim}-dimensional array, got {result.ndim}")
    return result


def valid(values: np.ndarray, missing: float | None) -> np.ndarray:
    mask = np.isfinite(values)
    return mask if missing is None or np.isnan(missing) else mask & (values != missing)


def fill(shape: tuple[int, ...], missing: float | None) -> np.ndarray:
    return np.full(shape, np.nan if missing is None else missing, dtype=float)


def saturation_specific_humidity(pressure: np.ndarray, temperature: np.ndarray) -> np.ndarray:
    """AMS-glossary saturation specific humidity used by the Fortran routines."""
    pressure_hpa = np.asarray(pressure, dtype=float) / 100.0
    esat = 6.11 * np.exp(17.269 * (np.asarray(temperature) - 273.15) / (np.asarray(temperature) - 35.86))
    mixing_ratio = EPSILON * esat / (pressure_hpa - (1.0 - EPSILON) * esat)
    return mixing_ratio / (1.0 + mixing_ratio)


def density(pressure: np.ndarray, temperature: np.ndarray, humidity: np.ndarray) -> np.ndarray:
    return pressure / (RD * temperature * ((1.0 + humidity / EPSILON) / (1.0 + humidity)))


def interpolate_at_zero(x_upper: float, y_upper: float, x_lower: float, y_lower: float) -> float:
    """Fortran's y_hi - ((y_hi-y_lo)/(x_hi-x_lo))*x_hi form."""
    return y_upper - ((y_upper - y_lower) / (x_upper - x_lower)) * x_upper
