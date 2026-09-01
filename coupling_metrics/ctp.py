"""Convective Triggering Potential (CTP) and HiLow."""

from __future__ import annotations

import numpy as np

from ._core import CP, EPSILON, GRAVITY, LV, RD, RV, array, fill, saturation_specific_humidity, valid


def _dew_point(humidity: float, pressure: float) -> float:
    vapor_pressure = (humidity * (pressure / 100.0)) / (0.622 + 0.378 * humidity) * 100.0
    log_ratio = np.log(vapor_pressure / 610.8)
    return (log_ratio * 237.3) / (17.2693882 - log_ratio) + 273.15


def _interpolate_pressure(pressure: np.ndarray, values: np.ndarray, target: float) -> float:
    lower = np.flatnonzero(pressure >= target)
    upper = np.flatnonzero(pressure < target)
    if not len(lower) or not len(upper):
        return np.nan
    lo = lower[-1]
    up = upper[0]
    x_up = pressure[up] - target
    x_lo = pressure[lo] - target
    return values[up] - ((values[up] - values[lo]) / (x_up - x_lo)) * x_up


def _single_ctp(
    temperature: np.ndarray,
    humidity: np.ndarray,
    pressure: np.ndarray,
    temperature_2m: float,
    humidity_2m: float,
    surface_pressure: float,
    missing: float | None,
) -> tuple[float, float]:
    if not valid(np.asarray([temperature_2m, humidity_2m, surface_pressure]), missing).all():
        return np.nan, np.nan
    if surface_pressure <= 2000.0:
        surface_pressure *= 100.0
    pressure = pressure.copy()
    if np.all(pressure[valid(pressure, missing)] <= 2000.0):
        pressure[valid(pressure, missing)] *= 100.0
    keep = valid(temperature, missing) & valid(humidity, missing) & valid(pressure, missing) & (pressure <= surface_pressure)
    pressure = np.concatenate(([surface_pressure], pressure[keep]))
    temperature = np.concatenate(([temperature_2m], temperature[keep]))
    humidity = np.concatenate(([humidity_2m], humidity[keep]))
    targets = surface_pressure - np.array([5000.0, 10000.0, 15000.0, 30000.0])
    t50, t100, t150, _ = (_interpolate_pressure(pressure, temperature, target) for target in targets)
    q50, q100, q150, _ = (_interpolate_pressure(pressure, humidity, target) for target in targets)
    if not np.isfinite([t50, t100, t150, q50, q100, q150]).all():
        return np.nan, np.nan
    hilow = (t50 - _dew_point(q50, targets[0])) + (t150 - _dew_point(q150, targets[2]))
    p100, p300 = targets[1], targets[3]
    p_increment = (p100 - p300) / 20.0
    p_old, parcel_old, environment_old, humidity_old = p100, t100, t100, q100
    ctp = 0.0
    for segment in range(1, 21):
        p_segment = p100 - p_increment * segment
        environment = _interpolate_pressure(pressure, temperature, p_segment)
        q_segment = _interpolate_pressure(pressure, humidity, p_segment)
        if not np.isfinite(environment) or not np.isfinite(q_segment):
            return np.nan, np.nan
        denominator = np.log(p_segment * p_old)
        p_mid = (p_segment * np.log(p_segment) + p_old * np.log(p_old)) / denominator
        t_mid = (environment * np.log(p_segment) + environment_old * np.log(p_old)) / denominator
        q_mid = (q_segment * np.log(p_segment) + humidity_old * np.log(p_old)) / denominator
        dz = (p_old - p_segment) / (GRAVITY * p_mid / (RD * t_mid * ((1.0 + q_mid / EPSILON) / (1.0 + q_mid))))
        qsat = saturation_specific_humidity(p_mid, t_mid)
        lapse = (GRAVITY / CP) * ((1.0 + LV * qsat / (RD * t_mid)) / (1.0 + LV**2 * qsat / (CP * RV * t_mid**2)))
        parcel = parcel_old - lapse * dz
        ctp += RD * ((parcel + parcel_old - environment - environment_old) / 2.0) * np.log(p_old / p_segment)
        p_old, parcel_old, environment_old, humidity_old = p_segment, parcel, environment, q_segment
    return ctp, hilow


def convective_triggering_potential(
    temperature: object,
    humidity: object,
    pressure: object,
    temperature_2m: object,
    humidity_2m: object,
    surface_pressure: object,
    *,
    missing: float | None = None,
) -> tuple[np.ndarray | float, np.ndarray | float]:
    """Return CTP and HiLow for vertical profiles.

    ``temperature``, ``humidity``, and ``pressure`` have shape
    ``(level, ...)`` and use K, kg kg-1, and Pa (or hPa for all pressures).
    The remaining inputs have shape ``...``.  NaNs are missing by default;
    pass a numeric ``missing`` sentinel to accept legacy arrays.  Unbracketed
    50/100/150/300-hPa-above-ground levels return missing values.
    """
    temperature, humidity, pressure = (array(item) for item in (temperature, humidity, pressure))
    if temperature.shape != humidity.shape or temperature.shape != pressure.shape or temperature.ndim < 1:
        raise ValueError("profile temperature, humidity, and pressure must share shape (level, ...)")
    trailing = temperature.shape[1:]
    surface = np.broadcast_arrays(
        np.asarray(temperature_2m, dtype=float), np.asarray(humidity_2m, dtype=float), np.asarray(surface_pressure, dtype=float)
    )
    if any(item.shape != trailing for item in surface):
        raise ValueError("surface inputs must broadcast to the profile's trailing dimensions")
    ctp, hilow = fill(trailing, missing), fill(trailing, missing)
    for index in np.ndindex(trailing or (1,)):
        actual = () if not trailing else index
        result = _single_ctp(temperature[(slice(None),) + actual], humidity[(slice(None),) + actual],
                             pressure[(slice(None),) + actual], *(item[actual] for item in surface), missing)
        if np.isfinite(result[0]):
            ctp[actual] = result[0]
        if np.isfinite(result[1]):
            hilow[actual] = result[1]
    return (float(ctp) if ctp.ndim == 0 else ctp, float(hilow) if hilow.ndim == 0 else hilow)
