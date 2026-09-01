"""Terrestrial coupling index and statistical soil-moisture memory."""

from __future__ import annotations

import numpy as np

from ._core import array, fill, valid


def _time_by_location(values: object) -> tuple[np.ndarray, tuple[int, ...]]:
    values = array(values)
    if values.ndim < 1:
        raise ValueError("input must include a time axis")
    return values.reshape(values.shape[0], -1), values.shape[1:]


def terrestrial_coupling_index(soil_moisture: object, flux: object, *, missing: float | None = None, min_samples: int = 100) -> np.ndarray | float:
    """Return the Fortran terrestrial coupling parameter (in ``flux`` units).

    Inputs have shape ``(time, ...)``.  NaN is missing by default.  Legacy
    semantics use separate means and standard deviations for soil moisture and
    flux, with covariance only over paired valid samples.  Locations with
    fewer than ``min_samples`` paired observations return missing.
    """
    soil, trailing = _time_by_location(soil_moisture)
    flux_values, flux_trailing = _time_by_location(flux)
    if soil.shape != flux_values.shape or trailing != flux_trailing:
        raise ValueError("soil_moisture and flux must share shape (time, ...)")
    output = fill((soil.shape[1],), missing)
    for location in range(soil.shape[1]):
        x, y = soil[:, location], flux_values[:, location]
        xv, yv = valid(x, missing), valid(y, missing)
        if (xv & yv).sum() < min_samples:
            continue
        xdiff = x[xv] - x[xv].mean()
        ydiff = y[yv] - y[yv].mean()
        xstd, ystd = np.sqrt(np.sum(xdiff**2)), np.sqrt(np.sum(ydiff**2))
        if xstd == 0 or ystd == 0 or yv.sum() <= 1:
            continue
        covariance = np.sum((x[xv & yv] - x[xv].mean()) * (y[xv & yv] - y[yv].mean()))
        output[location] = np.sqrt(np.sum(ydiff**2) / (yv.sum() - 1)) * covariance / (xstd * ystd)
    output = output.reshape(trailing)
    return float(output) if output.ndim == 0 else output


def soil_moisture_memory(
    soil_moisture: object, *, missing: float | None = None, variant: str = "static", threshold: float = 1.0 / np.e
) -> np.ndarray | float:
    """Return the first lag index where soil-moisture correlation is <= ``threshold``.

    Input has shape ``(time, ...)``.  ``variant="static"`` reproduces the
    documented static Fortran 20-sample guard; ``"portable"`` evaluates every
    lag as its NCL-portable counterpart does.  Returned values are lag indices,
    so convert according to the sampling interval (the bundled hourly sample
    divides by 24 for days).  A never-crossed threshold returns 0, matching
    Fortran ``MINLOC``.
    """
    if variant not in {"static", "portable"}:
        raise ValueError("variant must be 'static' or 'portable'")
    soil, trailing = _time_by_location(soil_moisture)
    count_time, locations = soil.shape
    result = fill((locations,), missing)
    for location in range(locations):
        series = soil[:, location]
        mask = valid(series, missing)
        if mask.sum() < 20 and variant == "static":
            continue
        initial_mean = series[mask].mean() if mask.any() else np.nan
        initial_diff = np.where(mask, series - initial_mean, np.nan)
        initial_std = np.sqrt(np.nansum(initial_diff**2))
        if initial_std == 0:
            result[location] = 0.0
            continue
        memory = 0.0
        for lag in range(1, count_time):
            # Fortran index tt=lag+1 and shifts soilm(tt:).
            if variant == "static" and count_time - (lag + 1) <= 20:
                break
            shifted = series[lag:]
            shifted_mask = valid(shifted, missing)
            if not shifted_mask.any():
                continue
            lagged_diff = np.where(shifted_mask, shifted - shifted[shifted_mask].mean(), np.nan)
            paired = mask[: shifted.size] & shifted_mask
            lagged_std = np.sqrt(np.nansum(lagged_diff**2))
            if paired.any() and lagged_std * initial_std != 0:
                correlation = np.nansum(initial_diff[: shifted.size][paired] * lagged_diff[paired]) / (lagged_std * initial_std)
                if correlation <= threshold:
                    memory = float(lag + 1)  # legacy arrays use one-based tt
                    break
        result[location] = memory
    result = result.reshape(trailing)
    return float(result) if result.ndim == 0 else result
