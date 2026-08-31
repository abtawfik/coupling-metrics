"""Mixing-diagram flux budgets and finite-difference helper."""

from __future__ import annotations

import numpy as np

from ._core import CP, EPSILON, GRAVITY, LV, R_CP, RD, array, density, fill, valid


def _same_shape(*items: object) -> tuple[np.ndarray, ...]:
    values = tuple(array(item) for item in items)
    if not all(value.shape == values[0].shape for value in values):
        raise ValueError("all mixing-diagram inputs must have the same shape (time, ...)")
    if values[0].ndim < 1:
        raise ValueError("mixing-diagram inputs need a time dimension")
    return values


def _lcl_deficit(temperature: np.ndarray, pressure: np.ndarray, humidity: np.ndarray, pbl_height: np.ndarray) -> np.ndarray:
    theta = temperature * (1e5 / pressure) ** R_CP
    tsat = 55.0 + 2840.0 / (3.5 * np.log(theta) - np.log(1e6 * humidity / (622.0 + 1000.0 * humidity)) - 4.805)
    plcl = 1000.0 * (tsat / theta) ** 3.4965
    virtual_temperature = temperature * (1.0 + 0.61 * humidity)
    return (RD * virtual_temperature / GRAVITY) * np.log((pressure / 100.0) / plcl) - pbl_height


def mixing_diagram(
    temperature: object, pressure: object, humidity: object, pbl_height: object, sensible_heat: object, latent_heat: object,
    dt: float, *, steps_per_day: int | None = None, include_lcl_deficit: bool = False, missing: float | None = None,
) -> dict[str, np.ndarray]:
    """Compute the legacy previous-to-current mixing-diagram flux components.

    Inputs share shape ``(time, ...)``: K, Pa, kg kg-1, m, W m-2, W m-2;
    ``dt`` is seconds.  The first time slice is missing because the Fortran
    routine needs a preceding state.  Returned fluxes are W m-2.  Set
    ``steps_per_day`` for daily evaporative fraction and
    ``include_lcl_deficit`` for the LCL-minus-PBL-height diagnostic in m.
    """
    temperature, pressure, humidity, pbl_height, sensible_heat, latent_heat = _same_shape(
        temperature, pressure, humidity, pbl_height, sensible_heat, latent_heat
    )
    if dt <= 0:
        raise ValueError("dt must be positive seconds")
    shape = temperature.shape
    mask = np.logical_and.reduce([valid(item, missing) for item in (temperature, pressure, humidity, pbl_height, sensible_heat, latent_heat)])
    rho = density(pressure, temperature, humidity)
    cp_theta, lv_humidity = CP * temperature, LV * humidity
    delta = sensible_heat * dt / (rho * pbl_height)
    bowen = sensible_heat / latent_heat
    result = {name: fill(shape, missing) for name in ("shf_ent", "lhf_ent", "shf_sfc", "lhf_sfc", "shf_tot", "lhf_tot")}
    previous = np.zeros(shape, dtype=bool)
    previous[1:] = mask[:-1] & mask[1:] & (latent_heat[1:] != 0) & (rho[1:] * pbl_height[1:] != 0)
    initial_t, final_t = cp_theta[:-1], cp_theta[1:]
    initial_q, final_q = lv_humidity[:-1], lv_humidity[1:]
    d = delta[1:]
    b = bowen[1:]
    factor = rho[1:] * pbl_height[1:] / dt
    t0, q0 = initial_t + d, initial_q + d / b
    result["shf_tot"][1:][previous[1:]] = ((final_t - initial_t) * factor)[previous[1:]]
    result["shf_ent"][1:][previous[1:]] = ((final_t - t0) * factor)[previous[1:]]
    result["shf_sfc"][1:][previous[1:]] = ((t0 - initial_t) * factor)[previous[1:]]
    result["lhf_tot"][1:][previous[1:]] = ((final_q - initial_q) * factor)[previous[1:]]
    result["lhf_ent"][1:][previous[1:]] = ((final_q - q0) * factor)[previous[1:]]
    result["lhf_sfc"][1:][previous[1:]] = ((q0 - initial_q) * factor)[previous[1:]]
    if steps_per_day is not None:
        if steps_per_day <= 0 or shape[0] % steps_per_day:
            raise ValueError("steps_per_day must divide the time dimension")
        daily_shape = (shape[0] // steps_per_day, steps_per_day) + shape[1:]
        sh = sensible_heat.reshape(daily_shape)
        lh = latent_heat.reshape(daily_shape)
        jointly_valid = valid(sh, missing) & valid(lh, missing)
        sh_sum = np.where(jointly_valid, sh, 0.0).sum(axis=1)
        lh_sum = np.where(jointly_valid, lh, 0.0).sum(axis=1)
        evapf = fill(sh_sum.shape, missing)
        np.divide(lh_sum, sh_sum + lh_sum, out=evapf, where=(sh_sum + lh_sum) != 0)
        result["evaporative_fraction"] = evapf
    if include_lcl_deficit:
        lcl = fill(shape, missing)
        state_valid = np.logical_and.reduce([valid(item, missing) for item in (temperature, pressure, humidity, pbl_height)])
        lcl[state_valid] = _lcl_deficit(temperature[state_valid], pressure[state_valid], humidity[state_valid], pbl_height[state_valid])
        result["lcl_deficit"] = lcl
    return result


def mixing_diagram_step(
    temperature: object, pressure: object, humidity: object, pbl_height: object, sensible_heat: object, latent_heat: object,
    dt: float, *, missing: float | None = None,
) -> dict[str, np.ndarray]:
    """Compute the legacy incremental (current-to-next) mixing variant.

    Units and input shape match :func:`mixing_diagram`; its final time slice
    is missing because this variant uses the next state.
    """
    values = [array(item) for item in (temperature, pressure, humidity, pbl_height, sensible_heat, latent_heat)]
    reversed_values = [value[::-1] for value in values]
    result = mixing_diagram(*reversed_values, dt, missing=missing)
    return {name: value[::-1] for name, value in result.items()}


def mixing_diagram_with_advection(*args: object, **kwargs: object) -> dict[str, np.ndarray]:
    """Legacy ``mixing_diag_advect`` equivalent.

    The named Fortran variant contains no advection calculation; it is
    numerically identical to :func:`mixing_diagram` without optional outputs.
    """
    kwargs.pop("steps_per_day", None)
    kwargs.pop("include_lcl_deficit", None)
    return mixing_diagram(*args, steps_per_day=None, include_lcl_deficit=False, **kwargs)


def centered_difference(
    quantity: object, coordinate: object, *, cyclic: bool = False, endpoints: bool = False, missing: float | None = None,
) -> np.ndarray:
    """Fortran ``center_diff`` on one-dimensional arrays."""
    quantity, coordinate = array(quantity, ndim=1), array(coordinate, ndim=1)
    if quantity.shape != coordinate.shape or quantity.size <= 2:
        raise ValueError("quantity and coordinate must be one-dimensional with more than two points")
    if cyclic and endpoints:
        raise ValueError("cyclic and endpoints cannot both be enabled")
    output = fill(quantity.shape, missing)
    if cyclic:
        q = np.concatenate(([quantity[-1]], quantity, [quantity[0]]))
        r = np.concatenate(([coordinate[0] - (coordinate[1] - coordinate[0])], coordinate,
                            [coordinate[-1] + (coordinate[-1] - coordinate[-2])]))
        for index in range(quantity.size):
            if valid(q[[index, index + 2]], missing).all():
                output[index] = (q[index + 2] - q[index]) / (r[index + 2] - r[index])
    else:
        for index in range(1, quantity.size - 1):
            if valid(quantity[[index - 1, index + 1]], missing).all():
                output[index] = (quantity[index + 1] - quantity[index - 1]) / (coordinate[index + 1] - coordinate[index - 1])
        if endpoints and valid(quantity[:2], missing).all():
            output[0] = (quantity[1] - quantity[0]) / (coordinate[1] - coordinate[0])
        if endpoints and valid(quantity[-2:], missing).all():
            output[-1] = (quantity[-1] - quantity[-2]) / (coordinate[-1] - coordinate[-2])
    return output
