"""Relative-humidity tendency framework."""

from __future__ import annotations

import numpy as np

from ._core import CP, EPSILON, GRAVITY, LV, R_CP, RD, RV, array, density, fill, saturation_specific_humidity, valid


def relative_humidity_tendency(
    pressure: object, height: object, temperature: object, humidity: object, pbl_height: object,
    sensible_heat: object, latent_heat: object, dt: float, *, missing: float | None = None,
) -> dict[str, np.ndarray]:
    """Return RH-tendency terms using the legacy Ek--Holtslag implementation.

    Profile inputs have shape ``(time, level)`` in Pa, m, K, kg kg-1;
    PBL height is m, fluxes W m-2, and ``dt`` seconds.  Returned ``ef`` and
    ``ne`` are unitless; ``dry_entrainment``, ``pbl_growth``,
    ``pbl_heating``, and ``drh_estimate`` use the Fortran's % h-1 scaling.
    The initial time step is missing because midpoint differencing is used.
    """
    pressure, height, temperature, humidity = (array(item, ndim=2) for item in (pressure, height, temperature, humidity))
    if not (pressure.shape == height.shape == temperature.shape == humidity.shape):
        raise ValueError("profile inputs must share shape (time, level)")
    pbl_height, sensible_heat, latent_heat = (array(item, ndim=1) for item in (pbl_height, sensible_heat, latent_heat))
    ntim, nlev = pressure.shape
    if any(item.size != ntim for item in (pbl_height, sensible_heat, latent_heat)) or dt <= 0:
        raise ValueError("surface series must match profile time length and dt must be positive")
    if missing is not None and not np.isnan(missing):
        pressure, height, temperature, humidity = (
            np.where(item == missing, np.nan, item) for item in (pressure, height, temperature, humidity)
        )
        pbl_height, sensible_heat, latent_heat = (
            np.where(item == missing, np.nan, item) for item in (pbl_height, sensible_heat, latent_heat)
        )
    names = ("ef", "ne", "pbl_growth", "pbl_heating", "dry_entrainment", "drh_estimate")
    result = {name: fill((ntim,), missing) for name in names}
    pressure = pressure.copy()
    pressure[pressure == 0] = np.nan
    psfc, t2m, q2m = pressure[:, 0], temperature[:, 0], humidity[:, 0]
    profile_valid = valid(pressure, missing) & valid(height, missing) & valid(temperature, missing) & valid(humidity, missing)
    profile_valid &= pressure <= psfc[:, None]
    qsat = saturation_specific_humidity(pressure, temperature)
    pbl_p = np.full(ntim, np.nan); pbl_t = np.full(ntim, np.nan)
    pbl_q = np.full(ntim, np.nan); pbl_qs = np.full(ntim, np.nan)
    for t in range(ntim):
        below = np.flatnonzero(profile_valid[t] & (height[t] < pbl_height[t]))
        above = np.flatnonzero(profile_valid[t] & (height[t] >= pbl_height[t]))
        if not len(below) or not len(above):
            continue
        lo, up = below[-1], above[0]
        h_up, h_lo = pbl_height[t] - height[t, up], pbl_height[t] - height[t, lo]
        def at(value: np.ndarray, logarithmic: bool = False) -> float:
            y = np.log(value[t]) if logarithmic else value[t]
            value_at = y[up] - ((y[up] - y[lo]) / (h_up - h_lo)) * h_up
            return np.exp(value_at) if logarithmic else value_at
        pbl_p[t], pbl_t[t], pbl_q[t], pbl_qs[t] = at(pressure, True), at(temperature), at(humidity), at(qsat)
    potential = temperature * (psfc[:, None] / pressure) ** R_CP
    raw_pbl_t, raw_pbl_p, raw_pbl_q, raw_pbl_qs = pbl_t.copy(), pbl_p.copy(), pbl_q.copy(), pbl_qs.copy()
    pbl_theta = pbl_t * (psfc / pbl_p) ** R_CP
    raw_relh = pbl_q / pbl_qs
    rho2m = density(psfc, t2m, q2m)
    # The Fortran entrainment-ratio calculation shifts surface forcing forward.
    c_theta = np.full(ntim, np.nan)
    for t in range(ntim - 1):
        if not np.isfinite([sensible_heat[t + 1], latent_heat[t + 1], pbl_height[t + 1], rho2m[t], t2m[t], t2m[t + 1]]).all():
            continue
        if latent_heat[t + 1] == 0 or pbl_height[t + 1] == 0 or sensible_heat[t + 1] == 0:
            continue
        delta = sensible_heat[t + 1] * dt / (rho2m[t] * pbl_height[t + 1])
        t0 = CP * t2m[t] + delta
        entrainment = ((CP * t2m[t + 1] - t0) * rho2m[t] * pbl_height[t + 1]) / dt
        c_theta[t + 1] = entrainment / sensible_heat[t + 1]
    # Midpoint arrays are written at indices 1..n, matching Fortran.
    def midpoint(values: np.ndarray) -> np.ndarray:
        output = np.full_like(values, np.nan, dtype=float)
        output[1:] = (values[:-1] + values[1:]) / 2.0
        return output
    pbl_t, pbl_p, pbl_q, pbl_qs, pbl_theta = map(midpoint, (raw_pbl_t, raw_pbl_p, raw_pbl_q, raw_pbl_qs, pbl_theta))
    # RH is intentionally computed before temporal midpoint averaging in rh_tend_calc.
    relh = midpoint(raw_relh)
    sh_mid, lh_mid, ps_mid, h_mid = map(midpoint, (sensible_heat, latent_heat, psfc, pbl_height))
    potential_mid = np.full_like(potential, np.nan)
    height_mid = np.full_like(height, np.nan)
    humidity_mid = np.full_like(humidity, np.nan)
    potential_mid[1:] = (potential[:-1] + potential[1:]) / 2.0
    height_mid[1:] = (height[:-1] + height[1:]) / 2.0
    humidity_mid[1:] = (humidity[:-1] + humidity[1:]) / 2.0
    midpoint_profile_valid = profile_valid.copy()
    midpoint_profile_valid[0] = False
    midpoint_profile_valid[1:] &= profile_valid[:-1]
    rho = density(pbl_p, pbl_t, pbl_q)
    c1 = (LV / RV) * (pbl_qs / pbl_t**2) * (pbl_p / ps_mid) ** R_CP
    c2 = ((LV / RV) * (pbl_qs / pbl_t**2) - (CP / RD) * pbl_qs / pbl_t) * (GRAVITY / CP)
    g_theta = np.full(ntim, np.nan); delta_q = np.full(ntim, np.nan)
    for t in range(1, ntim):
        above = np.flatnonzero(midpoint_profile_valid[t] & (height_mid[t] > h_mid[t]))
        below = np.flatnonzero(midpoint_profile_valid[t] & (height_mid[t] < h_mid[t]))
        if len(above) and len(below):
            g_theta[t] = potential_mid[t, above[0]] - pbl_theta[t]
            delta_q[t] = humidity_mid[t, above[0]] - humidity_mid[t, below[-1]]
    dry = delta_q / (h_mid * g_theta)
    growth = relh * c2 / g_theta
    heating = relh * c1
    ne = (LV / CP) * (1.0 + c_theta) * (dry + growth - heating)
    ef = lh_mid / (sh_mid + lh_mid)
    scale = (LV / CP) * (1.0 + c_theta)
    result["ef"], result["ne"] = ef, ne
    result["dry_entrainment"] = scale * dry
    result["pbl_growth"] = scale * growth
    result["pbl_heating"] = -scale * heating
    result["drh_estimate"] = ((sh_mid + lh_mid) / (rho * LV * h_mid * pbl_qs)) * (ef + ne * (1.0 - ef)) * 3600.0 * 100.0
    for value in result.values():
        if missing is not None and not np.isnan(missing):
            value[~np.isfinite(value)] = missing
        value[0] = np.nan if missing is None else missing
    return result
