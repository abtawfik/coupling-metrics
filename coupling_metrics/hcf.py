"""Heated Condensation Framework (HCF)."""

from __future__ import annotations

import numpy as np

from ._core import CP, GRAVITY, LV, R_CP, RD, array, fill, saturation_specific_humidity, valid


def _line_at_zero(x_up: float, y_up: float, x_lo: float, y_lo: float) -> float:
    return y_up - ((y_up - y_lo) / (x_up - x_lo)) * x_up


def _single_hcf(
    temperature: np.ndarray, pressure: np.ndarray, humidity: np.ndarray, height: np.ndarray,
    temperature_2m: float, surface_pressure: float, humidity_2m: float, height_2m: float, missing: float | None,
) -> dict[str, float]:
    names = ("tbm", "bcl_height", "bcl_pressure", "temperature_deficit", "transition_height",
             "transition_pressure", "transition_temperature", "sensible_heat_deficit",
             "latent_heat_deficit", "energy_advantage")
    output = {name: np.nan for name in names}
    if not valid(np.asarray([temperature_2m, surface_pressure, humidity_2m, height_2m]), missing).all():
        return output
    complete = valid(temperature, missing) & valid(pressure, missing) & valid(humidity, missing) & valid(height, missing)
    complete &= pressure < surface_pressure
    pressure = np.concatenate(([surface_pressure], pressure[complete]))
    temperature = np.concatenate(([temperature_2m], temperature[complete]))
    humidity = np.concatenate(([humidity_2m], humidity[complete]))
    height = np.concatenate(([height_2m], height[complete]))
    if pressure.size < 2:
        return output
    potential_temperature = temperature * (1e5 / pressure) ** R_CP
    qbar = humidity.copy()
    qbar[1:] = (humidity[1:] * np.log(pressure[1:]) + humidity[:-1] * np.log(pressure[:-1])) / np.log(pressure[1:] * pressure[:-1])
    dpressure = np.empty_like(pressure)
    dpressure[0] = 1.0
    dpressure[1:] = pressure[:-1] - pressure[1:]
    qmass = qbar * dpressure / GRAVITY
    density_mass = dpressure / GRAVITY
    qmix = np.cumsum(qmass) / np.cumsum(density_mass)
    qdef = saturation_specific_humidity(pressure, temperature) - qmix
    qdef[height >= 10000.0] = -1.0
    unsaturated = np.flatnonzero(qdef > 0)
    saturated = np.flatnonzero(qdef <= 0)
    if len(unsaturated) == 0:
        pot2m = temperature_2m * (1e5 / surface_pressure) ** R_CP * (1.0 + 0.61 * qmix[0])
        output.update(tbm=pot2m, bcl_height=height_2m, bcl_pressure=surface_pressure, temperature_deficit=0.0,
                      sensible_heat_deficit=0.0, latent_heat_deficit=0.0)
        return output
    i_unsat, i_sat = unsaturated[-1], saturated[0] if len(saturated) else -1
    if i_sat > 0 and i_unsat > i_sat:
        i_unsat = i_sat - 1
    if i_sat == 0:
        selected = -1
        for start in range(1, pressure.size):
            if (surface_pressure - pressure[start]) / 100.0 > 100.0:
                break
            matches = np.flatnonzero(qdef[start:] <= 0)
            if len(matches) and matches[0] != 0:
                selected = start + matches[0]
                break
        if selected >= 0:
            i_sat, i_unsat = selected, selected - 1
        else:
            i_unsat = -1
    if i_unsat < 0:
        pot2m = temperature_2m * (1e5 / surface_pressure) ** R_CP * (1.0 + 0.61 * qmix[0])
        output.update(tbm=pot2m, bcl_height=height_2m, bcl_pressure=surface_pressure, temperature_deficit=0.0,
                      sensible_heat_deficit=0.0, latent_heat_deficit=0.0)
        return output
    if i_sat < 0:
        return output
    bcl_pressure = np.exp(_line_at_zero(qdef[i_sat], np.log(pressure[i_sat]), qdef[i_unsat], np.log(pressure[i_unsat])))
    bcl_height = _line_at_zero(qdef[i_sat], height[i_sat], qdef[i_unsat], height[i_unsat])
    qbcl = _line_at_zero(qdef[i_sat], qmix[i_sat], qdef[i_unsat], qmix[i_unsat])
    tbm = _line_at_zero(qdef[i_sat], temperature[i_sat], qdef[i_unsat], temperature[i_unsat]) * (1e5 / bcl_pressure) ** R_CP
    pot2m = temperature_2m * (1e5 / surface_pressure) ** R_CP * (1.0 + 0.61 * qbcl)
    deficit = max(tbm - pot2m, 0.0)
    output.update(tbm=tbm, bcl_height=bcl_height, bcl_pressure=bcl_pressure, temperature_deficit=deficit)
    if deficit <= 0.0:
        output.update(sensible_heat_deficit=0.0, latent_heat_deficit=0.0)
        return output
    pot_diff = pot2m - potential_temperature
    buoyant, nonbuoyant = np.flatnonzero(pot_diff > 0), np.flatnonzero(pot_diff <= 0)
    if not len(nonbuoyant):
        return output
    i_buoy = buoyant[np.argmin(pressure[buoyant])] if len(buoyant) else -1
    i_nobuoy = nonbuoyant[np.argmax(pressure[nonbuoyant])]
    if i_nobuoy == 0:
        i_nobuoy, i_buoy = 1, 0
    if i_buoy < 0:
        return output
    pbl_pressure = np.exp(_line_at_zero(pot_diff[i_nobuoy], np.log(pressure[i_nobuoy]),
                                        pot_diff[i_buoy], np.log(pressure[i_buoy])))
    pbl_qdef = _line_at_zero(pot_diff[i_nobuoy], qdef[i_nobuoy], pot_diff[i_buoy], qdef[i_buoy])
    if pbl_pressure > surface_pressure:
        pbl_pressure = surface_pressure - (surface_pressure - pressure[1]) / 2.0

    # This is the layer-integral construction in hcfcalc, retained deliberately
    # because it differs from integrating only to the diagnosed mixed-layer top.
    xaxis1 = np.r_[pressure[1:], np.nan]
    itop_candidates = np.flatnonzero(xaxis1 > bcl_pressure)
    if not len(itop_candidates):
        return output
    itop = itop_candidates[0]
    cp_g, lv_g = CP / GRAVITY, LV / GRAVITY
    total = cp_g * tbm * (surface_pressure - bcl_pressure)
    if itop == 0:
        integral = below = 0.0
        between = cp_g * 0.5 * (potential_temperature[0] + tbm) * (pressure[0] - bcl_pressure)
    else:
        between = cp_g * 0.5 * (xaxis1[itop] * 0.0 + potential_temperature[itop + 1] + tbm) * (xaxis1[itop] - bcl_pressure)
        integral = np.array([
            np.sum(cp_g * 0.5 * (potential_temperature[z : itop + 1] + potential_temperature[z + 1 : itop + 2])
                   * (pressure[z : itop + 1] - pressure[z + 1 : itop + 2]))
            for z in range(itop + 1)
        ])
        below = np.r_[0.0, [cp_g * potential_temperature[z + 1] * (pressure[0] - pressure[z + 1]) for z in range(itop + 1)]]
    # Mixed-layer version of the same integral.
    mixed_candidates = np.flatnonzero((xaxis1 > bcl_pressure) & (pressure < pbl_pressure))
    ibot = mixed_candidates[-1] if len(mixed_candidates) else itop
    if itop == ibot:
        between0 = cp_g * 0.5 * (pot2m + tbm) * (pbl_pressure - bcl_pressure)
        below0 = cp_g * pot2m * (surface_pressure - pbl_pressure)
        between0 = max(between0, 0.0)
        integral0 = 0.0
    else:
        between0 = cp_g * 0.5 * (potential_temperature[itop + 1] + tbm) * (pressure[itop + 1] - bcl_pressure)
        integral0 = np.sum(cp_g * 0.5 * (potential_temperature[ibot : itop + 1] + potential_temperature[ibot + 1 : itop + 2])
                           * (pressure[ibot : itop + 1] - pressure[ibot + 1 : itop + 2]))
        between0 += cp_g * 0.5 * (potential_temperature[ibot] + pot2m) * (pbl_pressure - pressure[ibot])
        below0 = cp_g * pot2m * (surface_pressure - pbl_pressure)
    shdef_m = total - integral0 - between0 - below0
    pbl_qdef = max(pbl_qdef, 1e-5)
    lhdef_m = lv_g * pbl_qdef * (dpressure[0] if surface_pressure - pbl_pressure <= 0 else surface_pressure - pbl_pressure)
    output.update(sensible_heat_deficit=shdef_m, latent_heat_deficit=lhdef_m)
    if lhdef_m > 0 and shdef_m > 0:
        output["energy_advantage"] = np.degrees(np.arctan2(lhdef_m, shdef_m))
    if itop == 0:
        integral_levels = np.zeros_like(pressure)
        below_levels = np.zeros_like(pressure)
        between = cp_g * 0.5 * (potential_temperature[0] + tbm) * (pressure[0] - bcl_pressure)
    else:
        between = cp_g * 0.5 * (potential_temperature[itop + 1] + tbm) * (pressure[itop + 1] - bcl_pressure)
        integral_levels = np.zeros_like(pressure)
        below_levels = np.zeros_like(pressure)
        for level in range(itop + 1):
            integral_levels[level] = np.sum(
                cp_g * 0.5 * (potential_temperature[level : itop + 1] + potential_temperature[level + 1 : itop + 2])
                * (pressure[level : itop + 1] - pressure[level + 1 : itop + 2])
            )
            if level + 1 < pressure.size:
                below_levels[level + 1] = cp_g * potential_temperature[level + 1] * (pressure[0] - pressure[level + 1])
    layer_shdef = total - integral_levels - between - below_levels
    layer_shdef[pressure < bcl_pressure] = 0.0
    layer_lhdef = np.full_like(pressure, np.nan)
    layer_lhdef[qdef > 0] = lv_g * qdef[qdef > 0] * dpressure[qdef > 0]
    layer_lhdef[pressure < bcl_pressure] = 0.0
    usable = np.isfinite(layer_shdef) & np.isfinite(layer_lhdef) & ((layer_shdef != 0) | (layer_lhdef != 0))
    energy_angle = np.full_like(pressure, np.nan)
    energy_angle[usable] = np.degrees(np.arctan2(layer_lhdef[usable], layer_shdef[usable]))
    if np.isfinite(energy_angle).any() and not (np.all(np.isnan(energy_angle) | (energy_angle < 45.0))
                                               or np.all(np.isnan(energy_angle) | (energy_angle > 45.0))):
        before = np.flatnonzero(np.isfinite(energy_angle) & (energy_angle <= 45.0))
        after = np.flatnonzero(np.isfinite(energy_angle) & (energy_angle > 45.0))
        if len(before) and len(after):
            ibefore = before[np.argmax(height[before])]
            iafter = after[np.argmin(height[after])]
            angle_before, angle_after = energy_angle[ibefore] - 45.0, energy_angle[iafter] - 45.0
            output["transition_pressure"] = np.exp(_line_at_zero(
                angle_after, np.log(pressure[iafter]), angle_before, np.log(pressure[ibefore])
            ))
            output["transition_temperature"] = _line_at_zero(
                angle_after, potential_temperature[iafter], angle_before, potential_temperature[ibefore]
            )
            output["transition_height"] = _line_at_zero(
                angle_after, height[iafter], angle_before, height[ibefore]
            )
    return output


def heated_condensation_framework(
    temperature: object, pressure: object, humidity: object, height: object,
    temperature_2m: object, surface_pressure: object, humidity_2m: object, height_2m: object = 2.0, *,
    missing: float | None = None,
) -> dict[str, np.ndarray | float]:
    """Diagnose Heated Condensation Framework thresholds and energy deficits.

    Profile arrays are ``(level, ...)`` in K, Pa, kg kg-1, m; surface arrays
    use trailing shape ``...``.  Outputs are TBM [K], BCL height [m], BCL
    pressure [Pa], temperature deficit [K], transition diagnostics, energy
    deficits [J m-2], and energy advantage [degrees].  NaN denotes missing
    by default, including undefined transitions.
    """
    temperature, pressure, humidity, height = (array(item) for item in (temperature, pressure, humidity, height))
    if temperature.shape != pressure.shape or temperature.shape != humidity.shape or temperature.shape != height.shape or temperature.ndim < 1:
        raise ValueError("profile inputs must share shape (level, ...)")
    trailing = temperature.shape[1:]
    surface = np.broadcast_arrays(np.asarray(temperature_2m, dtype=float), np.asarray(surface_pressure, dtype=float),
                                  np.asarray(humidity_2m, dtype=float), np.asarray(height_2m, dtype=float))
    if any(item.shape != trailing for item in surface):
        raise ValueError("surface inputs must broadcast to profile trailing dimensions")
    names = ("tbm", "bcl_height", "bcl_pressure", "temperature_deficit", "transition_height",
             "transition_pressure", "transition_temperature", "sensible_heat_deficit",
             "latent_heat_deficit", "energy_advantage")
    results = {name: fill(trailing, missing) for name in names}
    for index in np.ndindex(trailing or (1,)):
        actual = () if not trailing else index
        values = _single_hcf(temperature[(slice(None),) + actual], pressure[(slice(None),) + actual],
                             humidity[(slice(None),) + actual], height[(slice(None),) + actual],
                             *(item[actual] for item in surface), missing)
        for name, value in values.items():
            if np.isfinite(value):
                results[name][actual] = value
    return {name: float(value) if value.ndim == 0 else value for name, value in results.items()}
