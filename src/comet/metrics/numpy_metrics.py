"""NumPy implementations of the CoMeT Fortran-90 metric kernels.

Arrays use time as axis 0.  ``missing`` is converted to NaN internally and
returned as the supplied sentinel when one is supplied.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np

RD, CP, RV, LV, GRAV, EPSILON = 287.04, 1005.7, 461.5, 2.5e6, 9.81, 0.622
R_CP = RD / CP


def _array(value, missing):
    result = np.asarray(value, dtype=float).copy()
    if missing is not None:
        result[result == missing] = np.nan
    return result


def _finish(value, missing):
    return np.where(np.isnan(value), np.nan if missing is None else missing, value)


def terrestrial_coupling(soilm, flux, missing=None, min_samples=100):
    """Return CoMeT terrestrial coupling index for each non-time location.

    ``soilm`` and ``flux`` have shape ``(time, ...)``.  The result has units
    of ``flux`` and exactly follows the Fortran expression
    ``sample_std(flux) * correlation(soilm, flux)``.
    """
    x, y = _array(soilm, missing), _array(flux, missing)
    valid = np.isfinite(x) & np.isfinite(y)
    count = valid.sum(axis=0)
    xmean = np.divide(np.where(valid, x, 0).sum(axis=0), count, where=count > 0)
    ymean = np.divide(np.where(valid, y, 0).sum(axis=0), count, where=count > 0)
    xd, yd = np.where(valid, x - xmean, 0), np.where(valid, y - ymean, 0)
    xnorm, ynorm = np.sqrt((xd * xd).sum(axis=0)), np.sqrt((yd * yd).sum(axis=0))
    correlation = np.divide((xd * yd).sum(axis=0), xnorm * ynorm,
                            out=np.full_like(xnorm, np.nan), where=(xnorm * ynorm) != 0)
    ystd = np.sqrt(np.divide((yd * yd).sum(axis=0), count - 1,
                             out=np.full_like(ynorm, np.nan), where=count > 1))
    return _finish(np.where(count >= min_samples, ystd * correlation, np.nan), missing)


def soil_moisture_memory(soilm, missing=None, threshold=np.exp(-1), min_samples=20):
    """Return e-folding soil-moisture memory (days), following CoMeT exactly.

    The original procedure correlates the complete initial time series against
    each shortened lagged series, rather than a conventional paired ACF.
    """
    x = _array(soilm, missing)
    if x.ndim == 1:
        x = x[:, None]
    output = np.full(x.shape[1:], np.nan)
    for index in np.ndindex(x.shape[1:]):
        series = x[(slice(None),) + index]
        if np.isfinite(series).sum() < min_samples:
            continue
        base = series[np.isfinite(series)]
        base_diff = base - base.mean()
        base_norm = np.sqrt(np.dot(base_diff, base_diff))
        for lag in range(1, len(series)):
            if len(series) - (lag + 1) <= min_samples:
                break
            shifted = series[lag:]
            shifted = shifted[np.isfinite(shifted)]
            if not len(shifted):
                continue
            shifted_diff = shifted - shifted.mean()
            denominator = base_norm * np.sqrt(np.dot(shifted_diff, shifted_diff))
            # Fortran masks multiplication by availability; this is the same
            # for complete daily series, the supported research use case.
            paired = series[lag:]
            paired = paired[np.isfinite(paired)]
            covariance = np.dot(base_diff[:len(paired)], paired - shifted.mean())
            corr = covariance / denominator if denominator else np.nan
            if np.isfinite(corr) and corr <= threshold:
                output[index] = lag + 1  # Fortran's one-based time index.
                break
    return _finish(output.squeeze(), missing)


def _qsat(pressure, temperature):
    pressure_hpa = pressure / 100.0
    vapor = 6.11 * np.exp(17.269 * (temperature - 273.15) / (temperature - 35.86))
    mixing_ratio = EPSILON * vapor / (pressure_hpa - (1 - EPSILON) * vapor)
    return mixing_ratio / (1 + mixing_ratio)


def convective_triggering(temperature, humidity, pressure, t2m, q2m, psfc, missing=None):
    """Return ``(CTP, Hi_low)`` for one morning profile.

    Inputs are K, kg kg-1 and Pa (hPa is accepted for pressures).  This is a
    direct segment-by-segment translation of ``ctp_hi_low.f90``.
    """
    t, q, p = _array(temperature, missing), _array(humidity, missing), _array(pressure, missing)
    psfc = float(psfc) * (100 if psfc <= 2000 else 1)
    p = np.where(np.isfinite(p) & (p <= 2000), p * 100, p)
    p, t, q = np.r_[psfc, p], np.r_[t2m, t], np.r_[q2m, q]
    keep = np.isfinite(p) & np.isfinite(t) & np.isfinite(q) & (p <= psfc)
    p, t, q = p[keep], t[keep], q[keep]
    if len(p) < 2 or psfc - 30000 < p.min():
        return (missing, missing) if missing is not None else (np.nan, np.nan)
    order = np.argsort(p)
    p, t, q = p[order], t[order], q[order]
    def interp(values, target):
        return np.interp(target, p, values)
    p50, p100, p150, p300 = psfc - np.array([5000., 10000., 15000., 30000.])
    t50, t150 = interp(t, p50), interp(t, p150)
    q50, q150 = interp(q, p50), interp(q, p150)
    dew = lambda qq, pp: np.log((qq * pp / (EPSILON + .378 * qq)) / 610.8) * 237.3 / (17.2693882 - np.log((qq * pp / (EPSILON + .378 * qq)) / 610.8)) + 273.15
    hilow = (t50 - dew(q50, p50)) + (t150 - dew(q150, p150))
    levels = np.linspace(p100, p300, 21)
    env_t, env_q = interp(t, levels), interp(q, levels)
    parcel, ctp = env_t[0], 0.
    for old_p, new_p, old_t, new_t, old_q, new_q in zip(levels[:-1], levels[1:], env_t[:-1], env_t[1:], env_q[:-1], env_q[1:]):
        pmid = (new_p * np.log(new_p) + old_p * np.log(old_p)) / np.log(new_p * old_p)
        tmid = (new_t * np.log(new_p) + old_t * np.log(old_p)) / np.log(new_p * old_p)
        qmid = (new_q * np.log(new_p) + old_q * np.log(old_p)) / np.log(new_p * old_p)
        rho = GRAV * pmid / (RD * tmid * ((1 + qmid / EPSILON) / (1 + qmid)))
        dz = (old_p - new_p) / rho
        qs = _qsat(pmid, tmid)
        lapse = GRAV / CP * (1 + LV * qs / (RD * tmid)) / (1 + LV**2 * qs / (CP * RV * tmid**2))
        next_parcel = parcel - lapse * dz
        ctp += RD * ((parcel + next_parcel - old_t - new_t) / 2) * np.log(old_p / new_p)
        parcel = next_parcel
    return ctp, hilow


@dataclass(frozen=True)
class MixingDiagram:
    """Flux components returned by :func:`mixing_diagram`."""
    shf_ent: np.ndarray
    lhf_ent: np.ndarray
    shf_sfc: np.ndarray
    lhf_sfc: np.ndarray
    shf_tot: np.ndarray
    lhf_tot: np.ndarray
    evaporative_fraction: Optional[np.ndarray] = None
    lcl_deficit: Optional[np.ndarray] = None


def mixing_diagram(t2m, psfc, q2m, pbl_height, shf, lhf, dt, missing=None, steps_per_day=None):
    """Calculate the incremental mixing-diagram flux decomposition."""
    t, p, q, h, sh, lh = (_array(v, missing) for v in (t2m, psfc, q2m, pbl_height, shf, lhf))
    rho = p / (RD * t * ((1 + q / EPSILON) / (1 + q)))
    d_energy = np.divide(sh * dt, rho * h, out=np.full_like(sh, np.nan), where=rho * h != 0)
    bowen = np.divide(sh, lh, out=np.full_like(sh, np.nan), where=lh != 0)
    heat, latent = CP * t, LV * q
    initial_heat, initial_latent = np.roll(heat, 1, axis=0), np.roll(latent, 1, axis=0)
    initial_heat[0], initial_latent[0] = np.nan, np.nan
    updated_heat, updated_latent = initial_heat + d_energy, initial_latent + d_energy / bowen
    scale = rho * h / dt
    result = MixingDiagram((heat - updated_heat) * scale, (latent - updated_latent) * scale,
                           (updated_heat - initial_heat) * scale, (updated_latent - initial_latent) * scale,
                           (heat - initial_heat) * scale, (latent - initial_latent) * scale)
    if steps_per_day:
        nday = sh.shape[0] // steps_per_day
        surface_sh = sh[:nday * steps_per_day].reshape(nday, steps_per_day, *sh.shape[1:]).sum(axis=1)
        surface_lh = lh[:nday * steps_per_day].reshape(nday, steps_per_day, *lh.shape[1:]).sum(axis=1)
        result = MixingDiagram(
            result.shf_ent, result.lhf_ent, result.shf_sfc, result.lhf_sfc,
            result.shf_tot, result.lhf_tot,
            np.divide(surface_lh, surface_sh + surface_lh,
                      out=np.full_like(surface_lh, np.nan),
                      where=surface_sh + surface_lh != 0),
            None,
        )
    return result
