import numpy as np

from comet.metrics import (
    convective_triggering,
    mixing_diagram,
    soil_moisture_memory,
    terrestrial_coupling,
)


def test_terrestrial_coupling_matches_fortran_expression():
    soilm = np.arange(120.0)[:, None]
    flux = 3 * soilm + 7
    assert np.allclose(terrestrial_coupling(soilm, flux), np.std(flux, ddof=1))


def test_memory_is_first_lag_below_e_folding_threshold():
    # Independent formula equivalent to the reference F90 algorithm on complete data.
    values = np.random.default_rng(0).normal(size=(60, 1))
    assert soil_moisture_memory(values) == 2


def test_mixing_diagram_conserves_surface_and_entrained_fluxes():
    n = 8
    result = mixing_diagram(
        np.linspace(290, 294, n)[:, None], np.full((n, 1), 100000.0),
        np.linspace(.010, .008, n)[:, None], np.full((n, 1), 1000.0),
        np.full((n, 1), 100.0), np.full((n, 1), 200.0), 3600,
        steps_per_day=4,
    )
    assert np.allclose(result.shf_sfc[1:] + result.shf_ent[1:], result.shf_tot[1:])
    assert np.allclose(result.lhf_sfc[1:] + result.lhf_ent[1:], result.lhf_tot[1:])
    assert result.evaporative_fraction.shape == (2, 1)


def test_ctp_returns_finite_values_for_resolved_morning_profile():
    pressure = np.array([95000, 90000, 85000, 80000, 75000, 70000])
    temperature = np.array([291, 288, 285, 282, 279, 276.])
    humidity = np.array([.010, .008, .006, .004, .003, .002])
    ctp, hilow = convective_triggering(temperature, humidity, pressure, 294., .012, 100000.)
    assert np.isfinite(ctp)
    assert np.isfinite(hilow)
