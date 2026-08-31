"""Parity coverage against the published static-Fortran sample output."""

from pathlib import Path
import shutil
import subprocess

import numpy as np
import pytest

import coupling_metrics as cm


ROOT = Path(__file__).parents[1] / "examples" / "Sample_Obs"


def sample_inputs():
    fluxes = np.loadtxt(ROOT / "Sample_fluxes.txt", delimiter=",")
    raw = np.loadtxt(ROOT / "Sample_profile.txt", delimiter=",").reshape(23, 7, 7)
    return fluxes, raw[:, :, 3].T, raw[:, :, 4].T, raw[:, :, 5].T, raw[:, :, 6].T


def test_ctp_hilow_matches_fortran_sample():
    fluxes, pressure, _, temperature, humidity = sample_inputs()
    ctp, hilow = cm.convective_triggering_potential(
        temperature.T, humidity.T, pressure.T, fluxes[:, 2], fluxes[:, 3], fluxes[:, 0] * 100
    )
    np.testing.assert_allclose(ctp, [-16.0931, 74.1086, 17.6704, -33.4750, 74.8950, 60.9861, 3.7394], atol=0.01)
    np.testing.assert_allclose(hilow, [18.9818, 21.6266, 24.2001, 26.0445, 28.6534, 19.8206, 7.2752], atol=0.01)


def test_mixing_variants_and_centered_difference():
    fluxes, _, _, _, _ = sample_inputs()
    kwargs = (fluxes[:, 2], fluxes[:, 0] * 100, fluxes[:, 3], fluxes[:, 6] * 1000, fluxes[:, 4], fluxes[:, 5], 8 * 3600)
    result = cm.mixing_diagram(*kwargs, steps_per_day=7, include_lcl_deficit=True)
    np.testing.assert_allclose(result["shf_ent"][1:], [-19.4999, 34.4070, 239.9362, 65.8231, -136.3584, -78.1185], atol=0.01)
    np.testing.assert_allclose(result["lhf_ent"][1:], [-28.3860, -92.1257, -610.8120, -274.7364, -80.6536, 61.2443], atol=0.01)
    np.testing.assert_allclose(result["evaporative_fraction"], [0.8069], atol=1e-4)
    assert np.isnan(result["shf_ent"][0])
    assert np.isnan(cm.mixing_diagram_step(*kwargs)["shf_ent"][-1])
    direct = cm.mixing_diagram_with_advection(*kwargs)
    np.testing.assert_allclose(direct["shf_tot"], cm.mixing_diagram(*kwargs)["shf_tot"], equal_nan=True)
    np.testing.assert_allclose(cm.centered_difference([0, 1, 4, 9], [0, 1, 2, 3], endpoints=True), [1, 2, 4, 5])


def test_hcf_thresholds_match_fortran_sample():
    fluxes, pressure, height, temperature, humidity = sample_inputs()
    result = cm.heated_condensation_framework(
        temperature.T, pressure.T, humidity.T, height.T,
        fluxes[:, 2], fluxes[:, 0] * 100, fluxes[:, 3], fluxes[:, 1],
    )
    np.testing.assert_allclose(result["temperature_deficit"], [34.1612, 35.8459, 30.7975, 25.8846, 21.4538, 24.4313, 12.2271], atol=0.001)
    np.testing.assert_allclose(result["tbm"], [322.1072, 324.7130, 324.9298, 325.9680, 324.1628, 325.2719, 307.8631], atol=0.001)
    np.testing.assert_allclose(result["bcl_height"], np.array([5.8077, 6.4680, 6.5666, 6.5737, 6.3719, 6.5068, 3.1048]) * 1000, atol=0.2)
    np.testing.assert_allclose(result["bcl_pressure"], np.array([500.7880, 459.4805, 454.6483, 455.5745, 467.7750, 459.1787, 702.3166]) * 100, atol=2)


def test_rh_tendency_matches_fortran_sample():
    fluxes, pressure, height, temperature, humidity = sample_inputs()
    result = cm.relative_humidity_tendency(
        pressure, height, temperature, humidity, fluxes[:, 6] * 1000, fluxes[:, 4], fluxes[:, 5], 8 * 3600
    )
    np.testing.assert_allclose(result["ef"][1:], [0.5784, 0.6114, 0.7399, 0.8150, 0.9603, 4.6721], atol=1e-4)
    np.testing.assert_allclose(result["ne"][1:], [0.4677, -2.8519, -2.6712, -2.4069, 0.6249, -12.2007], atol=0.001)
    np.testing.assert_allclose(result["drh_estimate"][1:], [1.1644, -2.0364, 0.2052, 1.4465, 1.5165, 3.8092], atol=0.001)


def test_terrestrial_index_and_soil_memory_match_fortran_sample():
    tcp = np.loadtxt(ROOT / "Sample_tcp.csv", delimiter=",")
    np.testing.assert_allclose(cm.terrestrial_coupling_index(tcp[:, 0], tcp[:, 1], missing=-99999), -2.87363052, atol=1e-5)
    np.testing.assert_allclose(cm.terrestrial_coupling_index(tcp[:, 0], tcp[:, 2], missing=-99999), 2.40600610, atol=1e-5)
    soil = np.loadtxt(ROOT / "Sample_soilm.txt", delimiter=",")
    expected_days = [4.25, 3.875, 6.875, 22.291666, 9.916667, 7.791667, 2.583333, 10.666667,
                     3.333333, 3.958333, 3.541667, 4.208333, 3.291667, 4.416667, 3.833333, 3.875]
    np.testing.assert_allclose(cm.soil_moisture_memory(soil) / 24, expected_days, atol=1e-5)


def test_numeric_missing_values_are_preserved():
    missing = -99999.0
    ctp, hilow = cm.convective_triggering_potential(
        [missing, missing], [missing, missing], [missing, missing], 290, 0.01, 100000, missing=missing
    )
    assert ctp == missing
    assert hilow == missing


def test_original_fortran_sample_runs_when_gfortran_is_available(tmp_path):
    """Compile the untouched static sources; fixed checks above compare its published output."""
    compiler = shutil.which("gfortran")
    if compiler is None:
        pytest.skip("gfortran is not installed")
    for input_file in ("Program_run_sample.f90", "Sample_fluxes.txt", "Sample_profile.txt", "Sample_soilm.txt", "Sample_tcp.csv"):
        shutil.copy(ROOT / input_file, tmp_path / input_file)
    source_root = ROOT.parents[1]
    modules = [
        source_root / "convect_trigger_pot/static/ctp_hilow.f90",
        source_root / "rh_tendency/static/rh_tendency.f90",
        source_root / "heated_condensation/static/hcfcalc.f90",
        source_root / "mixing_diagram/static/mixing_diagram.f90",
        source_root / "soil_moisture_memory/static/soil_moisture_memory.f90",
        source_root / "terrestrial_coupling_index/static/terrestrial_coupling.f90",
    ]
    flags = [compiler, "-O0", "-ffree-line-length-none"]
    for module in modules:
        subprocess.run([*flags, "-c", str(module)], cwd=tmp_path, check=True, capture_output=True, text=True)
    subprocess.run([*flags, "Program_run_sample.f90", *map(str, tmp_path.glob("*.o")), "-o", "sample.exe"],
                   cwd=tmp_path, check=True, capture_output=True, text=True)
    completed = subprocess.run([str(tmp_path / "sample.exe")], cwd=tmp_path, check=True, capture_output=True, text=True)
    assert "Convective Triggering Potential" in completed.stdout
