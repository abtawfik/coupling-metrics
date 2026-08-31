"""Run every Python coupling metric on the repository's bundled observations."""

from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import coupling_metrics as cm


ROOT = Path(__file__).resolve().parent / "Sample_Obs"
fluxes = np.loadtxt(ROOT / "Sample_fluxes.txt", delimiter=",")
profile = np.loadtxt(ROOT / "Sample_profile.txt", delimiter=",").reshape(23, 7, 7)
pressure, height = profile[:, :, 3].T, profile[:, :, 4].T
temperature, humidity = profile[:, :, 5].T, profile[:, :, 6].T

ctp, hilow = cm.convective_triggering_potential(
    temperature.T, humidity.T, pressure.T, fluxes[:, 2], fluxes[:, 3], fluxes[:, 0] * 100
)
mixing = cm.mixing_diagram(
    fluxes[:, 2], fluxes[:, 0] * 100, fluxes[:, 3], fluxes[:, 6] * 1000,
    fluxes[:, 4], fluxes[:, 5], 8 * 3600, steps_per_day=7, include_lcl_deficit=True,
)
hcf = cm.heated_condensation_framework(
    temperature.T, pressure.T, humidity.T, height.T,
    fluxes[:, 2], fluxes[:, 0] * 100, fluxes[:, 3], fluxes[:, 1],
)
rh = cm.relative_humidity_tendency(
    pressure, height, temperature, humidity, fluxes[:, 6] * 1000, fluxes[:, 4], fluxes[:, 5], 8 * 3600
)
tcp_input = np.loadtxt(ROOT / "Sample_tcp.csv", delimiter=",")
soil = np.loadtxt(ROOT / "Sample_soilm.txt", delimiter=",")

print("CTP:", np.round(ctp, 3))
print("HiLow:", np.round(hilow, 3))
print("HCF temperature deficit:", np.round(hcf["temperature_deficit"], 3))
print("Mixing SH entrainment:", np.round(mixing["shf_ent"], 3))
print("RH estimate (%/hr):", np.round(rh["drh_estimate"], 3))
print("TCI (sensible, latent):", cm.terrestrial_coupling_index(tcp_input[:, 0], tcp_input[:, 1], missing=-99999),
      cm.terrestrial_coupling_index(tcp_input[:, 0], tcp_input[:, 2], missing=-99999))
print("Soil memory (days):", np.round(cm.soil_moisture_memory(soil) / 24, 3))
