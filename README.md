# Coupling Metrics

`coupling_metrics` is a NumPy-only Python port of the six land-atmosphere
coupling metrics in this repository.  The original Fortran 90 sources are
preserved unchanged in their existing directories for provenance and direct
comparison.

## Install and use

From a checkout:

```bash
python -m pip install -e .
python examples/python_sample.py
```

All public functions are available directly from the package:

```python
import coupling_metrics as cm

ctp, hilow = cm.convective_triggering_potential(
    temperature_profile, humidity_profile, pressure_profile,
    temperature_2m, humidity_2m, surface_pressure,
)
tcp = cm.terrestrial_coupling_index(soil_moisture, latent_heat_flux)
```

Arrays use `float` values and **NaN is missing by default**.  To process an
NCL/Fortran-style numeric fill value, pass it explicitly, for example
`missing=-99999.0`; returned unavailable values use the same fill value.
All time-series APIs use time as axis 0.  Remaining dimensions are independent
locations, levels, depths, or ensembles and are retained in the output.

## Metrics and API

| Metric | Function | Inputs | Return |
| --- | --- | --- | --- |
| Convective Triggering Potential / CTP-HiLow | `convective_triggering_potential` | profiles `(level, ...)`: temperature [K], specific humidity [kg kg-1], pressure [Pa; all-hPa profiles accepted]; 2-m temperature/humidity and surface pressure | `(ctp, hilow)`, both K |
| Mixing diagram | `mixing_diagram` | `(time, ...)`: 2-m temperature [K], pressure [Pa], humidity [kg kg-1], PBL height [m], sensible/latent heat [W m-2], `dt` [s] | dictionary containing surface, entrainment, and total sensible/latent fluxes [W m-2] |
| Incremental mixing diagram | `mixing_diagram_step` | Same as `mixing_diagram` | same dictionary; final time is missing because it uses the next state |
| Legacy “with advection” variant | `mixing_diagram_with_advection` | Same as `mixing_diagram` | same six fluxes; the legacy source does not calculate an advection term |
| Centered difference helper | `centered_difference` | one-dimensional quantity and coordinate arrays | derivative; endpoints are missing unless `endpoints=True` |
| Terrestrial Coupling Index | `terrestrial_coupling_index` | soil moisture and dependent flux `(time, ...)` | coupling parameter in the flux's units |
| Statistical Soil Moisture Memory | `soil_moisture_memory` | soil moisture `(time, ...)` | first lag index below the e-folding correlation threshold |
| Heated Condensation Framework | `heated_condensation_framework` | atmospheric profiles `(level, ...)` [K, Pa, kg kg-1, m] and 2-m/surface state | dictionary of TBM [K], BCL height [m], BCL pressure [Pa], deficit [K], and energy diagnostics |
| Relative Humidity Tendency | `relative_humidity_tendency` | profiles `(time, level)` [Pa, m, K, kg kg-1], PBL height [m], fluxes [W m-2], `dt` [s] | dictionary: `ef`, `ne`, component terms, and `drh_estimate` [% h-1] |

`mixing_diagram(..., steps_per_day=N)` additionally returns daily
`evaporative_fraction`; `include_lcl_deficit=True` returns
`lcl_deficit` [m].  The mixing and RH routines intentionally preserve the
legacy staggered-time behavior: their first sample is missing.

`soil_moisture_memory` returns a number of **samples**, not intrinsically
days.  Use `variant="static"` (default) to retain the original 20-sample
guard, or `variant="portable"` for the NCL-portable loop behavior.

## Bundled sample workflow

`examples/python_sample.py` loads the provided observation inputs, computes
all six metrics, and prints the CTP/HiLow, TCI, memory, HCF threshold, mixing,
and RH-tendency outputs.  The sample soil-memory data are hourly, so the
example divides memory lags by 24 to print days.  Its flux fill value is
`-99999.0`, which is explicitly passed to the TCI calculation.

## Numerical compatibility

The port follows the static Fortran routines and their documented portable
equivalents, including their constants, pressure interpolation, pressure
auto-conversion for CTP, and nonstandard legacy details such as `HiLow`'s
two-term sum.  The test suite compares all six public metrics against the
bundled Fortran sample outputs.  When `gfortran` is installed, the suite also
compiles and runs the original sample program in a temporary directory.
