#Coupling Metrics Toolkit (CoMeT)
Contains several fortran 90 subroutines used to calculate various land-atmosphere coupling metrics.
For more information about each metric and use of the modules go to www.coupling-metrics.com

## NumPy API

The modern Python kernels live in `src/comet/metrics/numpy_metrics.py` and
require only NumPy.  Time is always the first array axis; values may be
arbitrary additional spatial dimensions.  Use `missing=<sentinel>` for files
that encode missing observations as a numeric sentinel (otherwise use NaN).

```python
from comet.metrics import convective_triggering, soil_moisture_memory, terrestrial_coupling

# Inputs: K, kg kg-1, Pa.  Pressure in hPa is also accepted by CTP.
ctp, hi_low = convective_triggering(t_profile, q_profile, pressure, t2m, q2m, psfc)

# Inputs: (time, location); output has one value per location.
memory_days = soil_moisture_memory(soil_moisture)
tci = terrestrial_coupling(soil_moisture, latent_heat_flux)
```

`mixing_diagram` accepts 2-m temperature, pressure, specific humidity, PBL
height, sensible heat flux, latent heat flux, and the interval in seconds.  It
returns surface, entrainment, and total sensible/latent heat components in
W m-2; with `steps_per_day`, it also returns daily evaporative fraction.

General use:
The modules available are meant to facilitate use of the most common land-atmosphere coupling metrics for research purposes. The modules are currently written in Fortran 90 and are individually packaged.  The most common use is to take a given module and create a library that is usable in the desired programming language.  For example if you are using the NCAR Common Langauge (NCL) then you could perform the following actions with the files in the */ncl_portable/ folder

> WRAPIT ctp_hilow.stub ctp_hilow.f90

This will create a file called ctp_hilow.so.  This shared object file can then be called from within your NCL script by adding lines like these:

> external CTPHiLow "ctp_hilow.so"

> CTP    =  new( 1, float )

> HILOW  =  new( 1, float )

> CTPHiLow::ctp_hi_low( nlev, t, q, p, t2m , q2m , psfc, CTP, HILOW , missing )

Note that you have to instantiate the output variables before you can call the routine in NCL.  A similar process can be performed in python where you create a shared object using the <b>f2py</b> command using files from the */ncl_portable/ directory.


Below is a brief description of each metric:

<b>1) Convective Triggering Potential (aka CTP-HIlow or just CTP)</b>

Evaluates morning atmospheric profiles to determine whether dry or wet soils are more likely to trigger convection

<b>2) Mixing Diagrams</b>

Uses the diurnal covariation of temperature and humidity to quantify heat and moisture fluxes into the planetary boundary layer

<b>3) Terrestrial Coupling Index (aka terrestrial coupling parameter)</b>

Quantifies the degree to which soil moisture variations control changes in surface energy fluxes.  Can be latent or sensible heat flux and is generally enough to apply to other surface variables such as the relationship between LAI and sensible heat flux.

<b>4) Heated Condensation Framework</b>

Assesses the atmospheric background state with respect to convective initiation and identifies local versus non-locally triggered moist convection.

<b>5) Relative Humidity Tendency</b>

Returns the contribution of surface energy fluxes, dry air entrainment, heat entrainment, and boundary layer growth to changes in top of boundary layer relative humidity.

<b>6) Soil Moisture Memory (the statisitcal form)</b>

Determines the timescale at which initial soil moisture anomalies are retained over time.  The lagged autocorrelation of soil moisture is used to make the determination of memory. 

