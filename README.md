# MEND-FT

MEND-FT combines freeze-thaw (FT) front calculations with the
Microbial–ENzyme Decomposition (MEND) model. FT and MEND are in the same
Fortran application and use shared MEND model state. FT fronts are calculated
during model input setup and supplied to the MEND hourly simulation loop;
they are not currently a separate executable or a standalone runtime process.

## Contents

- [Model overview](#model-overview)
- [Repository layout](#repository-layout)
- [Freeze-thaw integration](#freeze-thaw-integration)
- [Soil regimes](#soil-regimes)
- [Configuration](#configuration)
- [Inputs and outputs](#inputs-and-outputs)
- [Running the model](#running-the-model)
- [Implementation notes and limitations](#implementation-notes-and-limitations)

## Model overview

MEND represents coupled carbon and, optionally, carbon-nitrogen soil
decomposition processes. MEND-FT adds frozen/thawed depth information that
can regulate active-layer or decomposition behavior for frozen soils.

The repository provides MEND modes for:

- Direct simulation
- Parameter optimization
- COFI uncertainty analysis
- Sobol sensitivity analysis
- MCMC analysis

The `iModel` namelist setting selects the mode.

## Repository layout

- `MEND_namelist.nml` — main run, input, output, and FT configuration
- `src/MEND_main.f90` — program entry point and run-mode dispatch
- `src/MEND_READnml.f90` — namelist/input reading and FT setup
- `src/MOD_MEND.f90` — MEND processes and FT front-generation routines
- `src/MOD_MEND_TYPE.f90` — MEND and FT state/data types
- `src/MOD_OPT.f90`, `MOD_MCMC.f90` — optimization and MCMC support
- `src/MOD_USRFS.f90`, `MOD_STRING.f90` — shared utilities
- `userio/inp/` — example model input files

## Freeze-thaw integration

For frozen-soil regimes, the input workflow:

1. Reads main MEND soil temperature and a dedicated FT soil-temperature series
   when configured.
2. Reads soil moisture input.
3. Reads soil texture and porosity initialization.
4. Aggregates FT temperature and moisture to daily series.
5. Generates frozen depth (`Fdep`) and thawed depth (`Tdep`) in
   `subFreezeThawFront_Generate`.
6. Stores the daily front values in hourly MEND arrays, repeating each value
   across 24 hours.
7. Supplies `Fdep` and `Tdep` to the MEND hourly simulation loop.

`Fdep` and `Tdep` are stored in the shared `sMEND_INI` state and are available
to MEND calculations and output. The FT front generator is implemented in
`MOD_MEND.f90`, in the MEND module, rather than in an external executable.

## Soil regimes

`iALT_type` in `MEND_namelist.nml` selects the soil/frozen-depth regime:

| Value | Description |
| --- | --- |
| `0` | Non-frozen soil; freeze-thaw quantities are set to fill values and ALT regulation is bypassed. |
| `1` | Permafrost |
| `2` | Seasonally frozen soil |

The front routines use thaw masks derived from smoothed soil temperature,
phase mean soil moisture, freezing/thawing degree states, soil texture,
porosity, and derived bulk density.

`Fdep` and `Tdep` are reported in cm.

## Configuration

Run configuration is read from `MEND_namelist.nml` using namelist
`&mend_config`. Important FT and integration settings include:

| Setting | Purpose |
| --- | --- |
| `iALT_type` | Frozen-soil regime: `0`, `1`, or `2` |
| `Dir_Input` | Directory containing input files |
| `Dir_Output` | Base directory used for timestamped run outputs |
| `ssDate_beg_all`, `ssDate_end_all` | Full available input period |
| `ssDate_beg_sim`, `ssDate_end_sim` | Simulation period |
| `ifdata_ST` | Enable (`1`) or disable (`0`) reading main MEND temperature |
| `sfilename_ST` | Main MEND soil-temperature file |
| `ifdata_STP_FT` | Use a separate FT temperature file (`1`) or copy the main MEND temperature series (`0`) |
| `sfilename_STP_FT` | Dedicated FT soil-temperature file |
| `step_STP_FT` | FT temperature input timestep |
| `ifdata_SM` | Enable (`1`) or disable (`0`) reading soil moisture |
| `sfilename_SM` | Soil-moisture file |

The main MEND temperature and dedicated FT temperature series are distinct
inputs. This permits FT calculations to use near-surface temperature while
MEND uses a separate model-temperature series. If `ifdata_STP_FT = 0`,
`STP_FT` is initialized from `STP`.

The namelist's example values include a permafrost case:

```fortran
iALT_type = 1

ifdata_STP_FT = 1
step_STP_FT = 'daily'
sfilename_STP_FT = 'STP10_CK.dat'
```

See the comments in `MEND_namelist.nml` for run modes and the remaining MEND,
optimization, kinetics, and input settings.

## Inputs and outputs

Example input files are under `userio/inp/`, including:

- `STP_day_CK.dat` — example main MEND soil-temperature input
- `STP10_CK.dat` — example FT soil-temperature input
- `SWC_day_CK.dat` — example soil-moisture input
- `SOIL_INI.dat` — soil initialization/texture information
- `SIN_day_CK.dat` — example external carbon input

Input files must agree with the periods and timesteps in
`MEND_namelist.nml`. The reader converts supported daily/monthly inputs toward
the hourly MEND arrays, subject to the format and conventions expected by
`sINP_Read`.

The program creates a timestamped output location based on `Dir_Output`.
Generated files can include:

- `ITW_hour.dat` — hourly input data, including `Fdep` and `Tdep`
- `VAR_hour.out`, `FLX_hour.out`, `RATE_hour.out`, `PAR_hour.out` —
  hourly MEND state, flux, rate, and parameter diagnostics
- `SIM_day.out`, `SIM_mon.out` — daily and monthly simulation summaries
- `water_retention_curve.out` — soil retention curve
- Optimization, sensitivity, COFI, or MCMC output files depending on `iModel`

Exact files depend on the selected run mode and active MEND configuration.

## Running the model

1. Configure paths and run settings in `MEND_namelist.nml`.
2. Ensure referenced input files exist under `Dir_Input`.
3. Ensure the parent of `Dir_Output` exists; the code creates a timestamp-based
   run directory beneath/at that configured output location.
4. Build and run the Fortran executable with a project-specific Fortran,
   MPI, and optimization-library toolchain.


