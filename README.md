# UCLA ROMS for CPU clusters: branch `cpu-port`

This branch is [UCLA ROMS](https://github.com/CESR-lab/ucla-roms) (branch `development`, commit a0e2896, 9 November 2026) with repairs and additional options for long regional runs on CPU clusters. It is a working branch. It is not part of UCLA ROMS, and there is no pull request for it.

| Branch | Use it for |
|---|---|
| `cpu-port` (this one) | hydrostatic runs |
| [`cpu-port-nh`](https://github.com/ksr-ocean/ucla-roms/tree/cpu-port-nh) | non-hydrostatic runs; contains everything in `cpu-port` |
| `development`, `main` | unchanged copies of UCLA ROMS |

UCLA's own instructions still apply: [readme](readme), [compiling](Documentation/readme.1.compile-ROMS), [setting up a model](Documentation/readme.2.model-setup).

**Contents:** [Quick start](#quick-start) · [Your own run](#your-own-run) · [What differs from UCLA ROMS](#what-differs-from-ucla-roms) · [Options](#options) · [Exact restart](#exact-restart) · [Known limits](#known-limits) · [Tests](#tests)

## Quick start

You need a Fortran compiler, MPI, netCDF-C and netCDF-Fortran.

### 1. Get the code

```bash
git clone -b cpu-port https://github.com/ksr-ocean/ucla-roms.git
cd ucla-roms
export ROMS_ROOT=$PWD
export PATH=./:$ROMS_ROOT/Tools-Roms:$PATH
```

### 2. Build the libraries and tools

The NHMG library must be built once, also for hydrostatic runs.

**Intel.** Tested on SDSC Expanse with these modules; use the names of your own system elsewhere:

```bash
module purge
module load slurm cpu/0.15.4 intel/19.1.1.217 mvapich2/2.3.4 netcdf-c/4.7.4 netcdf-fortran/4.5.3
export FCOMP=mpif90 MPIHOME=$MVAPICH2HOME
export NETCDF_ROOT=$NETCDF_FORTRANHOME NETCDFC_ROOT=$NETCDF_CHOME

(cd Tools-Roms && make mpc partit ncjoin)
(cd NHMG/src && make)     # takes a few minutes
```

**gfortran.** For example with the conda environment in `ci/environment.yml`. The first line replaces UCLA's Intel make files by those of its automatic tests:

```bash
rsync -a ci/ci_makefiles/ .
export MPIHOME=$CONDA_PREFIX NETCDFHOME=$CONDA_PREFIX

(cd Tools-Roms && make COMPILER=gnu mpc partit ncjoin)
(cd Work && make nhmg COMPILER=gnu)
```

### 3. Run a first example

`Rivers_ana` needs no input files and runs on 6 processes:

```bash
cd Examples/Rivers_ana
make                      # gfortran: make COMPILER=gnu
mpiexec -n 6 ./roms river_ana.in
```

On Expanse `mpiexec` does not work with these modules; use `srun -K1 --mpi=pmi2 -n 6 ./roms river_ana.in` inside a job. The log ends with `MAIN: DONE`. The realistic examples need input files: `cd Examples/input_data && ./get_input_files.sh`.

## Your own run

1. Copy an example that is close to your case, or start in `Work/`. Do not edit `src/`: a file of the same name in the case folder replaces the one in `src/`.
2. `cppdefs.opt`: physics and open edges. `param.opt`: grid size and number of processes. The other `.opt` files: one per module, see [Options](#options).
3. Copy an option file into the case folder only if you change it. The settings are compiled in, so run `make` again after every change.
4. Split the input files with `partit NP_XI NP_ETA file.nc`, and compare the pieces with the original. `partit` can write wrong pieces without a message if a file holds a text variable or a second grid.
5. With Slurm use `srun -K1`, so that the whole job ends if one process stops.

In `.opt` files, put no comment behind a real number. The preprocessor `mpc` can then leave it in single precision.

## What differs from UCLA ROMS

### Changes that act without a setting

| Change | Effect |
|---|---|
| Coupling of fast and slow steps | Flat averaging window with the extrapolation constants 2.64/2.83/2.04, centred at n+1/2 and much steadier in strong currents. One switch for both, `b2_flat` in `fast_coupling.opt`; `.false.` gives the former power-function window with 3.63/4.47/2.05 |
| Salinity at river mouths | No new extremes from the advection near a mouth. Only in runs with rivers and without `ADV_ISONEUTRAL`: `do_salt_fct` in `salt_fct.opt` |
| Temperature and salinity beside land and at open edges | The upstream correction uses no land points (`t_land_curv`); inflow carries the value just outside (`t_inflow_upwind`). Both in `tracer_edges.opt` |
| Absorption of sunlight | The same for KPP and k-epsilon, from the layer thickness at each step: turbid water (Jerlov type III) up to 30 m depth, clear water (type I) beyond 70 m. Before: one type everywhere, computed once at the start. `light.opt` |
| Rain and evaporation in KPP | Mixing feels the fresh water. Before, rain in light wind was mixed too deep. Former formula: `kpp_fresh_water.opt` |
| Water of rivers | The volume that enters is that of the river file, also where a river crosses into the next process. Former formula: `river_volume.opt` |
| Pipes beside a process boundary | The sea level feels the pipe on both sides |
| Temperature of rain without bulk forcing | Rain has the surface temperature |
| Walls next to open edges | The wall stays closed at the corner |
| Exact restart with rivers | The velocities at river faces are kept |
| Many fast steps per slow step (more than 144) | No overrun of the array of weights |
| Runaway velocities | The run stops, names a place and returns an error code. Limit 20 m/s: `max_speed.opt` |
| File errors | A missing file or a full disk ends all processes with a message and an error code |

Smaller repairs: two advection constants in double precision, averages of fluxes start from zero, gfortran compiles `flux_frc.F`. See `git log development..cpu-port`.

### Options

All in this table are off by default.

| File | Setting | What it does |
|---|---|---|
| `gls_mixing.opt` | `gls_on` | k-epsilon vertical mixing instead of KPP |
| `uv_up5.opt` | `uv_adv_up5` | fifth-order advection of momentum; at least 3 points per process in each direction |
| `salt_fct.opt` | `salt_fct_box = .false.` | the salinity limiter everywhere, not only near river mouths |
| `t3dbc.opt` | `t_obc_column` | one direction of flow per column for tracers at open edges |
| `sponge.opt` | width, cosine shape, limit, departures only | shape of the sponge at open edges |
| `clm_nudge.opt` | `do_clm_nudge` | relaxation of temperature and salinity to a climatology |
| `tides_ramp.opt` | `tide_ramp` | tides grow over a day after a start from rest |
| `advection.opt` | `t_spline_mp` | the vertical spline advection of tracers without new extremes at sharp layers (bounds of the MP5 scheme); keep `do_salt_fct` near rivers |
| `light.opt` | `light_scheme=light_chl` | absorption of sunlight from surface chlorophyll `chl` [mg/m3] in the forcing files (Ohlmann 2003) |
| `surf_fields.opt` | `do_surf_fields` | surface fields in separate files (`_srf`) with their own period |
| `surf_derived.opt` | `srf_mld`, `srf_steric` | mixed layer depth and steric height in the `_srf` files |

The defaults were tested together in a realistic regional run, with k-epsilon and with KPP.

## Exact restart

A restarted run continues bit for bit if

- `EXACT_RESTART` is defined in `cppdefs.opt`,
- `nrpf_rst = 2` in `ocean_vars.opt`, so that a restart file holds two consecutive steps,
- the new run starts from record 2 (`NRREC` in the `.in` file).

Runs with analytical boundary values (`ANA_BRY`) restart, but not exactly.

## Known limits

- **Rivers:** keep river cells off the outermost row of the grid. Part of their water is lost there.
- **Sponge:** it also damps the depth-mean current. Keep `dt*v_sponge*(pm**2+pn**2)` below about 0.2, or set `sponge_max_courant`.
- **Water releases** with volume (`cdr_volume`): use `cpu-port-nh`, where they are repaired.
- **Vertical velocity** in history files is partly from the step before. The other fields are not affected. Corrected in `cpu-port-nh`.
- **Boundary data for child grids** (`extract_data`): velocity and tracers are one step older than their time stamp. Corrected in `cpu-port-nh`.
- **Non-hydrostatic runs:** use `cpu-port-nh`. Restarts of non-hydrostatic runs are not exact here.
- The key `QCORRECTION` and the example `Extract_data` do not compile, as in `development`.
- **The automatic tests on GitHub fail** (red mark), for the unchanged `development` too. They ask for exactly the stored numbers in `Examples/*/code_check`; those for gfortran date from 2025, before later changes of `development`. Some repairs listed above also change results on purpose.

## Tests

- **Seven examples** (Filament, Flux_frc, Pipes_ana, Pipes_real, Rivers_ana, Rivers_real, bgc_real with BEC) run with gfortran and with Intel 19.1 on Expanse; the two agree to about 1e-7. Adding the options did not change the results bit for bit as long as they are off.
- **Unset memory:** the same results whatever unused memory holds, with the default settings and with the combination above.
- **New examples with a check:**

| Example | Shows |
|---|---|
| `Examples/Rain_column` | KPP with rain and evaporation (`check.py`) |
| `Examples/GLS_columns` | k-epsilon mixing in four water columns |
| `Examples/NH/Still_water` | water at rest beside land stays at rest, non-hydrostatic (`check.py`) |

Not tested: MARBL, waves (WEC), particles.
