# UCLA ROMS for CPU clusters, non-hydrostatic: branch `cpu-port-nh`

This branch is for non-hydrostatic runs of [UCLA ROMS](https://github.com/CESR-lab/ucla-roms) on CPU clusters. It consists of

- the branch [`cpu-port`](https://github.com/ksr-ocean/ucla-roms/tree/cpu-port): UCLA's `development` with repairs and additional options,
- UCLA's newer non-hydrostatic branch `nh_imp_fs` (commit d6509a2, 2 November 2026) with an implicit free surface,
- repairs of the two together: rain, rivers and releases with the implicit surface, land at open edges, exact restarts.

It is a working branch. It is not part of UCLA ROMS, and there is no pull request for it. **It has been tested on small cases only, not yet on a production run** (see [Tests](#tests)).

| Branch | Use it for |
|---|---|
| [`cpu-port`](https://github.com/ksr-ocean/ucla-roms/tree/cpu-port) | hydrostatic runs |
| `cpu-port-nh` (this one) | non-hydrostatic runs; contains everything in `cpu-port` |
| `development`, `main` | unchanged copies of UCLA ROMS |

UCLA's own instructions still apply: [readme](readme), [compiling](Documentation/readme.1.compile-ROMS), [setting up a model](Documentation/readme.2.model-setup).

**Contents:** [Quick start](#quick-start) · [Non-hydrostatic runs](#non-hydrostatic-runs) · [Your own run](#your-own-run) · [What differs from UCLA ROMS](#what-differs-from-ucla-roms) · [Options](#options) · [Exact restart](#exact-restart) · [Known limits](#known-limits) · [Tests](#tests)

## Quick start

You need a Fortran compiler, MPI, netCDF-C and netCDF-Fortran.

### 1. Get the code

```bash
git clone -b cpu-port-nh https://github.com/ksr-ocean/ucla-roms.git
cd ucla-roms
export ROMS_ROOT=$PWD
export PATH=./:$ROMS_ROOT/Tools-Roms:$PATH
```

### 2. Build the libraries and tools

The NHMG library holds the pressure solver. Build it once, and again after every update of `NHMG/src`.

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

On Expanse `mpiexec` does not work with these modules; use `srun -K1 --mpi=pmi2 -n 6 ./roms river_ana.in` inside a job. The log ends with `MAIN: DONE`. A non-hydrostatic example on 4 processes, less than a minute, with its own check. The check needs Python with numpy and netCDF4, which the standard Python on Expanse lacks; without it, run `./roms river_rain.in` on 4 processes.

```bash
cd ../NH/River_rain
make                      # gfortran: make COMPILER=gnu
python check.py           # ends with PASS; on Expanse: --launch "srun -K1 --mpi=pmi2 -n 4"
```

The realistic examples need input files: `cd Examples/input_data && ./get_input_files.sh`.

## Non-hydrostatic runs

### Keys in `cppdefs.opt`

| Key | Meaning |
|---|---|
| `NHMG` | non-hydrostatic pressure. Without it the run is hydrostatic |
| `NH_IMPLICIT_FS` | implicit free surface: the pressure solver also moves the sea level. Without it the usual fast barotropic steps do |
| `OBC_M2FLATHER` or `OBC_M2SPECIFIED` | open edges. With the implicit surface every other choice acts like `OBC_M2SPECIFIED` |
| `EXACT_RESTART` | exact restart, see [below](#exact-restart) |

With `NH_IMPLICIT_FS` the settings in `fast_coupling.opt` have no effect.

### Solver settings: `nhmg_namelist`

This file must be in the folder of the run; copy it from an example in `Examples/NH`. One entry depends on the surface:

| Surface | `surface_neumann` |
|---|---|
| implicit (`NH_IMPLICIT_FS`) | `.false.`; the run stops otherwise |
| fast barotropic steps | `.true.`; with `.false.` a run with open edges can blow up |

### Number of processes and layers

The solver halves the grid several times, and at the coarse end it joins pairs of processes.

- **Processes:** `NP_XI` and `NP_ETA` must be powers of two.
- **Cells per process:** the numbers in both directions must be divisible by two on every level that is halved. Multiples of 16 or 32 are a good choice.
- **Layers:** use 32, 48, 64, 96 or 128.

The run stops with a message if processes or cells do not fit. Unsuitable numbers of layers (50, 60, 80, 100) only give a warning: the solver is then slow and may stop too early. In a river test, 48 layers reached an error of 5e-9 after 3 rounds, 50 layers 8e-6 after 10.

### Rain, rivers, pipes and releases

They enter the sea level and the salt budget with both surfaces. `Examples/NH/River_rain` checks this. A river may also lie in the outermost row of the grid if the implicit surface is used.

### Child grids

A non-hydrostatic parent run writes its vertical velocity with the boundary data (`extract_data`). A child run reads `w_west`, `w_east`, `w_south` and `w_north` if the boundary files have them; otherwise the vertical velocity at the open edges is zero.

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
| Salinity at river mouths | No new extremes from the advection near a mouth. Only in runs with rivers and without `ADV_ISONEUTRAL`: `do_salt_fct` in `salt_fct.opt`. Off with `NHMG` (not tested there) |
| Temperature and salinity beside land and at open edges | The upstream correction uses no land points (`t_land_curv`); inflow carries the value just outside (`t_inflow_upwind`). Both in `tracer_edges.opt`. Off with `NHMG` (not tested there) |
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
| Non-hydrostatic periodic runs on 4 x 2, 2 x 4, 8 x 2, ... processes | They start. Before, the pressure solver addressed processes that do not exist, because a coarse grid that joins processes in one direction only had wrong neighbours. Results on other layouts and with closed or open edges are unchanged |
| Land in non-hydrostatic runs | No false force beside land. Former formula: `nh_land_faces.opt` |
| Water with the implicit surface | Rain, evaporation, rivers, pipes and releases reach the sea level |
| Land just outside an open edge, implicit surface | It is a wall; boundary files may hold missing values there |
| Non-hydrostatic restart | Exact; the restart file also holds the pressure and the vertical velocity |
| Water releases (`cdr_volume`, release at one point) | The full volume arrives |
| Restart with `ANA_INITIAL` | Forcing is read at the time of the restart |
| Boundary data for child grids | Velocity and tracers have the time of the record |
| Vertical velocity in history files | Has the time of the record. It differs slightly from files written with `cpu-port` |

Smaller repairs: two advection constants in double precision, averages of fluxes start from zero, gfortran compiles `flux_frc.F`. See `git log development..cpu-port-nh`.

### Options

All in this table are off by default. They come from `cpu-port` and were tested in hydrostatic runs only.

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

This holds for hydrostatic and non-hydrostatic runs, with both surfaces. A start from a single record, or from a file without the pressure, is possible but not exact. Runs with analytical boundary values (`ANA_BRY`) restart, but not exactly.

## Known limits

- **Rivers:** in hydrostatic runs and with the fast steps, keep river cells off the outermost row of the grid. Part of their water is lost there.
- **Sponge:** it also damps the depth-mean current. Keep `dt*v_sponge*(pm**2+pn**2)` below about 0.2, or set `sponge_max_courant`.
- **Layers:** see [above](#number-of-processes-and-layers); an unsuitable number is not stopped.
- **First two steps, implicit surface:** the predictor does not yet contain rain and rivers. The water budget is exact all the same.
- **Averages:** three-dimensional fields are averaged from the step before, as in `development`.
- The key `QCORRECTION` and the example `Extract_data` do not compile, as in `development`.
- **The automatic tests on GitHub fail** (red mark), for the unchanged `development` too. They ask for exactly the stored numbers in `Examples/*/code_check`; those for gfortran date from 2025, before later changes of `development`. Some repairs listed above also change results on purpose.

## Tests

All tests below ran with gfortran and with Intel 19.1 on Expanse, on 4 processes, for up to 240 steps.

| Non-hydrostatic test | Result |
|---|---|
| Basin with river, pipe and rain, both surfaces | water and salt exact to rounding |
| River in the outermost row, land outside open edges, implicit surface | water of every cell exact to rounding, temperature and salinity uniform |
| Seamount with open edges, both surfaces | gfortran and Intel agree to 1e-8 |
| Real coast with a river, 48 layers | runs; differences between compilers come from rounding |
| Unset memory filled in different ways | same results bit for bit |

Exact restart (bit for bit) was tested with gfortran, for a closed basin and a real coast, with both surfaces.

The seven hydrostatic examples of `cpu-port` give the same results here, except for the vertical velocity in history files.

**Examples with a check** (`check.py`):

| Example | Shows |
|---|---|
| `Examples/NH/River_rain` | water and salt of river, pipe and rain |
| `Examples/NH/Still_water` | water at rest beside land stays at rest |
| `Examples/Rain_column` | KPP with rain and evaporation, hydrostatic |

`Examples/NH/TANK_CHECKER` compares the surface conditions with each other. With gfortran, copy `Examples/Makefile` there first.

**Not tested:** production runs, more than 8 processes, periodic grids (non-hydrostatic), the options above in non-hydrostatic runs, MARBL, waves (WEC), particles.
