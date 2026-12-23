# Inflow_FadlunIBM_Raycasting — User manual

1. [Overview](#1-overview)
2. [Equations, units and parameters](#2-equations-units-and-parameters)
3. [Numerical method and grid](#3-numerical-method-and-grid)
4. [Building](#4-building)
5. [Running](#5-running)
6. [Input file `input.nml`](#6-input-file-inputnml)
7. [Restarts](#7-restarts)
8. [Output](#8-output)
9. [Stops and troubleshooting](#9-stops-and-troubleshooting)
10. [Known limitations](#10-known-limitations)

---

## 1. Overview

The code computes the flow through a box, from an inflow plane to an outflow plane, around a solid
body. The body is described by an STL file and represented by an immersed boundary method (IBM),
so the grid does not follow its shape. A temperature field is computed too, passive or with
buoyancy, and optionally the age of the air.

A run reads `input.nml` and the geometry, builds an initial condition or reads a restart, and
advances in time. It writes log files and 3D frames on the way, and restart files and statistics
when it ends.

## 2. Equations, units and parameters

The equations are made dimensionless with a reference length and velocity of your choice, which
define the Reynolds number:

```
∂u/∂t + (u·∇)u = −∇p + (1/Re) ∇²u + fconv·θ ŷ ,   ∇·u = 0
∂θ/∂t + (u·∇)θ = 1/(Re·Pr) ∇²θ
∂a/∂t + (u·∇)a = 1/(Re·Pr) ∇²a + 1          (iage = 1)
```

- θ (`dens`) is the temperature. `fconv` = 0 keeps it passive. With θ scaled by a temperature
  difference ΔT, `fconv` is the Richardson number gβΔT·L/U².
- a (`dage`) is the age of air: the mean time since the air entered through the inflow.

| direction | boundary |
|---|---|
| x | periodic, length `xlen` |
| y (vertical) | walls at y = 0 and y = `ylen`, no-slip or free-slip, which can move in x and z |
| z | inflow at z = 0, outflow at z = `zlen` |

- **Inflow:** uniform velocity `vzin`; θ and a keep their starting value, 0. For another profile,
  edit `velin` in `CalcIOFlow.F90`.
- **Outflow:** a radiative condition carries each variable out at the wave speed `cou`. The
  outflow velocity is then corrected so that it balances the inflow.
- **Body:** zero velocity, θ = `temb`, and zero normal gradient of a.

## 3. Numerical method and grid

- **Space:** second-order central finite differences on a staggered grid.
- **Time:** low-storage third-order Runge–Kutta (`nsst` = 3) or Adams–Bashforth (`nsst` = 1).
  Viscous and diffusive terms are implicit, with factored (ADI) solves.
- **Pressure:** a correction at every substep makes the velocity divergence-free. The Poisson
  equation uses an FFT in x. In y it uses a cosine transform if the grid is uniform
  (`istr_y` = 0) and an eigenvector expansion otherwise, which is slower. In z it is a
  tridiagonal solve.
- **Immersed boundary:** the direct forcing of Fadlun et al. (2000). Points inside the body take the
  body value. At the first fluid points outside, the value is interpolated linearly between the
  surface and the next fluid point.
- **Ray casting:** finds which grid points are inside the STL surface and how far the surface is.
  Each variable has its own points because the grid is staggered.
- **Parallelisation:** MPI slabs in z. OpenMP threads are optional.

Positions of the variables in a cell:

| variable | x | y | z |
|---|---|---|---|
| `vx` | face | centre | centre |
| `vy` | centre | face | centre |
| `vz` | centre | centre | face |
| `dens`, `dage`, `pr` | centre | centre | centre |

x is uniform. y and z are set by `istr_y`, `str_y` and `istr_z`, `str_z`:

| `istr_*` | grid |
|---|---|
| 0 | uniform |
| 4 | tanh clustering at both ends; larger `str_*` clusters more |
| 6 | Chebyshev points with int(`str_*`) points dropped at each end; larger `str_*` clusters less |

Choose `nxm`, and `nym` with a uniform y grid, with small prime factors (2, 3, 5).

## 4. Building

You need:

- a Fortran compiler and an MPI library;
- **parallel** HDF5 with Fortran support (it provides the wrapper `h5pfc`);
- FFTW3 (double precision);
- LAPACK and BLAS. Use an optimised one (OpenBLAS or MKL).

```bash
make          # builds ./boutnp;  make -j4 also works
make clean    # removes the objects, modules and the program
```

The top of the `Makefile` sets the compiler (`FC`), the options (`FFLAGS`) and the libraries
(`LIBS`). It is set for gfortran, with lines to uncomment for the Intel compiler, MKL and a
debugging build. The current version was tested with gfortran only.

- **Real precision.** Every real is declared double precision in the source, so flags such as
  `-r8` or `-fdefault-real-8` are not needed. The kind `dp` is defined in `precision_mod`
  (`param.F90`). In new code, declare `real(dp)` and `complex(dp)`, write constants as
  `0.5d0` and convert integers with `real(i,dp)`.
- **gfortran 10 or later** needs `-fallow-argument-mismatch` for the MPI calls. Older
  versions do not know that flag.
- **`-march=native`** makes a program for the processor that compiles it. Remove it if the
  compute nodes have a different one.
- **OpenMP** is off by default. The Makefile says how to switch it on.

## 5. Running

1. Make a run directory with `boutnp`, `input.nml` and the STL file (or `ray.data`). For a
   restart, add the files of §7.
2. With `imovie` = 1, make the output folder. The code does not create it:

   ```bash
   mkdir -p movie
   ```
3. Run:

   ```bash
   mpirun -np 8 ./boutnp > log.out
   ```

The z planes, and in the pressure solver the x modes, are divided among the processes. Keep their
number at or below the smallest of `nxm`/2+1, `nym` and `nzm`.

On a cluster, set `walltimemax` (hours) below the limit of the queue, with time to spare for
writing the restart files. A job killed by the scheduler writes none.

### 5.1 Geometry

- The STL file, binary or ASCII, uses the coordinates and length unit of the grid. It is not
  scaled or moved: x from 0 to `xlen`, y from 0 to `ylen`, z from 0 to `zlen`. Its surfaces must
  be closed.
- `iray` = 1 casts the rays and writes the points found to `ray.data`.
- `iray` = 0 reads `ray.data`. Use it to skip the ray casting when neither the grid nor the
  geometry has changed.
- `iray` = −1 uses the body coded in `DefineIBMObject.F90` instead of an STL file.
- The startup log gives the number of IBM points of each variable.

`WCrf.stl` is the geometry of the example `input.nml`.

## 6. Input file `input.nml`

The run parameters are a Fortran namelist, split into groups. Inside a group, entries are
`name = value` in any order, and `!` starts a comment. Anything left out keeps its default. A
misspelt name, or a missing required entry, stops the run with a message. The repository's
`input.nml` is a commented example.

At startup, rank 0 writes every value it used to `input_used.nml`. Renaming that file to
`input.nml` repeats the run.

| group | entry | default | meaning |
|---|---|---|---|
| `&grid` | `nxm`, `nym`, `nzm` | required | cells in x (periodic), y (between the walls) and z (inflow to outflow) |
| | `xlen`, `ylen`, `zlen` | required | domain lengths |
| | `istr_y`, `str_y` | 0, 0 | y stretching type and strength (0: uniform y, which also selects the faster DCT pressure solver) |
| | `istr_z`, `str_z` | 0, 0 | z stretching type and strength |
| `&timestep` | `dt` | required | initial time step (`idtv=1`) or fixed time step (`idtv=0`) |
| | `idtv` | 1 | 1: variable dt set by `cflmax`, capped at `dtmax`; 0: fixed dt |
| | `dtmax`, `cflmax` | dt, 0.6 | limits for the variable dt |
| | `cfllim` | 1.0 | with fixed dt, stop if the CFL exceeds this |
| | `ntst`, `tmax`, `walltimemax` | no limit | stop after this many steps, at this simulation time, or after this many wall-clock hours, whichever comes first. On a restart, `tmax` is counted from the restart time |
| | `tout` | 1.0 | interval for the log, the monitors and the statistics samples |
| | `resid` | 1e-2 | stop if the divergence exceeds this |
| | `nsst` | 3 | 3: third-order Runge–Kutta; 1: second-order Adams–Bashforth |
| `&physics` | `reynolds` | required | Reynolds number |
| | `prandtl` | 1.0 | Prandtl number of the temperature (the age of air uses the same diffusivity) |
| | `fconv` | 0 | buoyancy: adds `fconv·dens` to the vy (vertical) equation; 0 keeps the temperature passive |
| | `vzin` | 1.0 | inflow velocity (uniform) |
| | `cou` | 0.4 | wave speed of the radiative outflow condition |
| `&walls` | `noslip_lower`, `noslip_upper` | 1, 1 | 1: no-slip, 0: free-slip, at y=0 and y=ylen |
| | `vx_lower`, `vx_upper`, `vz_lower`, `vz_upper` | 0 | wall velocities |
| `&scalars` | `temb` | 0 | temperature (`dens`) imposed on the IBM body |
| | `iage` | 0 | 1: also solve the age of air |
| `&geometry` | `iray` | 1 | 1: ray-cast the STL (and write `ray.data`); 0: read `ray.data`; -1: built-in analytic body |
| | `stlfile` | | STL file of the body, binary or ASCII |
| `&run` | `nread` | 0 | 0: start from the initial condition; 1: restart from `continua_*.h5` (the grid may change) |
| | `ireset` | 0 | 1: overwrite the log files; 0: append to them |
| `&output` | `imovie`, `tframe` | 0, 1.0 | 1: write 3D fields to `movie/` every `tframe` |
| | `istat`, `tsta` | 0, 0 | 1: accumulate 3D statistics once time > `tsta` |
| | `staread` | 0 | 1: continue the statistics of the previous run |

A step is an output step when `mod(time, tout) < dt`; the second step of a run is one too, except
for the statistics.

### 6.1 Old input files

If there is no `input.nml`, the code reads `bou.in` in the old fixed layout, with its wall-time
limit in **seconds**. The `input_used.nml` it writes is the converted namelist, in hours. Namelists
written for version 1.0.1 or earlier also have `walltimemax` in seconds: divide it by 3600.

## 7. Restarts

At the end of a run the code writes, replacing older files of the same name:

| file | contents |
|---|---|
| `continua_vx.h5`, `_vy`, `_vz`, `_pr`, `_dens` | velocity, pressure, temperature |
| `continua_dage.h5` | age of air (`iage` = 1) |
| `continua_inflow.h5`, `continua_outflow.h5` | values at the inflow and outflow planes |
| `continua_grid.dat` | grid size, time and stretching |

To continue, set `nread` = 1. `tmax` is counted from the restart time. If `continua_dage.h5` is
missing, the age starts from 0. To continue the statistics, set `staread` = 1 and keep
`stafield_*.h5`.

**Another grid.** If the grid size or stretching differ, the fields are interpolated linearly. Each
direction can have at most twice the old number of points. The domain size must be the same; this is
not checked. `ray.data` belongs to one grid, so use `iray` = 1 after changing it.

## 8. Output

### 8.1 Time series

One line per output step. `ireset` = 1 starts the files again; 0 appends to them.

| file | columns |
|---|---|
| `nusse.out` | time, ⟨θ⟩, θ at the outflow (flux-weighted), ⟨a⟩, inflow rate, outflow rate, rms of vx, vy, vz, dt, a at the outflow |
| `rms_vel.out` | time, rms of vx, vy, vz (cell-centred) and of the total velocity |

### 8.2 Statistics

With `istat` = 1, `stafield_data.h5` has 3D fields at the cell centres, **summed** over the output
steps after `tsta`. The number of samples N is `averaging_time` in `stafield_master.h5`, which also
has `X_Cordin`, `Y_cordin`, `Z_cordin`, `Re`, `Pr`, `fconv` and `tsta`.

| dataset | quantity |
|---|---|
| `Vx_mean`, `Vy_mean`, `Vz_mean`, `pr_mean`, `dn_mean` | means of velocity, pressure and θ |
| `Vx_rms`, `Vy_rms`, `Vz_rms`, `dn_rms` | squares of the total value |
| `vxvy_me`, `vxvz_me`, `vyvz_me` | velocity products |
| `vxdn_me`, `vydn_me`, `vzdn_me` | velocity times θ |
| `h31_me`, `h32_me`, `h33_me` | the three parts of the divergence of the flux of v_z |
| `do_mean`, `do_rms`, `vxdo_me`, `vydo_me`, `vzdo_me` | the same for the age of air (`iage` = 1) |

Fluctuations follow by subtracting the means: for example the Reynolds stress is
vxvz_me/N − (Vx_mean/N)(Vz_mean/N), and rms = √(X_rms/N − (X_mean/N)²).

```python
import h5py, numpy as np
N  = h5py.File('stafield_master.h5')['averaging_time'][0]
d  = h5py.File('stafield_data.h5')
U, W = d['Vx_mean'][()]/N, d['Vz_mean'][()]/N      # shape (nzm, nym, nxm)
uw = d['vxvz_me'][()]/N - U*W                      # Reynolds stress
```

### 8.3 3D frames

With `imovie` = 1, every `tframe`: `movie/vx_NNNNNNNN.h5`, `vy_`, `vz_` and `dn_`, with datasets
`vx`, `vy`, `vz` and `dens`, plus `aa_` (dataset `aa`) for the age of air. The number is
nint(time/`tframe`). In h5py the shape is (`nzm`, `nym`, `nxm`).

### 8.4 Other files

`xcor.out`, `ycor.out` and `zcor.out` have the grid. `ray.data` has the IBM points.
`Total_time.out` has the wall time of the run.

## 9. Stops and troubleshooting

| code | meaning | restart and statistics written? |
|---|---|---|
| 333 | `tmax` reached | yes |
| 334 | `walltimemax` reached | yes |
| 555 | `ntst` reached | yes |
| 165 | fixed dt: CFL above `cfllim` | no |
| 166 | variable dt below 10⁻⁸ | no |
| 169 | divergence above `resid`; each process prints where | no |
| 266 | a velocity above 1000, or NaN | no |

The log has a message for each one. After an error the program calls `MPI_ABORT`.

- **Crash at the first frame:** `movie/` is missing.
- **Few or no IBM points:** the STL file is outside the box, or in other units.
- **The flow leaks through the body:** the walls are thinner than about two cells, or the STL
  surface has holes.
- **Disturbances reflect from the outflow:** set `cou` close to the mean outflow velocity, or
  move the outflow farther away.

## 10. Known limitations

- No periodic checkpoints: restart files are only written at the end.
- The body cannot move.
- The initial condition (`CreateInitialConditions.F90`) is fluid at rest with θ = 1 in a small
  region next to the lower wall at the outflow end.
- `job.j` is an old LoadLeveler script, kept as an example.
