# Inflow_FadlunIBM_Raycasting

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25529453.svg)](https://doi.org/10.5281/zenodo.25529453)

Clean version of Inflow/Outflow code with AFiD routine names. Includes raycasting modules for IBM.

There are three velocity components on a Cartesian grid. The code is written in a semiimplicit manner, and paralelized according to the same directives as the Rayleigh-Benard AFiD code (van der Poel et al., C&F 2015).

## Input: `input.nml`

The run parameters are read from `input.nml`, a Fortran namelist file. Groups and the entries inside them can come in any order, `!` starts a comment, and any entry left out keeps its default. A misspelt name stops the run with a message naming it. Rank 0 writes the values actually used to `input_used.nml`.

Older cases with a `bou.in` file in the previous fixed layout still run when no `input.nml` is present. Their `input_used.nml` holds the same settings as a namelist; rename it to `input.nml` to switch over.

Required entries are marked with *.

| group | entry | default | meaning |
|---|---|---|---|
| `&grid` | `nxm`, `nym`, `nzm` * | | cells in x (periodic), y (between the walls) and z (inflow to outflow) |
| | `xlen`, `ylen`, `zlen` * | | domain lengths |
| | `istr_y`, `str_y` | 0, 0 | y stretching type and strength (0: uniform y, which also selects the faster DCT pressure solver) |
| | `istr_z`, `str_z` | 0, 0 | z stretching type and strength |
| `&timestep` | `dt` * | | initial time step (`idtv=1`) or fixed time step (`idtv=0`) |
| | `idtv` | 1 | 1: variable dt set by `cflmax`, capped at `dtmax`; 0: fixed dt |
| | `dtmax`, `cflmax` | dt, 0.6 | limits for the variable dt |
| | `cfllim` | 1.0 | with fixed dt, stop if the CFL exceeds this |
| | `ntst`, `tmax`, `walltimemax` | no limit | stop after this many steps, at this simulation time, or after this many wall-clock seconds, whichever comes first |
| | `tout` | 1.0 | interval for the log, the monitors and the statistics samples |
| | `resid` | 1e-2 | stop if the divergence exceeds this |
| | `nsst` | 3 | 3: third-order Runge–Kutta; 1: second-order Adams–Bashforth |
| `&physics` | `reynolds` * | | Reynolds number |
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

See `input.nml` in the repository for a complete example.

## Output

- `continua_*.h5` and `continua_grid.dat`: restart files, written at the end of a run.
- `nusse.out`, one line every `tout`: time, mean dens, dens at the outflow (flux-weighted), mean age, inflow and outflow rates, rms of vx, vy and vz, dt, age at the outflow.
- `rms_vel.out`, one line every `tout`: time, rms of vx, vy and vz (cell-centred), rms of |u|.
- `stafield_data.h5` and `stafield_master.h5` (with `istat=1`): sums of the 3D statistics over N samples, and N with the grid; see `StatRoutines.F90`.
- `movie/*.h5` (with `imovie=1`): 3D frames of the velocities, dens and the age.
- `ray.data`: the IBM point lists from ray casting, reused with `iray=0`.

## License and citation

This code is released under the MIT License (see `LICENSE`). It derives from AFiD, which is in the public domain.

If you use it, please cite the version you ran. Each GitHub release is archived on Zenodo with its own DOI; the concept DOI [10.5281/zenodo.25529453](https://doi.org/10.5281/zenodo.25529453) always resolves to the latest version, and `CITATION.cff` (the "Cite this repository" button on GitHub) gives the citation. Please also cite the method papers:
- E. P. van der Poel, R. Ostilla-Mónico, J. Donners and R. Verzicco, "A pencil distributed finite difference code for strongly turbulent wall-bounded flows", *Computers & Fluids* 116, 10–16 (2015), doi:10.1016/j.compfluid.2015.04.007
- R. Verzicco and P. Orlandi, "A finite-difference scheme for three-dimensional incompressible flows in cylindrical coordinates", *J. Comput. Phys.* 123, 402–414 (1996), doi:10.1006/jcph.1996.0033
- E. A. Fadlun, R. Verzicco, P. Orlandi and J. Mohd-Yusof, "Combined immersed-boundary finite-difference methods for three-dimensional complex flow simulations", *J. Comput. Phys.* 161, 35–60 (2000), doi:10.1006/jcph.2000.6484 (immersed boundary method)
