# Inflow/outflow code with a ray-cast immersed boundary

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25529453.svg)](https://doi.org/10.5281/zenodo.25529453)

A Fortran 90 + MPI direct numerical simulation (DNS) code for the flow through a box, from an inflow to an
outflow plane, around a body given as an STL file. It is derived from AFiD.

## What it solves

- **Domain:** periodic in x, two walls in y (vertical), inflow and outflow in z.
- **Equations:** incompressible Navier–Stokes and temperature, passive or with buoyancy
  (Boussinesq). Optionally, the age of the air.
- **Boundary conditions:** uniform inflow, radiative outflow, and no-slip or free-slip walls that can
  move.
- **Immersed boundary:** direct forcing with linear interpolation (Fadlun et al. 2000). Ray casting
  finds the grid points inside the STL surface, binary or ASCII.
- **Discretisation:** second-order finite differences on a staggered grid; low-storage RK3 or
  Adams–Bashforth with implicit viscous terms; pressure correction with an FFT in x, a cosine transform
  (uniform grid) or eigenvector expansion in y, and a tridiagonal solve in z.
- **Parallelisation:** MPI slabs in z, optional OpenMP threads.

**Full documentation:** [docs/MANUAL.md](docs/MANUAL.md). It covers the equations and units, the grid,
every input parameter, restarts, the output files and their layout, and troubleshooting.

## Building

You need an MPI Fortran compiler with parallel HDF5 (the `h5pfc` wrapper), FFTW3, and LAPACK/BLAS.

```bash
make          # builds ./boutnp
```

The Makefile is set up for gfortran, with lines for the Intel compiler, MKL and a debugging build. All
reals are double precision in the source, so flags such as `-r8` are not needed.

## Running

```bash
mkdir -p movie                 # if imovie = 1; the code does not create it
mpirun -np 4 ./boutnp         # in a directory with input.nml
```

The run parameters are in `input.nml`, a Fortran namelist. Anything left out keeps its default, and a
misspelt name stops the run with a message. The repository's `input.nml` is a commented example. A
minimal one:

```fortran
&grid      nxm = 64, nym = 64, nzm = 128, xlen = 12.0, ylen = 15.0, zlen = 25.0 /
&timestep  dt = 1.0e-3, dtmax = 0.01, tmax = 50.0 /
&physics   reynolds = 100.0 /
&geometry  stlfile = 'WCrf.stl' /
```

`walltimemax` is in hours. The code writes the values it used to `input_used.nml`; renaming that file
to `input.nml` repeats the run. Old
`bou.in` files still work when there is no `input.nml`; their wall-time limit is in seconds. The manual, §6, lists every parameter.

## Output

| file | contents |
|---|---|
| `nusse.out` | mean and outflow temperature and age, flow rates, rms velocities, time step |
| `rms_vel.out` | volume rms velocities |
| `stafield_data.h5`, `stafield_master.h5` | 3D statistics: means, rms, Reynolds stresses, scalar fluxes (`istat = 1`) |
| `movie/` | 3D frames of velocity, temperature and age (`imovie = 1`) |
| `ray.data` | the immersed-boundary points, reused with `iray = 0` |
| `continua_*` | restart files, written at the end of a run |

## Notes

- **`walltimemax` in `input.nml` changed from seconds to hours in version 1.1.0.** Divide the value in
  older namelists by 3600.
- Restart files are only written when a run ends normally, so set `walltimemax` below the limit of the
  queue.
- The STL file must be in the coordinates of the grid, with closed surfaces. `ray.data` belongs to one
  grid: use `iray = 1` after changing it.

## License and citation

This code is released under the MIT License (see [LICENSE](LICENSE)). It derives from AFiD, which is in
the public domain.

If you use it, please cite the version you ran. Each GitHub release is archived on Zenodo with its own
DOI; the DOI [10.5281/zenodo.25529453](https://doi.org/10.5281/zenodo.25529453) always resolves to the latest version, and
[CITATION.cff](CITATION.cff) (the "Cite this repository" button on GitHub) gives the citation. Please
also cite the method papers:

- E. P. van der Poel, R. Ostilla-Mónico, J. Donners and R. Verzicco, "A pencil distributed finite difference code for strongly turbulent wall-bounded flows", *Computers & Fluids* 116, 10–16 (2015), doi:10.1016/j.compfluid.2015.04.007
- R. Verzicco and P. Orlandi, "A finite-difference scheme for three-dimensional incompressible flows in cylindrical coordinates", *J. Comput. Phys.* 123, 402–414 (1996), doi:10.1006/jcph.1996.0033
- E. A. Fadlun, R. Verzicco, P. Orlandi and J. Mohd-Yusof, "Combined immersed-boundary finite-difference methods for three-dimensional complex flow simulations", *J. Comput. Phys.* 161, 35–60 (2000), doi:10.1006/jcph.2000.6484 (immersed boundary method)
