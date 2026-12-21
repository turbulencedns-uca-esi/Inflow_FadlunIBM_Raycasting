# Audit: Inflow_FadlunIBM_Raycasting

Audited commit `50ae0c0`. The high-, medium- and low-severity items are now fixed, a DCT pressure solve is added for uniform y, and age of air, buoyancy and 3D statistics are added. See [Fixes applied](#fixes-applied), [Medium fixes](#medium-fixes-second-pass), [IBM memory](#ibm-memory-third-pass), [Low items](#low-items-fourth-pass), [Age of air, buoyancy and statistics](#age-of-air-buoyancy-and-statistics-fifth-pass) and [Namelist input](#namelist-input-sixth-pass) at the end. Input now comes from `input.nml`.

**Code layout.** x is periodic. y is wall-bounded (stretchable). z is the streamwise inflow/outflow direction, decomposed into MPI slabs. The pressure solve uses:
- FFT in x,
- an eigendecomposition in z (two dense `DGEMM`s per x-wavenumber),
- a tridiagonal solve in y.

**How it was checked.**
- Every source file was read. The IBM/ray-casting code and the MPI/IO code were read by two parallel reviewers, and their key claims were rechecked against the code.
- The code was built with gfortran/OpenMPI/HDF5 (`-O0 -fcheck=all`) and run on a 32×32×64 case around `WCrf.stl` (domain 16×18×25, Re=100, inflow speed 1), and on the analytic bar object (`IRAY=-1`).
- Timings come from `-O2` runs at 64×64×128 and 128×128×256 on 1 rank. These used reference BLAS and the stable IBM variant described in A1.

Severity: **high** means wrong results, a crash or a hang in normal use; **medium** means wrong in some configurations, or a silent inaccuracy; **low** means robustness or cosmetic.

## High

| id | where | problem |
|---|---|---|
| A1 | ImplicitAndUpdateVX/VY/VZ/Temp (IBM loops), TimeMarcher.F90:30 | **The IBM target extrapolation makes the run blow up.** The target is `vxe=((al*dt+aldto)*vx(ie)-al*dt*vxbo)/aldto`. Since `aldto=al*dt`, this is always `2*vx(ie)-vxbo`, whatever the RK substep. `vxbo/vybo/vzbo/dnbo` also start at 0, so the first substep forces twice the neighbour value. **Reproduced:** the STL case stops with "cfl too large" after about 12 steps at both dt=0.01 and dt=0.002 (CFL≈0.02). With the target set to `vx(ie)`, the same case runs 100 steps cleanly at both dt values. Fix: store the previous substep's `al*dt` for the ratio, and initialise the `*bo` arrays from the field after setup and after a restart. |
| A2 | um_ib.f90:341-342, 411-412 | **Ray casting treats y as periodic** (`jm=nj` at j=1, `jp=1` at j=nj), but y is wall-bounded. A body touching one wall makes cells at the opposite wall into forcing points, and their interpolation segment spans the whole channel. |
| A3 | um_ib.f90:571-582 | **An interface point with no valid wall crossing keeps `ie=i, distb=1`.** Its momentum equation is then replaced by a time extrapolation of its own value (see A1), and the warning for this case is commented out. Fix: drop the point, or force it to the wall value (`distb=0`). |
| A4 | Implicit solves (SolveImp*) and IBM | **The forced values are not imposed.** The IBM sets `rhs=-u+target` at forcing points, but the factored x/y/z solves use uniform coefficients, so the forcing diffuses into the fluid. `forclo`, the usual mask, is never used, and on the STL path it is never even allocated. The error is O(ν·dt/Δ²) per substep, so it is largest at low Re (bou.in has Re=10). Fix: set the diagonal to 1 and the off-diagonals to 0 at forcing and inside points. |
| A5 | param.F90:170, um_ib.f90:140-180, 621, 752 | **Fixed-size IBM arrays overflow silently.** `mpun`, `mpugeo` (45 000 triangles) and `zcross(100)` are written with no bounds check, and the check in main.F90 runs only afterwards and only prints a message. Every rank builds the global list, so the limits do not grow with the number of ranks; a 256³ grid overflows with a body filling about 12% of the domain. The static IBM arrays also take about 600 MB per rank. |
| B1 | ExplicitTermsTemp.F90 | **The scalar is advected at half speed.** `udx1=dx1*0.25` is copied from the momentum terms, but the scalar flux `u*(d+d)` has one sum, not two, so it needs 0.5 (the same applies to y and z, and the boundary cells use `*0.5*0.5`). The interior z term also uses `udx3c(kc)` instead of `udx3m(kc)`, which is wrong on a stretched z grid. |
| B2 | ExplicitTermsTemp.F90, inflow block | The inflow cell's upper-face flux uses `vz(ic,jc,1)` (the inflow face) instead of `vz(ic,jc,2)`. |
| B3 | ReadInputFile.F90:45 | **`pec = ren/pra` should be `ren*pra`.** The scalar diffusivity is ν·Pr instead of ν/Pr, so it is wrong for every Pr≠1. |
| B4 | ExplicitTermsVZ.F90 | **Face k=nzm never gets its advection term.** The loop stops at `kendp=nzm-1`, but ImplicitAndUpdateVZ advances faces up to nzm using `qcap(:,:,nzm)`, which is never set. Fix: run the loop to `kend`; `vz(:,:,nz)` holds the outflow value. |
| B5 | ExplicitTermsVX.F90:71-75 | **Nonzero momentum flux through the top wall.** The x-y flux uses `vy(ic,jp,kc)` with `jp=jpv(nym)=nym`, i.e. an interior `vy` instead of the wall value `vy(:,ny)=0`. The VY and VZ routines correctly use `jc+1`. |
| B6 | CreateGrid.F90:128 | `istr=4` (tanh y-grid) writes `yc(k)` with an unset `k`, so that grid is garbage. Any other `istr` value besides 0, 4 and 6 leaves `yc` undefined with no error. |
| C1 | ReadFlowField.F90:139-143 | **An interpolated restart (new grid) reads the Vz file into `dens`.** It uses intvar 3 instead of 5, and interpolates it on the z-face grid. |
| C2 | ReadFlowField.F90 | An interpolated restart never reads `pr`, so it restarts with p=0. |
| C3 | QuitRoutine.F90:31, ReadFlowField.F90:162-172 | **Outflow BC history is saved from the wrong rank.** The outflow history (`dv*x2o`) and `qbdn` are written by rank 0, but they live on the last rank, so on more than one rank they are saved as zeros. `qbdn` and `qbds` are also never broadcast on restart. Every multi-rank restart resets the radiative outflow BC history. |

## Medium

| id | where | problem |
|---|---|---|
| B7 | SolveImpVXZ_Y / SolveImpVYZ_X / SolveImpTemp_Z, called for the scalar | **The scalar's implicit solve uses the velocity settings.** All three routines use `beta=dt/(2·Re)` (viscosity, not diffusivity). The y solve also uses the velocity wall coefficients (`ap3j` etc., which depend on `inslw`) instead of the adiabatic `apscj`. Explicit and implicit parts agree only for Pr=1 with free-slip walls; with no-slip walls the implicit step leaks scalar through the walls. |
| B8 | CalcIOFlow.F90:79 | The radiative outflow gradient for `dens` uses `udx3c(nz)` instead of `2*udx3c(nz)` (it is cell-centred, like vx and vy), so the scalar leaves the domain at half the wave speed. |
| B9 | SolvePressureCorrection.F90 | **Singular mean pressure mode.** The mode with i=1 and the zero z-eigenvalue makes a singular Neumann y-system that is factorised anyway. `wr` is about 1e-15, not exactly 0, so φ picks up a large arbitrary constant and pr loses precision over time. Fix: pin that mode. |
| B10 | CreateInitialConditions.F90 | The scalar initial blob is hard-coded at `k=241..279, j=1..30`. It is out of bounds when ny<30 and does nothing when nz<241. |
| A6 | um_ib.f90:409-435 | The x-periodic wrap builds interpolation segments across the whole domain, with no ±xlen shift, so a body touching x=0 or x=xlen gets wrong weights. |
| A7 | ImplicitAndUpdateTemp, DefineIBMObject | **The scalar IBM is incomplete.** There is no loop over the inside points, the body value `temb` is never assigned (it is 0), and DefineIBMObject only loops over l=1..3, so `npunfx(4)` is never set. |
| A8 | um_ib.f90:643-693 | Ray parity can be wrong when a ray passes through a shared edge or a silhouette edge. Edge hits count twice, and the absolute-tolerance deduplication can leave an odd count, flipping a whole column. This mainly affects grid-aligned STLs. |
| C4 | interp.F | **Restart regridding gets the y and z grids wrong.** y is treated as periodic and uniform, the z grid is rebuilt with length 1 instead of zlen, and the grid file does not record istr, strr, ylen or zlen. Changing the y stretching while keeping ny is therefore read silently onto the wrong grid. |
| C5 | ReadFlowField.F90, interp.F:111 | In an interpolated restart, the outflow plane is interpolated towards 0 (garbage for `dens`) instead of the outflow values, because the guard `kendo.ge.nzo` never fires. |
| C6 | mpi_routines.F, Dump3DFiles.F90 | HDF5 dataspace and property-list handles leak (`slabspace`, `filespace`, the fapl). Dump3DFiles leaks 4 per call, which accumulates over a long run. |
| C7 | Dump3DFiles.F90:48 | Movie names use `nint(time*1000)` with `i5.5`, so every frame overwrites the same file from t≥100. Frames also collide when tframe<0.001. |
| C8 | main.F90:270 | The blowup check needs both `vmax(1)>1000` **and** `vmax(2)>1000`, and NaN never trips it. |
| C9 | all OpenMP code | **The OpenMP build is broken.** `!$OMP&` continuations are ignored in free form (`.F90`), there are misplaced `END PARALLEL DO`s, and PRIVATE lists name variables that don't exist. MPI is initialised without thread support, but transposes are called inside `!$OMP SINGLE`. Only relevant with `-fopenmp`, which is off in the Makefile. |
| C10 | AuxiliaryRoutines.F90 | `alloc_stat` is read uninitialised when the array is already allocated. |

## Low

- **Stale index in `PerTridiagSolve`** (tripvmy_line.F): the last row uses the stale loop index `i` instead of `n1f`, the same bug as in RB_Slab_PointPart. It is harmless here because all callers pass constant coefficients.
- **First time step:** `aldto=alm(1)*dt` is used for every substep of the first step (TimeMarcher.F90:30).
- **Vertical velocity update:** SolveImpVZ_Z updates `vz(:,:,nz)` through the loop variable `kc` left over after the loop. This works, but is fragile.
- **STL reader:** ASCII only, with no EOF or missing-file handling. Reading stops at the first `endsolid`. bou.in names `wcatch4.stl`, which is not in the repository.
- **`ray.data`:** it is not checked against the current grid or STL, and it uses one record per integer.
- **Makefile:** module dependencies rely on the order of the object list (`make -j` can fail). `inimov.F`, `mkmov.F` and `HdfRoutines.F90` are dead or non-compiling.
- **Small issues:** `LocateLargeDivergence` does nothing; `mem_dealloc` misses arrays; OpenLogs rewinds a unit that is never opened; error messages are mislabelled.

## Speed

Measured at `-O2` on 1 rank with reference BLAS (`-lblas`, as in the Makefile):

| grid | total per 5 steps | pressure solve | of which the two DGEMMs |
|---|---|---|---|
| 64×64×128 | 3.2 s | 1.2 s (38%) | 0.84 s (27%) |
| 128×128×256 | 35 s | 16.5 s (47%) | 13.2 s (38%) |

1. **The pressure solve is O(N⁴).** For each of the nx+1 x-wavenumbers it does two dense `DGEMM`s of size ny×nz×nz, so the total cost scales as nx·ny·nz². That is why its share grows with the grid, and at bou.in's 256³ it will dominate.
   - **DCT in y (your suggestion) removes these products entirely when y is uniform (`istr=0`).** The y Laplacian with Neumann walls on a uniform staggered grid is diagonalised exactly by DCT-II/DCT-III (FFTW `REDFT10`/`REDFT01`), with eigenvalues `2(1-cos(π(j-1)/nym))·dx2q`.
   - The solve then becomes FFT in x plus DCT in y inside each z-slab (where the x-y plane is already local), the existing transpose, and a tridiagonal solve in z for each (i,j). The non-uniform z grid is fine in a tridiagonal solve. This also removes the eigenvector setup (`DGEEV`/`DGESV`) and its conditioning issues, and pinning the mean mode (B9) becomes trivial.
   - Expected effect at 128×128×256: the pressure solve drops from about 16.5 s to roughly 2–3 s, about 35–40% off the total time. The gain is larger at 256³.
   - For stretched y grids, the eigendecomposition could move to y (then z becomes tridiagonal), but the cost stays O(N⁴).
   - Independent of the DCT, linking an optimised BLAS (OpenBLAS or MKL) instead of reference `-lblas` should speed up the `DGEMM`s many times over at no code cost.
2. **The periodic tridiagonal solve in x** (`PerTridiagSolve`) takes 39% of the time gprof sees. It refactorises the same constant coefficients for every x-line. The fix used in RB_Slab_PointPart (factorise once per call, solve lines in blocks) gave a bit-identical speedup of about 7× on that routine.
3. **Transposes** (`PackZ_UnpackR` etc., about 13%) allocate their buffers and recompute counts on every call; these can be kept between calls. `SolvePressureCorrection` also allocates and zeroes `dpht` on every call.
4. **IBM setup:** every rank ray-casts the whole domain, O(Nx·Ny·N_tri) per component. This is setup-only now but slow for large STLs. Restricting it to each rank's slab, or binning triangles, would help and also fixes A5's memory use.
5. **Minor:** `CheckMaxVel` does 3 separate all-reduces where one would do; the z solves call `dgttrf` on every call.

## Recommended order

1. A1–A4: they make the STL case unusable.
2. B1–B5 (the scalar and momentum terms), then C1–C3 (restart).
3. The DCT pressure solve for uniform y, plus the tridiagonal speedup. Re-measure before going further.

## Fixes applied

All the high-severity items (A1–A5, B1–B6, C1–C3) are fixed. B8, B9, C5, the B10 bounds problem and the stale index in `PerTridiagSolve` are fixed too. The DCT pressure solve and the x-solve speedup are added.

| id | fix |
|---|---|
| A1 | The IBM target is now the current value at the interpolation point (`vxe=vx(ie,je,ke)`). Correcting the substep ratio of the time extrapolation (previous `al*dt`, history started from the field) was tried first: the STL case still blew up within the first steps, so the extrapolation was removed. `aldto` and the `*bo` arrays are gone (that also saves 4×`mpun` reals). |
| A2 | `isclive3d`/`int3d`: no periodic wrap in y. |
| A3 | A point with no valid wall crossing is forced to the body value (`distb=0`). |
| A4 | New module `ibm_mask` and `IBMMask.F90`. `SetupIBMMask` (called in main after the initial field) marks the forcing and inside points of each component, in the slab and in the transposed z layout, and flags the lines that contain them. The x, y and z implicit solves replace these rows by the identity (`TriMaskSolve`; the periodic x lines use `PerTridiagSolve` with per-line coefficients). Checked: after the implicit step, vx at the forcing points equals the target to 1e-16. (The scalar's inside points were left unmasked here; they are masked since the second pass, see A7.) |
| A5 | `ibgrid3d`, `tag3d` and `readgeo3d` stop with a message instead of overflowing `mpun`, `zcross` (now 1000) or `mpugeo`. The static arrays themselves are unchanged. |
| B1, B2 | ExplicitTermsTemp: factor 0.5 in x, y and z, `udx3m` in the interior z term, the boundary cells' extra `*0.5` removed, and the inflow cell uses `vz(kp)`. |
| B3 | `pec = ren*pra`. |
| B4 | ExplicitTermsVZ runs up to face `nzm`. |
| B5 | ExplicitTermsVX uses `vy(:,jc+1)` for the x-y flux. |
| B6 | `yc(j)` in the `istr=4` branch. Any `istr` other than 0, 4 or 6 now aborts. |
| B8 | `2*udx3c(nz)` in the scalar's radiative outflow gradient. |
| B9 | Mean pressure mode pinned (DCT path: `p(1)=0` for kx=ky=0; eigendecomposition path: first row of the y system for kx=0 and the near-zero z eigenvalue). |
| B10 | The blob's j range is capped at `nym`. It is still grid-index based, so it does nothing when nz<241. |
| C1, C2 | The interpolated restart reads `dens` from dataset 5 and `pr` from dataset 4, both interpolated as cell-centred. |
| C3 | The last rank writes the outflow file. `qbds`/`qbdn` are broadcast on restart. When nx or ny change, the 2-D inflow/outflow files cannot be read, so these planes are started from the interpolated field instead. |
| C5 | interp.F extrapolates the outflow plane, instead of interpolating towards the zero that ReadFlowField puts there. This made a restart that changes both ny (or nx) and nz fail the divergence check. |
| Low | `PerTridiagSolve` uses row `n1f`'s coefficients for its last row (this matters now that masked lines have variable coefficients). |

**Speed.**
- `SolveImpX` (new) replaces SolveImpVX_X and SolveImpVYZ_X. It factorises the constant periodic system once per call (`TriPerConstSetup`) and sweeps lines in blocks of 16. Only the lines that contain IBM points are solved one at a time.
- `SolvePressureDCT` (new) is used automatically when `istr=0`:
  - an x FFT and a y DCT-II in each z slab, using an FFTW `plan_many_r2r` on a plane buffer,
  - the existing transpose to x pencils,
  - a Thomas solve in z for every (kx, ky) pair, vectorised across kx,
  - the inverse DCT-III and inverse FFT.
  InitPressureSolver skips `DGEEV`/`DGESV` in this case. Stretched y grids keep the eigendecomposition solve.

### Verification

- Every build uses `-O0 -fcheck=all` with gfortran/OpenMPI/HDF5 and is bounds-clean.
- **STL case** (32×32×64 around `WCrf.stl`, dt=0.01, 100 steps): runs on 1, 2 and 3 ranks, and the final fields are bit-identical across rank counts. Before the fixes, this case stopped after about 12 steps.
- **Analytic bar** (`IRAY=-1`): runs.
- **DCT against eigendecomposition** (same build with the DCT switched off, 21 steps, 2 ranks, uniform and stretched z, `istr3=6`): velocities agree to 6e-13 and the scalar to 4e-15. Pressure differs only by a constant (the pinned mode), to 3e-10.
- **Restart on the same grid** (2 ranks, 21+21 steps against 42 continuous steps, with the scalar active): bit-identical, including the radiative outflow BC history.
- **Restart onto a new grid** (48×32×64, 32×48×64, 32×32×96, 32×48×96, 48×32×96): all run.

Timings at `-O2` on 1 rank with reference BLAS, analytic bar, "Total Iteration Time" (21 and 6 steps):

| grid | original | fixes, eigendecomposition solve | fixes + DCT |
|---|---|---|---|
| 64×64×128 | 12.4 s | 10.8 s | **6.9 s** (1.8× faster) |
| 128×128×256 | 41.4 s | 38.0 s | **20.6 s** (2.0× faster) |

The DCT path scales as N log N, so the gap keeps growing with nz.


## Medium fixes (second pass)

All the remaining medium items are fixed: A6–A8, B7, C4 and C6–C10.

| id | fix |
|---|---|
| B7 | The scalar's implicit solves use `betasc = dt/(2·pec)` (new, set in TimeMarcher) instead of `beta`. `SolveImpVXZ_Y(4)` also uses the adiabatic-wall coefficients `apscj/acscj/amscj`, so the implicit step matches the explicit term in ImplicitAndUpdateTemp for any Pr and wall type. |
| A7 | The scalar's inside points are forced to the body value, and they are now masked in the implicit solves like the velocity's. `temb` is a scalar read as an **optional last entry of `bou.in`** (a label line, then the value). Without that entry it is 0, so existing input files still work. DefineIBMObject now also builds the scalar's points (l=4, cell centres), and it aborts instead of overflowing `mpun`. |
| A6 | `int3d`: at i=1 and i=nx the x neighbour across the boundary is shifted by one period, so the segment spans two cells instead of the whole domain. The copy shifted the other way is also tested, so a body crossing x=0 is found from both sides. |
| A8 | `tag3d` casts each ray through a point offset from the grid line by about 1e-6 of the grid spacing, with an irrational x:y ratio, so a ray cannot pass exactly through a mesh edge or vertex. Each hit is then a real crossing, and the tolerance-based deduplication is removed. If the count is still odd, it retries with another offset (up to 4 times) and then warns that the STL may not be watertight. The ray's z extent covers the whole domain even when zlen>100. |
| C4 | interp.F compares the old and new grids in coordinates normalised to [0,1]. The old y and z grids are rebuilt with `gridnew`, which now also supports `istr=4`, and the new grid is taken from the model's own `xc/xm/yc/ym/zz/zm`. y no longer wraps: values beyond the outermost data point are clamped. `continua_grid.dat` gets a **fourth line `istr, strr`**. Older files without it are read as before (the current y grid is assumed, with a message). A change of the y stretching now triggers interpolation and restarts the inflow/outflow planes. A change of xlen, ylen or zlen stretches the field. |
| C6 | Every `h5dget_space_f` dataspace is closed, and so are the file dataspace and the file-access property list in `mpi_write_continua`/`mpi_read_continua` and Dump3DFiles. |
| C7 | Movie frames are named by frame number, `nint(time/tframe)`, with 8 digits. Names are unique for any tframe>0 and stay consistent across restarts. |
| C8 | The blowup check is `maxval(vmax)>1000`. CheckMaxVel also detects NaN (`ieee_is_nan`) and then sets `vmax` to `huge`, so the run stops. |
| C9 | **The OpenMP build compiles and gives the same results.** The `!$OMP&` continuations are rewritten in free-form syntax (`!$OMP ... &`), which makes the compiler apply the clauses that were silently dropped before. The PRIVATE lists are corrected, covering shared temporaries (`ammj/accj/appj`, `udx2`, `usujm`, `info`, the scalar's `ddn*`) and names that do not exist. The misplaced `END PARALLEL DO` (ImplicitAndUpdateVZ) and the missing one (ImplicitAndUpdateTemp) are fixed, and the two `DEFAULT(NONE)` regions are now `DEFAULT(SHARED)` with private lists. The `PARALLEL/SINGLE` wrappers around the MPI transposes in the z solves are removed, so only the master thread calls MPI. MPI is initialised with `MPI_THREAD_FUNNELED` when built with OpenMP. `nt` is initialised before the FFTW thread count. With `-fopenmp` you need `-lfftw3_omp` (noted in the Makefile). |
| C10 | `alloc_stat = 0` in every allocation helper. |

### Verification of the second pass

All builds use `-O0` with gfortran/OpenMPI/HDF5. The MPI-only build adds `-fcheck=all` and is bounds-clean.

- **Ranks:** the STL case (100 steps) gives bit-identical fields on 1 and 3 ranks.
- **OpenMP:** the same case on 2 ranks with 1 and with 4 threads per rank is bit-identical to the MPI-only build.
- **Scalar IBM (A7):** an analytic bar on a 2×1×2 domain has 64 scalar forcing points, and the scalar is exactly 0 at all 128 body cells after 50 steps.
- **Scalar with stretched y, no-slip walls and Pr=0.7 (B7):** runs.
  - The scalar undershoots to -0.41 against a maximum of 1.3. The code before this pass gives the same undershoot (-0.41), so it comes from the central advection of a sharp initial blob, not from these fixes.
  - The total scalar is about 4% lower than before, because the points inside the body are now held at `temb=0`.
- **Restart on the same grid:** bit-identical to a continuous run.
- **Restart onto a new grid with stretched y (C4):**
  - Nudging the stretching from 1.5 to 1.5000001 forces the interpolation path. The result matches a plain restart to 1.4e-6 in the scalar and 7e-4 in vx, everywhere except the last six z planes, where the outflow BC history restarts.
  - Changing ny (32→48), the stretching (1.5→2.5), and all of nx/ny/nz together with the stretching turned off all run.
  - A grid file without the new line restarts bit-identically to one with it.
- **Not tested:**
  - A6 and A8 have no direct test beyond the STL case running and staying rank-independent. No STL here touches x=0 or has grid-aligned edges.
  - C6 and C7 were not exercised (no movie output in these runs).


## IBM memory (third pass)

**What changed.**
- The IBM point lists (`indgeo`, `indgeoe`, `indgeoee`, `distb`) are allocatable.
  - They grow as points are added (`ibm_reserve`, doubling) and are trimmed to the final counts after setup (`ibm_trim`).
  - The hard limit `mpun` = 2,084,352 points is gone.
- `vbfx`, `vbifx` and `ntribfx` were written during setup but never read, so they are deleted.
- `ibgrid3d` builds only the calling rank's slab (`kstart..kend`).
  - Its tag array covers that slab plus one ghost plane, instead of four whole-domain integer arrays (one of them fed only commented-out code).
  - The per-point `int3d` work, which loops over all triangles, is now split across ranks instead of repeated on each.
  - The per-column ray casting in `tag3d` is still done for every (i,j) column on every rank.
- `ray.data` is written rank by rank in k order (`WriteRayData`), so the file is identical to the old whole-domain one.
- Reading `ray.data` (`ReadRayData`, `IRAY=0`) keeps only the local points.
- `ReportIBMCounts` prints the whole-domain counts and the largest per-rank list.

**Checks.**
- The STL case (32×32×64, 100 steps) is bit-identical to the previous code on 1 and on 3 ranks.
- `ray.data` written on 3 ranks is byte-identical to the one the previous code wrote on 1 rank.
- Reading it back on 2 ranks (`IRAY=0`) gives bit-identical fields.

**Effect, measured at 96×96×192 (`-O2`, setup plus one step, peak per rank):**

| ranks | VmPeak before | VmPeak after | VmHWM (resident) before | VmHWM after |
|---|---|---|---|---|
| 1 | 1022 MB | 520 MB | 341 MB | 338 MB |
| 4 | 810 MB | 326 MB | 114 MB | 111 MB |

The roughly 500 MB that goes away is virtual memory: the old static arrays were mostly never touched, so they cost address space rather than RAM. The earlier "about 600 MB per rank" in this report should be read that way. It matters where a scheduler or `ulimit -v` limits virtual memory.

Resident memory drops only when the body is large. Before, every rank held the whole-domain point lists, about 250 bytes per point index across all the old arrays. Now each rank holds only its own slab's points. For a body with a million IBM points on 16 ranks, that is roughly 250 MB per rank before and 16 MB after. The test body has about 6,000 points per component, so the difference is invisible here. Setup time is also unchanged on this small STL (2.8 s on 1 rank, 1.8 s on 4).


## Low items (fourth pass)

| item | fix |
|---|---|
| STL reader | New `ReadSTL` (um_ib.f90) replaces `readgeo3ddim`, `readgeo3d` and `readnormals`. **It reads binary STL** (detected by size: exactly 84+50n bytes, so a binary header that starts with "solid" is still recognised; little-endian) **and ASCII STL**. ASCII files are read line by line, keywords in any case, across any number of solids. A missing file, a truncated binary file, a malformed vertex line or a vertex count that is not a multiple of 3 stops the run with a message. The triangle array is allocatable and sized to the file, so the 45,000-triangle limit (`mpugeo`) is gone. Normals, barycentres and areas were read but never used, so they are no longer kept. |
| bou.in | Names `WCrf.stl`, which is in the repository, instead of `wcatch4.stl`, which is not. |
| ray.data | **New format `IBMRAY03`.** A header records the grid (n, istr, lengths, stretching), the STL name, its triangle count and the sum of its vertex coordinates. The points are written as array blocks, one per rank, instead of one record per integer. With `IRAY=0` the header must match bou.in, otherwise the run stops and says what differs. If the STL named in bou.in exists, it must be the one ray.data was made from. A file in the old format is still read, with a warning that it is not checked. |
| vz outflow update | SolveImpVZ_Z indexes `vz(:,:,nz)` explicitly instead of relying on the loop variable left over after the loop. |
| First time step (`aldto`) | Obsolete: `aldto` was removed with A1. |
| Makefile | `um_ib.o` now depends on the modules (it uses `ibm_param`), and InitArrays and SolvePressureCorrection depend on the `AuxiliaryRoutines` module, so `make -j` works. The dead `inimov.F`, `mkmov.F` and `HdfRoutines.F90` are deleted. |
| LocateLargeDivergence | It used to print nothing. Now, when the divergence check fails, every rank prints how many cells exceed `resid` and where its largest divergence is. QuitRoutine calls it on all ranks; before, only rank 0 ran it. |
| mem_dealloc | Also frees `dens`, `hro`, `ruro`, `dq`, the IBM lists, the STL and the IBM masks. The statistics arrays are freed whether or not `STATS` is defined, since InitArrays always allocates them. |
| OpenLogs | No longer rewinds unit 92, which is never opened (gfortran creates a `fort.92` for it). |
| Messages | The divergence failure no longer blames a singular matrix in SolvePressureCorrection. "velocities diverged" mentions NaN. The unused code 444 says nx, not ny or nz. The regridding ghost error names ReadFlowField instead of `inirea.F`. The header of MpiAuxRoutines.F90 names the right file. |
| Scalar blob (B10) | Placed in physical coordinates, z ≥ 0.97677·zlen and y ≤ 0.1171875·ylen. On the grid of the repository's bou.in that is exactly the original k≥241, j≤30; on other grids it now appears in the same place instead of nowhere. |

### Verification of the fourth pass

All runs use `-O0 -fcheck=all` and are bounds-clean.

- **Repository Makefile:** `make -j8` builds cleanly.
- **ASCII STL:** velocities and pressure are bit-identical to the previous code. The scalar differs only because the blob is now present on this grid.
- **Binary STL against ASCII (the same float32 vertices, upper-case keywords, split into two solids):** both read 172 triangles and give bit-identical fields.
- **ray.data:**
  - Reading it back on the same grid gives bit-identical fields.
  - A changed ny stops with the grid comparison.
  - An STL with one moved vertex stops with "made from a different STL".
  - A missing STL only warns.
  - An old-format file is read with a warning and gives bit-identical fields.
- **STL errors:** a missing STL and a truncated ASCII STL each stop with their message.
- **Divergence failure** (`resid=1e-30`, 2 ranks): both ranks print their count and the location of their largest divergence.


## Age of air, buoyancy and statistics (fifth pass)

These features come from a second version of the code (inflowmoba). They were rebuilt on the corrected code rather than copied, because the copies brought back bugs that were already fixed: the z flux used `udx3c` and the inflow face used `vz(kc)`; the implicit age solve used the momentum diffusivity (B7) and velocity wall coefficients; there was no IBM treatment; and the OpenMP continuation lines were the dropped `!$OMP&` kind.

**New entries in bou.in.** These are optional; without them the run behaves as before.

```
 TEMB
 0.0
 FCONV  IAGE  ISTAT
 0.0    0     0
```

| entry | meaning |
|---|---|
| `FCONV` | Boussinesq buoyancy: `+fconv*dens` in the vy (wall-normal) equation, with `dens` averaged to the vy face. It is added to the explicit terms, like the advection. 0 keeps the scalar passive. |
| `IAGE` | 1 solves the age of air `dage`. |
| `ISTAT` | 1 accumulates 3D statistics once `time > TSTA`. `TSTA` is now real; it used to be an integer, so 50.5 was truncated. `STAREAD=1` continues the statistics of the previous run. |

**Scalar routines.** `ExplicitTermsTemp`, `ImplicitAndUpdateTemp` and `SolveImpTemp_Z` became `ExplicitTermsScalar`, `ImplicitAndUpdateScalar` and `SolveImpScalar_Z`. They take the scalar, its RK arrays and its inflow/outflow planes as arguments. The temperature and the age go through the same code, so they share every earlier fix: `1/Pe` diffusivity in both the explicit and implicit parts, adiabatic side walls, the IBM masks, and the inflow/outflow fluxes.

**Age of air.** `dage` has a source of 1, is 0 at the inflow and has a convective (radiative) outflow condition like the temperature. On the IBM body it has zero normal gradient: each forcing point takes the value of its interpolation neighbour, and inside points are set to 0. A fixed age on a solid wall would make no sense. Restart files:

- `continua_dage.h5`, plus `qban` and `ddax2o` in `continua_outflow.h5`.
- If either is missing (an older run, or `IAGE` just switched on), the age starts at 0 and the run continues.

With `IMOVIE=1` the age also gets movie frames, `movie/aa_*.h5`.

**3D statistics** (`StatRoutines.F90`). These are sums over N samples, one sample every `tout` after `tsta`. Everything is at cell centres, with velocities interpolated from the faces, so Reynolds stresses follow directly, e.g. ⟨u′v′⟩ = `vxvy_me`/N − (`Vx_mean`/N)(`Vy_mean`/N).

- Datasets: the means of vx, vy, vz, pr, dens; their sums of squares (`*_rms`); `vxvy`, `vxvz`, `vyvz`; velocity×dens; `h31/h32/h33_me`, the x/y/z parts of the advective flux divergence of dens, discretised as in the solver.
- With `IAGE=1`, also the same set for the age (`do_*`, `v*do_me`).
- Dataset names follow inflowmoba, so existing post-processing can be reused. Note that inflowmoba kept the velocity means and variances at faces, and these are now at cell centres.
- The files are written with the restart files at the end of a run: `stafield_data.h5`, and `stafield_master.h5` with N (`averaging_time`), Re, Pr, fconv, tsta and the coordinates.
- Memory: 18 arrays, or 23 with age, at 8 bytes per cell each. That is about 2.4–3 GB in total at 256³, hence the switch.

**Monitors**, written every `tout` by rank 0:
- `nusse.out`: time, ⟨dens⟩, dens_out, ⟨age⟩, qinf, qout, the rms of vx, vy and vz, dt, age_out.
- `rms_vel.out`: time, the rms of vx, vy and vz, |u|_rms.

⟨·⟩ is the volume mean, weighted by cell volume. `*_out` is the flux-weighted mean over the outflow plane. In inflowmoba `rms_vel.out` divided the sum by `dx1·dx2·dx3`, which is not an rms; that is corrected here. These files were opened before but never written.

Restart files were already written only at the end of a run, and the statistics follow the same rule.

### Verification of the fifth pass

All runs use `-O0 -fcheck=all` and are bounds-clean.

| test | result |
|---|---|
| Defaults (`FCONV=0`, no age, no statistics) against the previous code, STL case, 100 steps, 1 and 3 ranks | bit-identical |
| `IAGE=1 ISTAT=1` with `FCONV=0` | velocities, pressure and dens bit-identical (age and statistics do not feed back) |
| Everything on (`FCONV=1`, hot body `TEMB=1`, age, statistics), 1 against 3 ranks | all 51 datasets (fields, age, statistics) bit-identical |
| Buoyancy: hot body, `FCONV` 0 against 1, 300 steps | mean vy in the warm fluid (dens > 0.05) rises from +0.022 to +0.116 |
| Age in plug flow (no body, free-slip, U=1, L=4, t≈10) | age = z to 1e-4 up to z=2, within 0.05 near the outflow (still settling); flat across x–y to 2e-15; ⟨age⟩=2.001, age_out=3.99 |
| One statistics sample (the last step) | every dataset equals the final fields at cell centres exactly |
| Restart: 100 steps against 50 + 50 with `STAREAD=1` | statistics (17 samples), age and flow bit-identical |
| Restart from a run without age, now with `IAGE=1` | the age starts at 0 and the run continues |
| Movie output and repository Makefile | `aa_*.h5` frames are written; `make -j8` builds |

The same restart test showed that the statistics were also sampled at the first step of every run, so a restarted run gained one extra sample. Sampling now happens only every `tout`. `h31/h32/h33_me` and the zero-gradient condition on the body were not checked against an independent reference.


## Namelist input (sixth pass)

The run parameters are now read from `input.nml`, a Fortran namelist, in place of `bou.in`. Entries are named and can come in any order, so a value can no longer end up in the wrong variable because a line is out of place. Any entry left out keeps its default. A misspelt name, or a missing grid size, length, `reynolds` or `dt`, stops the run with a message. The groups and entries are listed in README.md, and `input.nml` in the repository is the example; it replaces `bou.in`.

If there is no `input.nml`, the old `bou.in` layout is still read. Either way rank 0 writes the values used to `input_used.nml`; renaming that file to `input.nml` converts an old case. The user-facing names are clearer than the internal ones (`reynolds` for `ren`, `istr_y`/`str_y` for `istr`/`strr`, `noslip_lower` for `inslws`, `staread` for `starea`). The unused `nwrit` and `infig` are no longer inputs.

### Verification of the sixth pass

- **Old bou.in:** it is read as before, and the results are bit-identical to the previous code, here with buoyancy and age on.
- **Conversion:** the `input_used.nml` written from that run, renamed to `input.nml` (with no bou.in present), gives bit-identical restart files, age and outflow state included.
- **Example file:** the repository `input.nml` parses and runs, on a reduced grid.
- **Minimal file:** an `input.nml` with only the required entries and the STL name runs.
- **Errors:** a misspelt entry, a missing `&grid`, a missing `reynolds`, or no input file at all each stop the run with their message.

### Still open

- A6 and A8 have no direct test case, and C6/C7 (movie output) were not exercised.
- The per-column ray casting in `tag3d` still runs over the whole x-y plane on every rank (it could skip triangles above the slab, or bin them).
- Speed items 3–5 (buffers reused across transposes, IBM setup, `dgttrf` in every z solve).
