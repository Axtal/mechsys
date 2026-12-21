# MechSys — instructions for future agents

This file is loaded automatically by DSH for work in this repository. Read
[`MECHSYS_HANDBOOK.md`](MECHSYS_HANDBOOK.md) before making substantive changes.
The handbook is the durable code and verification reference.

## Memory scope: code only

Agent memory must contain **code facts**, not simulation records. Do not write
about an individual MechSys simulation or test campaign, including its name as
evidence, setup, inputs, outputs, timing, benchmark table, planned experiments,
expected results, or conclusions derived from the run. Report such observations
in the conversation or in a user-requested report; do not put them in
the agent memory files (`MEMORY.md`, `AGENTS.md`, and the skill copies).

What belongs in memory:

- architecture and data-flow facts;
- APIs, invariants, and ownership rules;
- working build/test commands;
- demonstrated code failure modes and the fix;
- code-level decisions needed to avoid regressions.

## First checks

1. Run `pwd`, `git status`, and inspect the relevant file before editing.
2. This checkout is `mechsys` at `/home/sergio/mechsys`; `mechsys` is a symlink
   to `lib/`.
3. **Do not assume `HEAD` is the optimized/correct baseline.** The working tree
   contains uncommitted DEM optimization changes. Never run `git reset`,
   `git checkout -- .`, or delete generated/untracked files without explicit
   permission.
4. **GPU capability is not guaranteed in an agent shell.** The kernel modules
   can be loaded while `/dev/nvidia*` is absent. Run `ls /dev/nvidia*` before
   planning a CUDA case, and do not report a GPU build or run you could not
   execute.
5. Read the current optimization reports before changing DEM, CUDA, LBM-DEM, or
   MPM performance code:
   - [`CPU_DEM_OPTIMIZATION_CHANGES.md`](CPU_DEM_OPTIMIZATION_CHANGES.md)
   - [`CUDA_OPTIMIZATION_CHANGES.md`](CUDA_OPTIMIZATION_CHANGES.md)
   - [`REDUCED_TEST_CU_03_PERFORMANCE.md`](REDUCED_TEST_CU_03_PERFORMANCE.md)
   - [`MPM_OPTIMIZATION_CHANGES.md`](MPM_OPTIMIZATION_CHANGES.md)

## Memory maintenance

At the end of a prompt, ask only: *did this prompt teach a durable code fact?*
If yes, update the owning file:

- `AGENTS.md` — short operational/code rules every session must see;
- `MECHSYS_HANDBOOK.md` — architecture, commands, exactness protocol, code
  traps;
- `MEMORY.md` — distilled code invariants and checklist;
- `SKILL.md` and `.agents/skills/mechsys/SKILL.md` — task-triggered code
  guidance; keep the two copies in sync.

Do not record individual runs or simulation conclusions. Do not add benchmark
tables, case-specific timings, parameter sweeps, or “case X showed Y” prose.
State the exact command only when the command itself is the durable code fact.
Run `git diff --check` after memory edits. Do not commit or push unless the user
explicitly asks.

## Build and test

Build from the test directory:

```bash
cd /home/sergio/mechsys/tdem
make -j8 test_periodic
make -j8 test_cu_01 test_cu_02 test_cu_03 test_cu_04

cd /home/sergio/mechsys/tlbmdem
make -j8 tlbmdem01 tlbmdem02
make -j8 tlbmdem_cu_01 tlbmdem_cu_02 tlbmdem_cu_03 tlbmdem_cu_04

cd /home/sergio/mechsys/tflbm
make -j8 tclbm01

cd /home/sergio/mechsys/tlbmmpm
make -j8 tlbmmpm01 tlbmmpm02
make -j8 tlbmmpm_cu_01 tlbmmpm_cu_02
```

Large tests are integration checks. For a smoke run, copy the source outside
the checkout and reduce the grid/`Tf`; do not modify the checked-in test just to
make it fast. Cite examples only by checked-in paths under `tdem/`,
`tlbmdem/`, `tflbm/`, `tlbmmpm/`, `tmpm/`, or `tlbm/`; do not cite external,
removed, or hypothetical files.
Running `mechsyscc --cpu` on a `.cu` source fails: the C++ driver does not
know the `.cu` extension and hands the file to the linker
(`file format not recognized`). Build a `.cpp` copy instead. The `-- -x c++`
shortcut does not work: `mechsyscc` places the forwarded flags before the
sources but the libraries come **after** them, so `-x c++` is still in effect
and g++ parses the `.so` files as C++ (`stray '\177' in program`). The CUDA path
is the normal one for `.cu`.

## FLBM / GPU fluid code facts

- `lib/flbm/Domain.h` contains the domain; `lib/flbm/lbm.cuh` contains the CUDA
  kernels. `D2Q9` with `iVec3_t(nx,ny,1)` is the 2-D GPU setup.
- `cudaFusedStreamMacro` zeroes `BForce` every step. A constant body force must
  be rewritten on the device (`dom.pBForce`) in the `Setup` callback before the
  collision; setting the host array once is not enough.
- `dom.Nthread` (constructor default 256) is the CUDA block size. The `Nproc`
  argument of `Domain::Solve` affects host packing/transfers on the GPU path.
- Custom kernels launched from `Setup`, including boundary kernels, must use
  `dom.Nthread` for both the block size and the grid. Use ceiling division:
  `(n+dom.Nthread-1)/dom.Nthread`; do not hard-code 256.
- Device population addressing uses
  `FLBM::FIDX(Ncells,Nneigh,il,k,ic)`. Do not add local copies of the
  direction-major index formula in test kernels.
- Both active CPU and GPU paths report the raw second moment,
  `u = sum_k f_k c_k / rho`. `StreamEFS_SRT` has a different convention and is
  not the path used by `Solve`; do not apply a blind half-force correction.
- Both `Domain` constructors set `G[i] = Gs[i] = 0`, `Rhoref[i] = 200` and
  `Psi[i] = 4` **only in the `Solver==NavierStokes` branch**. For the other
  solvers those arrays are allocated by `new double[Nl]` and never written, so
  a non-NavierStokes driver must set them itself; never treat an observed value
  as an initialized default there.
- **The step stages are hooks.** `lib/flbm/Domain.h` exposes
  `typedef void (*ptStage_t) (Domain & Dom, void * UserData);` — the same shape
  as `ptDFun_t` and as `lib/dem/domain.h`'s `ptFun_t` — and four public slots per
  backend: `pForce`, `pCollide`, `pStream`, `pStep` (CPU) with `pForceCU`,
  `pCollideCU`, `pStreamCU`, `pStepCU` under `#ifdef USE_CUDA`. All are `NULL`
  by default, which is the built-in dispatch, so a case that sets none behaves
  exactly as before the hooks existed. **They are free functions, not member
  pointers**: the earlier `ptCollide_t = void (Domain::*)()` could only rebind a
  method `Domain` already had, so no case could supply its own operator. Each
  hook replaces its own pass and gets `Dom.UserData` as context — one `void*`
  shared with `ptSetup`/`ptReport`, so a model keeps its state there
  (`SCGrid::Install` writes `Dom.UserData = st`) and no cast out of the domain
  is needed. Precedence in `Solve`: `pStep` (whole NavierStokes step, both
  backends, owns every swap) > `pForce`/`pCollide`/`pStream` individually >
  built-ins.
- **A hook must do exactly what the built-in it replaces does.** The CPU
  collide/stream swap `F`/`Ftemp` internally and `Solve` does not, so a CPU hook
  owns its swap; the CUDA launches only write `pFtemp` and `Solve` swaps
  `pF`/`pFtemp` around them, so a CUDA hook must not swap. `pStep` replaces the
  whole step including the swaps on both backends (on CUDA it must leave the
  post-step populations in `Dom.pF`). The force pass runs **before the
  collision** for any `Nl` and without the `|G|>1e-12` gate the built-ins have;
  it accumulates into `BForce` (`+=`) because the previous streaming pass
  already zeroed it.
- `SCGridForces.h` in `/home/sergio/tflbm_scgrid` is the reference user model
  (Peng-Robinson Shan-Chen grid forcing out of `~/ToSergio_suction`); it is a
  header like `lib/flbm/lbm.cuh`, never compiled on its own — a `.cu` includes
  it, its host entry points are `inline` and its `__global__` kernels are
  compiled by that `.cu`. Do not merge that fork's whole `Domain` copy into the
  library — install it through the hooks. Its EOS parameters are the POD
  `SCGrid::EOS`
  (`a, b, R, Tc, omega, kappa`), passed to `PsiPR` and defaulted by
  `SCGrid::Defaults`, so a case overrides only what it changes. `kappa` is the
  reference code's own per-component scaling of `p_EOS` (its `lbmaux.k`), not a
  factor of the printed equation. The folder carries three validation
  benchmarks: `bench_maxwell`/`bench_yl` for the Phys. Fluids study and
  `bench_solubility` for Sec. 4.2 of the CEJ study (Aryeni et al., Chem. Eng. J.
  546 (2026) 180026) -- a two-layer periodic D2Q9 box with an oil band in the
  middle half, measuring the dissolved CO2 mole fraction against the CO2
  partial pressure and against `Dom.Gmix`, the anchor being the paper's own
  equilibrium oil phase `rho1 = 7.75` / `rho2 = 1.88`. Its cross force uses
  `PsiMix(rho) = 1 - exp(-rho)` of that paper's Eq. (19), not the Peng-Robinson
  potential, and the reference's `G12 = 0.005` is `Dom.Gmix` with the same sign
  (positive = repulsive). That figure's own data points are digitized into
  `cej_fig2_data.csv` (axes read from the printed tick labels, marker centroids
  otherwise) and `bench_solubility --paper cej_fig2_data.csv` overlays them on
  the run, so the paper's series can be compared without an experiment table.
- **Driving a run from a case.** `Solve(Tf,...)` takes an *absolute* final
  time, not a step count: `Dom.Solve(Dom.Time+n, ...)` advances `n` steps from
  wherever the domain is, and a second call that passes a relative `Tf` runs
  nothing because `Time` is already past it. Each call reprints the solve
  banner, so a driver that steps in chunks either accepts the noise or
  redirects `stdout` while it runs. After a CUDA `Solve` the host `Rho`/`F`
  arrays lag the device (the only built-in download is in the output block):
  call `Dom.DnLoadDevice()` before measuring, and remember it does not restore
  `BForce`. Exceptions are thrown by pointer — `throw new Fatal(...)`, caught as
  `Fatal *` with `e->Cout()` and `delete e` (that is what `MECHSYS_CATCH`
  expands to), so `catch (Fatal &)` never matches.
- **The collision is selectable three ways, in this order:** `pCollide`/
  `pCollideCU` (a `ptStage_t`, wins when non-NULL), then `Dom.CollideMethod`
  (`LBMCollide`: `SRT` default, `MRTD2Q9`, `MRTD3Q15`), then the built-in
  (`CollideSC`/`CollideMP`, `cudaCollideSC`/`cudaCollideMP`). The plain switch is
  what a case normally sets; the hook is for a scheme of its own. `Solve` keeps
  streaming (and the `pF`/`pFtemp` swap on the GPU) outside the collide hook, so
  a user collide fills the output population array and nothing else. Swap
  convention as above: the CPU collide functions exchange `F` and `Ftemp`
  internally (`CollideSC`/`CollideMP` end with the `tmp` swap, `Solve` does
  *not* swap on that path), the CUDA ones only fill `Ftemp`. Forgetting the CPU
  swap silently streams the pre-collision state and looks like a physics bug.
  A scheme mismatch (`Nneigh` or `Nl` out of range) throws once at the top of
  `Solve`, not once per step.
- `Domain::CollideMRTD2Q9()` / `CollideMRTD2Q9_CU()` and
  `Domain::CollideMP_MRTD2Q9()` / `CollideMP_MRTD2Q9_CU()` are the shipped
  alternative: the D2Q9 multiple-relaxation-time collide, single component and
  multicomponent entry points of the same operator (Guo forcing from `BForce` in
  moment space). `CollideMethod == MRTD2Q9` routes by the layer count: `Nl == 1`
  to the single component one (which throws otherwise), more layers to the
  multicomponent one; at `Nl == 1` the two are bit-identical. The shared arithmetic is the
  host+device block at the top of `lib/flbm/lbm.cuh` (`MRTForwardD2Q9`/
  `MRTInverseD2Q9`/`MRTEquilibriumD2Q9`/`MRTCollideD2Q9`, compiled `__host__ __device__`
  under `USE_CUDA`), so the CPU and CUDA paths run the same code. `Domain.h`
  includes `lbm.cuh` unconditionally and everything in that file after the
  arithmetic is inside `#ifdef USE_CUDA`, so a CPU build only sees the
  arithmetic and the other includers (`lib/lbmdem/lbmdem.cuh`,
  `lib/lbmmpm/lbmmpm.cuh`, which include `lbm.cuh` before `Domain.h`) still get
  it. Limits: `Nneigh` must be 9 (D2Q9) and `Nl <= 3` (the kernel takes `Tau`
  from `lbmaux.Tau[3]`); both throw otherwise. The MRT relaxations are members
  with defaults `s_rho=1`, `s_e=1.1`, `s_sai=1.1`, `s_j=1`, `s_q=1.5` (plus
  `s_pi` for D3Q15). Unlike the built-in collide there is **no** entropic
  limiter, so MRT can leave negative populations. The `Domain::PosLim`
  D2Q9 positivity fallback is enabled by default (`true`; `lbmaux.PosLim` on
  CUDA) and scales the whole D2Q9 collision delta by the largest factor in [0,1] that keeps every
  candidate post-collision population non-negative when the pre-collision
  populations are non-negative; with zero mass moments (as in the SC model) it
  preserves the cell density; any candidate still negative after scaling is set
  to zero, as in the multiphase SRT fallback, and that repair changes the
  density. It is not an entropic limiter.
- **The MRT collide knows no model.** The case supplies its terms through two
  moment-space arrays, both **moment major**, `k*Nl*Ncells + il*Ncells + ic`,
  `Nneigh` entries per cell:
  - `MRTFrc` / `pMRTFrc`: extra **force** moments. They join `M F_src` inside
    the `(I - S/2)` factor, so the model writes the moment and not a rate — the
    library owns the relaxation. The reference scheme's improved forcing
    (its Eq. 14) is this channel.
  - `MRTSrc` / `pMRTSrc`: extra **source** moments, integrated exactly as they
    arrive, with whatever relaxation factor the model's own scheme wants. The
    reference scheme's surface-tension vector (its Eq. 23) is this channel.
  Moment-major is *not* the population order (`FIDX` is
  `(il*Nneigh+k)*Ncells+ic`, layer major), so do not copy a population index
  into either array. **They are data, not a pass**: the model fills them in its
  own force pass (`pForce`/`pForceCU`), which `Solve` always runs before the
  collide; there is no separate source hook. `SCGrid::CalcForce` ends with its
  `FillMRTSrc`, so the moments are published by the pass that already has psi
  and the intra-component force in cache, and the extra sweep a separate pass
  would cost disappears. Each `NULL` array silences only its own channel; both
  `NULL` is the plain operator. The lengths differ per scheme (9 vs 15) because
  the moment rows differ, so terms written for one lattice are meaningless on
  the other.
- `Domain::CollideMP_MRTD3Q15()` / `CollideMP_MRTD3Q15_CU()` and their kernel
  `cudaCollideMP_MRTD3Q15` are the D3Q15 mirror of the D2Q9 pair, sharing
  `MRTForwardD3Q15`/`MRTInverseD3Q15`/`MRTEquilibriumD3Q15`/`MRTCollideD3Q15`
  from `lib/flbm/lbm.cuh`. Those are the exact rational rows of the D3Q15 moment
  matrix and of its inverse, grouped so each shared diagonal sum appears once
  (the library carries no matrix: `tflbm/tclbm10` owns the 15x15 reference
  table); they are
  what a 15x15 matrix-vector product would produce. Moment rows are
  `(rho, e, e2, jx, qx, jy, qy, jz, qz, Nxx, Nyy-Nzz, Pxy, Pyz, Pxz, Txyz)`,
  relaxations `S = (s_rho, s_e, s_sai, s_j, s_q, s_j, s_q, s_j, s_q, s_nu x5,
  s_pi)` with `s_nu = 1/tau` and `s_pi` a member (default 1; the legacy D3Q15
  MRT used `8(2-1/tau)/(8-1/tau)`). It has **no** entropic limiter, and no
  model term of its own either: it integrates the caller's `MRTFrc`/`MRTSrc`
  like the D2Q9 pair, in the 15-moment layout. The layer split is the same as
  the D2Q9 one: `CollideMRTD3Q15`/`CollideMRTD3Q15_CU` are the `Nl==1` entry
  points (a guard that forwards, like `CollideMRTD2Q9`), and `Solve` selects
  them at `Nl==1` and `CollideMP_MRTD3Q15` above it.
  Verify it with `tflbm/tclbm10 --d3q15` (transforms against the library
  matrices, uniform fixed point, CPU vs GPU one collide, both entry points on
  one layer and the guard).
- `tflbm/tclbm05` is the single fracture flow case: D3Q15, `nx=100, ny=6,
  nz=10`, solid walls at `z=0` and `z=nz-1`, and the pressure drive as density
  boundary conditions (inlet `1.03`, outlet `1.0`) in the `Left_BC`/`Right_BC`
  kernels that `Setup` launches every step. One flat `main` (flags, domain,
  initial conditions, `Solve`), no run wrapper: `--mrt` (default) sets
  `Dom.CollideMethod = MRTD3Q15`, `--srt` the built-in SRT with `Sc = 0`, and
  `--profile` dumps `<FileKey>_prof.csv` (`z u_x`, the streamwise velocity
  averaged over the slab `nx/4..3nx/4` and all `y`). The remaining positional
  arguments are `Nproc nu dx dt`, and the `FileKey` is
  `single_<op>_t<tau>`, so a tau sweep is a shell loop over
  `nu = (tau-1/2) dx^2/(3 dt)` that keeps one output set per tau; `Report`
  writes `Time V_ave V_th V_ave/V_th` to the `.res`. At the same tau the SRT
  run reproduces the pre-MRT case bit for bit, so it is the baseline.
- **Forcing has two half steps, and the case must choose.** The moment source
  enters as `(I - S/2) M F_src`, which alone gives `(1 - s_j/2) dt F` of
  momentum per step, and `bool MRTVelShift` (default `false`) adds the
  `dt F/(2 rho)` half step to the equilibrium velocity — i.e. the reference
  scheme's Eq. 11. Three conventions, each with the momentum input it produces
  for a uniform forced flow (`u` after N steps over `N dt F/rho`):
  `MRTVelShift = true, s_j = 1` → 1 (the reference scheme, both half steps);
  `MRTVelShift = false, s_j = 0` → 1 (source only, full strength; what the
  legacy D3Q15 MRT did); `MRTVelShift = false, s_j = 1` → 1/2. So the default
  pair (`false`, 1) applies half the force: a forced MRT run that wants the
  analytic acceleration sets either the flag or `s_j = 0`, and the two are
  different schemes even though both conserve the momentum budget.
  `--mrt-noshift` in `test_scgrid` is the case-level switch for this.
- **MRT names carry their lattice scheme as a suffix**, because the module has
  two unrelated MRTs whose moment matrices are different sizes. Follow the
  existing `MD2Q9`/`WEIGHTSD3Q15` style (scheme appended, no separator):
  `MRTCollideD2Q9`, `CollideMRTD2Q9`, `CollideMP_MRTD2Q9`,
  `cudaCollideMP_MRTD2Q9` and `CollideMP_MRTD3Q15`. A new MRT for another
  lattice must be named the same way, never `CollideMRT` or `MRTCollide` alone.
  The legacy `lib/lbm` module is frozen: its own `CollideMRT(n,Np)` is still
  there, unused and not wired into its `Solve`, and flbm work must not add a
  selector or a caller to it (`tlbm/single.cpp` stays SRT).
- The flbm `Domain` carries **no** runtime MRT matrices: the `M`, `Minv` and `S`
  members, the `Inv(M,Minv)` in both constructors and the `lbm_aux.M`/`Mi`/`S`
  device mirrors are gone, together with the two legacy routines that read them
  (`CollideMRTD3Q15`, `cudaCollideSC_MRTD3Q15`). Both MRT collides are the
  expanded rational rows of `MRTCollideD2Q9`/`MRTCollideD3Q15`, so a domain
  construction no longer inverts a matrix, and the `MD2Q5`/`MD2Q9`/`MD3Q15`/
  `MD3Q19` statics are gone too (three had no definition). `tflbm/tclbm10`
  owns the 15x15 reference table the D3Q15 expansion is checked against.
- `Domain::Nproc` is initialised to 1 by every constructor; only `Solve` sets it
  from its argument. A CPU pass called before `Solve` therefore runs with
  `num_threads(1)`; set `Dom.Nproc` yourself to parallelise it. (Before this was
  fixed, `Nproc` was uninitialised for the whole pre-`Solve` window.)
- `Domain::DnLoadDevice` restores `F`, `Rho` and `Vel` but **not** `BForce`;
  read the device force through `dom.pBForce` (e.g. `thrust::copy` from a
  `thrust::device_ptr<real3>`).
- Shan-Chen forcing switches on inside `Solve` when `fabs(G[0]) > 1e-12`:
  `cudaApplyForcesSC`/`ApplyForcesSC` recompute the pair force into `BForce`
  every step from `psi = Psi*exp(-Rhoref/rho)` on the precomputed cell-pair
  list, so a Shan-Chen driver only sets `Dom.G[0]` and needs no `Setup`
  write-back (unlike a constant body force). The GPU path accumulates with
  `atomicAdd`, so Shan-Chen runs are not bitwise reproducible between GPU runs.
- `Solve` initialises `tout = Time` and writes the output block only when
  `Time >= tout` and `Time < Tf`, so `dtOut >= Tf` yields exactly one frame
  (`*_0000`) and a one-line diagnostics file. Drivers must require `dtOut < Tf`.
- `cudaCollideSC` (and `CollideSC`) set
  `tau = 0.5*(tau0 + sqrt(tau0^2 + 6*Q*Sc/rho))` with the constructor default
  `Sc = 0.17`, so the library default is **not** laminar BGK. A driver that
  wants BGK must assign `dom.Sc = 0` explicitly; at Sc=0 the Smagorinsky term
  vanishes identically and `tau == tau0`.
- Streaming is periodic on all three axes on both paths (`StreamSC` uses
  `(i + C + Ndim) % Ndim`, `cudaFusedStreamMacro` wraps with one conditional per
  axis). A fully periodic closure cell needs no boundary kernel; inlets, outlets
  and walls must all come from the `Setup` callback.
- `WriteXDMF` writes `Gamma` as the raw `IsSolid ? 1 : 0` mask (no smooth volume
  fraction) and `Density_0` is 0 inside solid cells. With `Nl = 2` each layer
  gets `Density_j`/`Velocity_j`; `Gamma` and `Nx/Ny/Nz` are written once (from
  layer 0), so per-layer solid masks must be kept equal by the driver.
- The CPU `Solve` path supports the same solvers as the GPU one: `Nl = 2`
  dispatches `ApplyForcesSCMP -> CollideMP -> StreamMP` (`lib/flbm/Domain.h`)
  and every CPU kernel loops with `#pragma omp parallel
  schedule(static) num_threads(Nproc)`, where `Nproc` is the last argument of
  `Domain::Solve`; the OpenMP runtime must allow at least that many threads
  (`OMP_NUM_THREADS >= Nproc`) or the run silently stays narrow. At large grids
  the CPU loop is memory-bandwidth bound, so wall time barely improves past a
  few tens of threads.
- SC coexistence at the library defaults (`G=-200`, `Psi=4`, `Rhoref=200`,
  measured via spinodal histogram): `rho_vapor ~ 75`, `rho_liquid ~ 1170`
  (layer units). Seeding a matrix at `rho ~ 0.1` next to a liquid disc makes
  the disc evaporate ~10% of its volume before the vapor equilibrates; seed
  the matrix at ~75 for a saturation-stable two-phase IC.
- The SC interface **thins the liquid density near walls**: with `Gs<0` the
  wetting-rim `rho` dips to ~0.49 `rho_in` within ~1.4 cells of the solid.
  Phase classification thresholds must sit below that (e.g. `0.25*rho_in`),
  not at `0.5*rho_in`, or the wetting film reads as the other phase.
- Periodic SC two-phase flow: the box-averaged per-phase flux carries a
  force-independent spurious-current contribution at saturation noise level,
  which can exceed the Darcy signal at small `gx`. Measure mobility as the
  flux derivative w.r.t. `gx` (same IC and seed run at `gx` and `2*gx`;
  `lambda = (q(2g)-q(g))/gx`) after a zero-force relaxation stage and on the
  late settled window only; a single-force quotient is noise-dominated.
  The two-phase flux response stays linear in `gx` only up to ~1e-5 (2.00x
  and 1.98x flux at 2x force); by 5e-5-1e-4 the mobility drops 15-30%, so
  larger forces are for visualisation only, not for measuring kr.
- **The `AdvectionDiffusion` solver is CUDA-only and gets no force hook.**
  `Solve` dispatches `LaunchCollideAD` (layer 0 fluid, layer 1 solute; it
  throws for `Nl==1`) only inside the `#ifdef USE_CUDA` branch — the CPU
  branch has no AD case. `cudaCollideAD` indexes `BForce[ic+il*Ncells]` per
  layer but reads `Vel[ic]` (layer 0 only), so a driven AD case must write
  `BForce = rho_0*g` for layer 0 and zero for layer 1 every step; and the AD
  branch never calls `pForce`/`pForceCU`, so that write belongs in
  the `ptSetup` callback (which `Solve` runs once per step before the
  collision). `WriteXDMF` names the solute dataset `Concentration`
  (`Rhonames[1]`), not `Density_1`.
- AD case `.h5` frames store **flat** datasets: `Concentration`/`Density`/
  `Gamma` are `nx*ny` with **i fastest** (load as `reshape(ny,nx)` giving
  `[iy,ix]`), `Velocity_j` is `3*nx*ny` **interleaved** `(cell,xyz)` (load as
  `reshape(-1,3)`). A square grid cannot disambiguate the order from a mask
  alone; check against known geometry.
- **`ptSetup`/`ptReport` and every stage hook receive `Dom.UserData`,** one
  `void*` shared by all of them (there is no separate force-pass pointer any
  more). A driver that installs callbacks without assigning `Dom.UserData`
  dereferences garbage inside them (segfault in the first output block, after
  the solve banner).
- Multicomponent (SCMP) facts: `Solve` runs `cudaApplyForcesSCMP` when
  `|G|` or `|Gmix|` is nonzero; the mixing pair force is `rho_il*Gmix*rho_il2`
  (solids swap in `Gs`), and `cudaCollideMP` collides every layer against the
  shared `Vmix = sum(rho_il V_il/tau_il)/sum(rho_il/tau_il)`. A gravity driver
  sets `BForce = rho*g` per layer in `Setup` every step (the fused stream
  zeroes it), exactly like `tflbm/tclbm03.cu`.
- **A symmetric mask plus a symmetric initial condition pins the wake mode.**
  With mirror-symmetric obstacles and the Poiseuille inlet profile the
  antisymmetric mode has no seed: the mirror asymmetry stays at round-off
  (~1e-14 over 2e5 steps) and no shedding appears even where the configuration
  is unstable. Any stability/instability driver must inject a finite
  perturbation into the initial condition (a transverse bump, or break the mask
  symmetry); do not conclude "stable" from an unseeded symmetric run.
- With `nu = u_mean*D/Re` at fixed `D` and `u_max`, `tau - 0.5 = 2*u_max*D/(3*Re)`,
  so a high-Re driver quickly sits within 1e-4 of the stability floor `tau = 0.5`
  (u_max = 0.03, D = 40, Re = 4e4 gives tau = 0.50006). Near that floor the
  Smagorinsky term of `cudaCollideSC` dominates the effective viscosity, so
  `Sc = 0` and `Sc = 0.17` are different methods, not two damping levels: only
  the resolved scales change and `Sc = 0` runs close to the edge of stability.
- No adaptive block-size controller exists. Do not add or assume
  `AdaptiveNthread`/`AdaptNthread*` fields.
- One-off cases should be compiled outside the checkout with `mechsyscc`; do
  not add them to `tflbm/` unless they belong in the library test suite.

## MPM / LBMMPM code facts

- CPU MPM `Node` is `alignas(64)`; hot fields stay in the first cache line.
  `Node::Reset` deliberately leaves `Vn`/`Sn` alone. `FillShapeCache3D` must
  keep the same multiplication order as `GIMP3D`/`BSpline*3D`.
- CUDA MPM hot node fields are SoA (`pMass/pMn/pFn/pVn/pValid`). The scatter
  builds the touched-node list with `atomicExch` + `atomicAdd`; the previous
  list is reset first and the device counter is ping-ponged. Reset/solve launch
  over `Nnodes` and exit early on the device count.
- Keep the final `cudaDeviceSynchronize()` in `MPM::Domain::Solve`; otherwise
  the reported solve time covers only queued work.
- `ParticleCU` holds 64 nodes per particle, the cubic B-spline limit.
  Quadratic/GIMP normally use 27; a larger GIMP particle needs 125.
- The CPDI branch (`BodyMesh != NULL`) launches
  `cudaResetNode -> cudaCornerToNode -> cudaParticleToNodeCPDI ->
  cudaSolveNode -> cudaMoveCorners -> cudaNodeToParticleCPDI`. Keep the order
  matching `OneStepCPI`.
- `AddRectangularBeamMesh` must keep the exact Cartesian vertex positions.  The
  former random vertex jitter changed the initial mass and grid spacing and was
  removed; do not reintroduce it.
- LBMMPM CUDA is D3Q15-only and keeps `MPMDOM.OneStepCPI` on the CPU. Build it
  with `--fmad=false`; without it the facet-edge `Gamma` classification differs
  from the CPU.
- MechSys host/CPU code is double. CUDA precision is selectable with
  `USE_GPU_DOUBLE`; `mechsyscc` and CMake enable it by default.
- The legacy ghost-population copy in the facet kernel is not a validated
  closure and must not be reintroduced as a physics fix.

## Exactness rules

- Compare against a **clean worktree of `HEAD`**, not against the modified
  working tree.
- For CPU DEM, check exactness at `Nproc=1` by comparing **HDF5 datasets**, not
  whole-file MD5. HDF5 container metadata is not deterministic.
- CPU MPM follows the same rule: build the reduced driver against a copy of the
  pre-change headers and compare HDF5 datasets at `Nproc=1`.
- At `Nproc>1`, CPU force accumulation order is thread-order dependent; small
  last-digit differences are expected, not automatically a regression.
- CUDA `test_cu_03/04` use `atomicAdd`; the baseline is non-deterministic. Do
  not claim bitwise equality for those GPU runs.
- Run the intended verification window before making an accuracy claim. State
  clearly whether the code compiled, ran, matched a baseline, or was faster.

Useful comparison pattern:

```python
import h5py, numpy as np
b = h5py.File("baseline.h5", "r")
o = h5py.File("optimized.h5", "r")
for k in b:
    if isinstance(b[k], h5py.Dataset) and not np.array_equal(b[k][()], o[k][()]):
        print("DIFF", k)
```

## Hot-path invariants

1. **Preserve candidate-list order.** Contact forces are accumulated in list
   order. Sorting `L` changes floating-point results even if contacts are
   identical. Sorted distances, if used, must remain separate from `L`.
2. **Keep the baseline `Distance` arithmetic.** Do not replace full distance
   calculations with cached normals or squared-distance variants in
   `_update_contacts`. `Distance2` is only an early rejection in the force loop.
3. **The CPU Verlet cutoff uses `4.0 * ContactDispGlobal()`.** Do not lower it
   without a new safe derivation and an exact `Nproc=1` comparison.
4. **Do not sort the contact list or change the original `(i,j)` push order.**
5. **CUDA movement:** keep the separate `pTranslate` + `pRotate` fallback for
   custom movement and for cases where the fused movement kernel is not valid.
6. **CRLF:** `tdem/test_cu_04.cu` has CRLF line endings. Do not rewrite it with
   an editor that normalizes line endings.
7. **Shared headers affect CPU, CUDA, and LBM-DEM.** After changing
   `lib/dem/*`, build at least one CPU target, one CUDA target, and the relevant
   LBM-DEM target.
8. **No physics shortcuts.** Broadphase rejections must be conservative; remove
   an uncertain rejection rather than risk a missed contact.
9. **Clean warnings.** Do not add new warnings in MechSys code.
10. **Rotation caches are derived state.** `Particle::wrot` and `Qc` are
    refreshed by `CalcProps`, `InitializeVelocity`, `Rotate`,
    `Domain::UpdateContacts`, and after a user `Setup` callback. A custom GPU
    kernel that changes `Q`/`w` must refresh `DPar[].wrot`/`Qc`.
11. **CUDA MPM hot path.** Do not remove `pValidNumberPrev`; the two-counter
    setup is part of the scatter/reset contract. Hot node fields stay SoA.
12. **No adaptive controllers.** `AdaptiveNthread` and `AdaptiveAlpha` are not
    implemented; do not reintroduce them without a separate design and user
    request.

## Performance work

- Measure on the same machine, input, and thread count before recommending a
  change; report solve time separately from wall time.
- Do not reuse a stale benchmark or transfer an optimum from another problem
  size. Re-check occupancy after register/layout changes.
- Performance findings belong in the conversation or a user-requested report,
  **not** in agent memory. Record only the code change and its invariant.
- For CPU Voronoi exactness derive the reduced input from `tdem/tper.inp`
  (set `ptype=voronoi` and the box); build with the normal test targets.

## Preferred working style

- Keep documentation in the existing root markdown files; do not add a `docs/`
  tree or another top-level structure.
- Reply in English unless the user asks otherwise.
- Give explicit commands and file paths. Distinguish “compiles”, “runs”,
  “matches baseline”, and “is faster”.
- If a verification was not done, say so.
