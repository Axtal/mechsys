# MechSys Engineering Memory

## Scope: code only

This memory records **code facts**: architecture, APIs, invariants, build
commands, failure modes, and implementation decisions. It must not record
individual MechSys simulations or test campaigns, including their inputs,
outputs, timings, benchmark tables, planned experiments, expected behaviour, or
conclusions derived from a run. Report measurements in the conversation or in a
user-requested report; do not add them here.

The detailed architecture and verification procedures remain in
[`MECHSYS_HANDBOOK.md`](MECHSYS_HANDBOOK.md). Operational rules are in
[`AGENTS.md`](AGENTS.md).

## 1. Orientation

- The real headers are in `lib/`; `mechsys` is a symlink to `lib/`. Include
  headers as `<mechsys/dem/...>`.
- There is no single MechSys executable. Tests under `tdem/`, `tlbmdem/`,
  `tflbm/`, `tlbmmpm/`, `tmpm/`, and `tlbm/` are the entry points.
- Cite example code only by checked-in paths under those directories. Do not
  cite external, removed, or hypothetical source files in this memory.
- Build individual targets from their test directory:
  ```bash
  cd tdem
  make -j8 test_periodic
  make -j8 test_cu_01 test_cu_02 test_cu_03 test_cu_04

  cd ../tlbmdem
  make -j8 tlbmdem01 tlbmdem02
  make -j8 tlbmdem_cu_01 tlbmdem_cu_02 tlbmdem_cu_03 tlbmdem_cu_04
  ```
- Do not assume `HEAD` contains the working-tree optimization changes. Check
  `git status` before comparing against a baseline.
- Read an existing file before replacing it. `tdem/test_cu_04.cu` uses CRLF
  line endings; do not rewrite it with a tool that normalizes them.

## 2. The DEM solve cycle

The order in `DEM::Domain::Solve` is important:

1. reset particle forces and torques, including fixed `Ff`/`Tf`;
2. evaluate current interactions;
3. accumulate force/torque per particle;
4. translate and, if enabled, rotate particles;
5. compute `maxdis` from the current vertices and `Vertso`;
6. rebuild interaction/Verlet lists when `maxdis > Alpha`;
7. advance `Time` and `iter` once.

`MaxDisplacement()` is measured from the last `ResetDisplacements()`, called
while rebuilding contacts. The CPU cutoff therefore uses accumulated
`ContactDispGlobal()`, not a single-step bound.

`Domain::CalcEnergy` and `Domain::BoundingBox` scan **all** particles,
including free particles outside the region of interest. Filter the active set
explicitly when that is not what is wanted.

Periodic DEM boxes use `Xmin/Xmax`, `Ymin/Ymax`, and `Zmin/Zmax`.
`ResetDisplacements` wraps free particles and the linked-cell search uses the
same flags. `CInteracton` applies periodicity only when both particles are free,
so fixed walls remain non-periodic. Fixed planes must span the periodic length
plus `4*maxd`; keep boundary planes non-free (`FixVeloc` without `FixFree`).

`Domain::Save`/`Load` persist `xb` and `wb` with positions, velocities, flags,
shapes, interactions, and friction history.

Two optional DEM features sit beside the default cycle and are chosen per
domain, not per call. `UseVelocityVerlet` selects velocity Verlet through
`SelectStages()`, which installs `pPreForce`/`pCalcForce`/`pPostForce` once
before the loop (`SetEnergyBalance` re-runs the kernel choice at the end, so
parse order does not matter); `EnergyBalance` points the contact kernels at
variants that also record `Epot`/`dEvis`/`dEfric`/`Nc`/`NormalOverlap` and is
bit-identical to the baseline on the CPU. `SphereCoulombMode` selects the
sphere tangential law: 0 legacy elastic cap with dashpot, 1 LAMMPS total-force
cap, 2 PFC with the tangential dashpot off while sliding, 3 Yade total normal
limit with an elastic tangential cap; set it with `SetSphereCoulombMode`
(validates 0..3) or `SetDEMCoulombMode` on a coupled domain, and `Save`/`Load`
carry `/SphereCoulombMode`. The CPU `CInteractonSphere` implements all four;
the CUDA kernels read the mode but implement only 0 and 1, clamping 2/3 to 0
with a one-shot warning in `UpLoadDevice`. The laws differ only through the
dashpot terms -- which normal force the limit uses (`mu*|Fn_elastic|` for 0/2,
`mu*|Fn_total|` for 1/3), which tangential force triggers sliding (total for 1,
elastic for 0/2/3), and whether the tangential dashpot acts while sliding (only
2 drops it) -- so with `Gt=0` and no normal relative velocity they coincide.
`Domain::Solve` reports all three settings in its banner, next to the Verlet
distance, via `SphereCoulombModeName`; drivers must not echo them. `FreePar`, `NoFreePar`, and
`Particle::Index` are derived; `Solve()` rebuilds them after `Initialize()`.
Particles added after a `Load()` need `InitializeVelocity(dt)` before `Solve()`.

## 3. CPU Voronoi hot path

Exactness-critical rules:

1. Do not sort candidate lists. Contact forces accumulate in list order.
2. Use the original `Distance` arithmetic for real contacts; `Distance2` is
   only an early rejection.
3. Keep the conservative cutoff `Rsum + 4.0*ContactDispGlobal()`. Do not lower
   it without a new derivation and an exact `Nproc=1` comparison.
4. Do not change the original `(i,j)` contact push order.
5. Broadphase rejections must be conservative; remove an uncertain bound.

Optimizations compatible with those rules:

- per-thread force/torque accumulators plus an OpenMP reduction;
- build-time feature distances used for rejection before full distance;
- safe AABB/plane broadphase in `Overlap`;
- fused old/new orientation passes in `Particle::Rotate`;
- particle-level rotation caches (`wrot`, `Qc`);
- one friction-map lookup per interaction.

## 4. Rotation caches

`Particle` owns:

```cpp
Vec3_t       wrot;        // Rotation(w,Q)
Quaternion_t Qc;          // Conjugate(Q)
Vec3_t       wrot_source; // w used for the cache
Quaternion_t Qc_source;   // Q used for the cache
```

Refresh points:

- `Particle::CalcProps()`;
- `Particle::InitializeVelocity()`;
- `Particle::Rotate(double dt)` after installing the new `Q`;
- `Domain::UpdateContacts()` and after a user `Setup` callback, through
  `UpdateRotCacheIfChanged()`.

The interaction force path reads `P1->wrot`, `P2->wrot`, `P1->Qc`, and
`P2->Qc`; there are no per-interaction `Wrot*/Qc*` fields.

On CUDA:

- `UploadParticle` copies host caches into `DynParticleCU`.
- `DnloadParticle` copies device caches back and updates source snapshots.
- `Domain::UpLoadDevice` calls `UpdateRotCacheIfChanged()` before packing.
- Device `Rotate`/`MoveParticles` kernels refresh device caches after changing
  `Q`/`w`.

A custom GPU kernel that changes `Q`/`w` must do the equivalent of

```cpp
Rotation (DPar[ic].w,DPar[ic].Q,DPar[ic].wrot);
Conjugate(DPar[ic].Q,DPar[ic].Qc);
```

If host code assigns `Q` or `w` directly and then calls a force routine outside
the normal solve paths, call `Particle::UpdateRotCache()` first.

## 5. CUDA DEM

- `DynParticleCU` and the particle/vertex/interaction arrays remain AoS. The
  force kernels consume several fields of the same particle, and vertex records
  are compact `real3`.
- The default force dispatch uses `CalcForceEEPre`, `CalcForceVFPre`, and
  `CalcForceFVPre`; `pForceVV` stays on its normal path. Alternate kernels are
  selected through function pointers.
- `pMove = MoveParticles` is the default combined translation/rotation path.
  `pMove = NULL` keeps the separate `pTranslate` + `pRotate` fallback; do not
  remove it, because custom movement relies on it.
- `MaxD` writes one partial maximum per block; the host reduces only those
  block entries.
- The outer solve loop owns `Time`/`iter`; CUDA receives the authoritative
  values through `SetClock` once per step. Do not add independent clock
  increments in DEM or LBM substeps.
- `Nthread` is a launch parameter. Verify occupancy after register-heavy kernel
  changes; a large block can fail even when smaller blocks work.
- No adaptive block-size controller exists. There is no `AdaptiveNthread` or
  `AdaptNthread*` field; use a fixed `Nthread`.
- CUDA `test_cu_03/04` use `atomicAdd`; their baseline is non-deterministic.
  Do not claim bitwise equality for those GPU runs.

## 6. LBM-DEM and FLBM

`lib/lbmdem/Domain.h` couples `LBMDOM` and `DEMDOM`. The enclosing solve loop is
the single authority for `Time`/`iter`: advance once per outer step and publish
the same values to CUDA through `SetClock`. Do not increment clocks in either
substep.

FLBM code facts:

- `lib/flbm/Domain.h` is the fluid LBM; `lib/flbm/lbm.cuh` holds CUDA kernels.
- `D2Q9` with `iVec3_t(nx,ny,1)` is the 2-D GPU setup.
- `cudaFusedStreamMacro` resets `BForce` every step. A constant body force must
  be rewritten on the device (`dom.pBForce`) in the `Setup` callback.
- Device population addressing uses
  `FLBM::FIDX(Ncells,Nneigh,il,k,ic)`. Do not duplicate the direction-major
  index formula in test kernels.
- Both active CPU and GPU paths report the raw second moment,
  `u = sum_k f_k c_k / rho`. `StreamEFS_SRT` has a different convention and is
  not the path used by `Solve`; do not apply a blind half-force correction.
- Both constructors set `G[i]=Gs[i]=0`, `Rhoref[i]=200`, `Psi[i]=4` only in the
  `Solver==NavierStokes` branch; other solvers leave them uninitialized.
  Shan-Chen forcing switches on in `Solve` when `fabs(G[0])>1e-12`;
  `cudaApplyForcesSC`/`ApplyForcesSC` rebuild `BForce` from
  `psi = Psi*exp(-Rhoref/rho)` every step, so a Shan-Chen driver only sets
  `Dom.G[0]` (no `Setup` write-back needed). GPU force accumulation uses
  `atomicAdd`: Shan-Chen GPU runs are not bitwise reproducible.
- `Solve` sets `tout = Time` and writes only while `Time < Tf`, so `dtOut >= Tf`
  yields a single frame; `dtOut < Tf` is a driver precondition.
- The step stages are hooks: `ptStage_t` is
  `void (*)(Domain & Dom, void * UserData)`, and the slots are `pForce`,
  `pCollide`, `pStream`, `pStep` (CPU) plus `*CU` twins under `#ifdef USE_CUDA`;
  all `NULL` is the built-in dispatch. They are free functions, not member
  pointers: the old `ptCollide_t = void (Domain::*)()` could only rebind an
  existing `Domain` method, which cannot express a user operator. Every hook
  gets `Dom.UserData` (the same `void*` as `ptSetup`/`ptReport`; the separate
  `UserForceData` is gone), so the model state travels in the argument.
  Precedence: `pStep` (whole NavierStokes step, owns every swap on both
  backends) > the three individual hooks > built-ins. A hook must do exactly
  what the built-in it replaces does; the force pass runs every step before the
  collision, for any `Nl`, with no `|G|` gate, and accumulates into the
  already-zeroed `BForce`. `FLBM::Domain` is a single translation unit (its
  headers define non-inline symbols), so an out-of-tree model is `#include`d by
  the driver, never linked as a second object.
- `Nproc` is initialised to 1 by every constructor and only `Solve` overwrites
  it; a CPU pass called before `Solve` is serial unless the caller sets
  `Dom.Nproc`. `DnLoadDevice` restores `F`/`Rho`/`Vel` but not `BForce`, and it
  runs only in the output block, so after a CUDA `Solve` the host arrays lag
  the last written frame, not the final step; a case that measures the state
  calls `Dom.DnLoadDevice()` itself after each `Solve`.
- `Solve(Tf,...)` takes an absolute final time: `Dom.Solve(Dom.Time+n, ...)`
  advances `n` steps, and a chunked driver must pass `Dom.Time + n` every time
  or its later calls do nothing. The two benchmarks in `/home/sergio/tflbm_scgrid`
  (`bench_maxwell`, `bench_yl`, sharing `bench_common.h`) use that idiom, mute
  the per-call banner, and measure only after `DnLoadDevice`.
- The reference user model in `/home/sergio/tflbm_scgrid` is `SCGridForces.h`,
  a header (host entry points `inline`, kernels compiled by the including
  `.cu`) like `lib/flbm/lbm.cuh`; it keeps its EOS
  parameters in the POD `SCGrid::EOS` (`a, b, R, Tc, omega, kappa`), passed to
  `PsiPR` and defaulted by `SCGrid::Defaults`; `G`, `Gs`, `Gmix` stay on the
  domain. `kappa` is the reference code's own per-component scaling of `p_EOS`
  (its `lbmaux.k`), not a factor of the printed equation.
- The collide slot is `pCollide`/`pCollideCU` (same `ptStage_t`), `NULL` for the
  built-in BGK dispatch (`CollideSC`/`CollideMP`, `cudaCollideMP` with shared
  `Vmix`, entropic limiter, Smagorinsky). `Solve` streams outside the hook.
  **Hand-over convention differs by backend**: the CPU collide functions swap
  `F`/`Ftemp` internally (and `Solve` does not swap there), the CUDA kernels
  only write `Ftemp` and `Solve` swaps `pF`/`pFtemp`. A CPU user collide that
  forgets the swap silently streams the pre-collision state.
- `Dom.CollideMethod` (`LBMCollide`: `SRT` default, `MRTD2Q9`, `MRTD3Q15`) is
  the plain switch that `Solve` resolves after `pCollide`/`pCollideCU`: hook >
  switch > built-in, so the default stays byte-identical and a callback is
  never overridden. A scheme mismatch throws once at the top of `Solve`.
- The D3Q15 MRT pair is `Domain::CollideMP_MRTD3Q15`/`_CU` plus the `Nl==1`
  entry points `CollideMRTD3Q15`/`_CU` (guards that forward, like
  `CollideMRTD2Q9`; `Solve` picks them at `Nl==1`) (kernel
  `cudaCollideMP_MRTD3Q15`), sharing `MRTForwardD3Q15`/`MRTInverseD3Q15`/
  `MRTEquilibriumD3Q15`/`MRTCollideD3Q15`, which are the exact rows of
  the 15x15 moment definition (the library carries no matrix; `tflbm/tclbm10`
  owns the reference table) and its inverse. No entropic limiter. Regenerate, never
  hand-edit; check with `tflbm/tclbm10 --d3q15`.
- Both MRT collides are model free: the model's terms come from two arrays,
  `MRTFrc`/`pMRTFrc` (force moments, inside the `(I-S/2)` factor, so the model
  writes the moment and the library owns the relaxation) and
  `MRTSrc`/`pMRTSrc` (source moments, integrated as written, so the model owns
  every factor there). Same layout for both, `k*Nl*Ncells + il*Ncells + ic`,
  moment major, not the `FIDX` population order. They are **data, not a
  pass**: the model fills them in its own force pass (`pForce`/`pForceCU`),
  which `Solve` always runs before the collide; there is no source hook any
  more. `SCGrid::CalcForce` ends with its `FillMRTSrc`, so the publication
  reuses the psi and intra-component force the pass already computed instead of
  paying a second sweep. Each `NULL` silences one channel; both `NULL` is the
  plain operator. Two channels are needed because both kinds of term land in
  the same moment rows (1 and 2) and only their bracket placement differs. A
  9-entry array is D2Q9 only and a 15-entry one D3Q15 only.
- `MRTVelShift` (default off) selects the equilibrium velocity of the MRT
  forcing: off is the raw shared second moment (so `s_j = 1` applies half of
  `dt F`), on adds the `dt F/(2 rho)` half step of the reference scheme (so
  `s_j = 1` applies all of it). `s_j = 0` with the flag off applies all of it
  through the source instead. The same flag governs both lattices and both
  backends.
- MRT forcing enters as `(I - S/2) M F_src` with the raw second moment as the
  equilibrium velocity, so the momentum input per step is `(1 - s_j/2) dt F`:
  `s_j = 0` gives all of it, `s_j = 1` (the default) half.
- Shipped alternative collide: the D2Q9 MRT scheme, with two entry points of one
  operator, `Domain::CollideMRTD2Q9`/`CollideMRTD2Q9_CU` (single component,
  `Nl == 1`, throws otherwise) and `CollideMP_MRTD2Q9`/`CollideMP_MRTD2Q9_CU`
  (multicomponent); `CollideMethod == MRTD2Q9` routes by `Nl` and the two are
  bit-identical at `Nl == 1` (Guo forcing from `BForce`, Li's improved
  forcing in moments 1-2, optional `sigma_ff`/`gamma_q` surface-tension terms),
  sharing the `FLBM_HD` block at the top of `lib/flbm/lbm.cuh`
  (`MRTForwardD2Q9`/`MRTInverseD2Q9`/`MRTEquilibriumD2Q9`/`MRTCollideD2Q9`) between host and
  device; `Domain.h` includes `lbm.cuh` in every build and that file keeps all
  its CUDA code inside `#ifdef USE_CUDA`. D2Q9 and `Nl <= 3` only
  (`lbmaux.Tau[3]`), both throw otherwise. Relaxations are members: `s_rho=1`,
  `s_e=1.1`, `s_sai=1.1`, `s_j=1`, `s_q=1.5`, `gamma_q=0`. The `sigma` terms
  need the per-cell psi and intra-component force, which the library cannot
  derive from an arbitrary EOS, so the caller owns `Vec3_t * FIntra` /
  `double * PsiFld` (host) and `real3 * pFIntra` / `real * pPsiFld` (device),
  flat `il*Ncells+ic`, published every step by the force pass; `NULL` is fine
  while `sigma_ff` and `gamma_q` are zero. No entropic limiter, so populations
  may go negative.
- MRT symbols carry their lattice scheme as a suffix (`MD2Q9`, `MRTCollideD2Q9`,
  `CollideMP_MRTD2Q9`, `cudaCollideMP_MRTD2Q9`, `CollideMP_MRTD3Q15`,
  `CollideMRTD3Q15`): the
  module has two MRTs with different-size moment
  matrices, so a bare `CollideMRT`/`MRTCollide` is never acceptable.
- The flbm `Domain` has no runtime MRT matrices: `M`/`Minv`/`S`, the
  `Inv(M,Minv)` in both constructors, `lbm_aux.M`/`Mi`/`S` and the two legacy
  routines (`CollideMRTD3Q15`, `cudaCollideSC_MRTD3Q15`) are gone, and so are
  the `MD2Q5`/`MD2Q9`/`MD3Q15`/`MD3Q19` statics: no matrix in the library, the
  reference table lives in `tflbm/tclbm10`.
- Collide kernels use `tau = 0.5*(tau0 + sqrt(tau0^2 + 6*Q*Sc/rho))` with
  default `Sc = 0.17`; BGK requires an explicit `dom.Sc = 0`.
- Streaming is periodic on all axes on both paths; a periodic closure cell
  needs no boundary kernel, all other BCs go through the `Setup` callback.
- A cell marked `IsSolid` is **not** a wall: streaming still wraps through it
  and `CollideMP*` only mirrors it in place (`Ftemp[k]=F[Op[k]]`), so a solid
  exchanges populations with the fluid. Measured on the SCGrid model: one solid
  row next to a uniform oil at `rho = 7.84` raises the oil to 9.65 in one step.
  A no-slip wall needs a bounce-back stream pass installed as `pStream`/
  `pStreamCU` (pull streaming plus `f_k(x)=f_op(k)(x)` when `x-c_k` is solid);
  the pass must also own the `Rho`/`Vel`/`BForce` update and, on the CUDA side,
  leave the result in `pFtemp` because `Solve` swaps after the call.
- `WriteXDMF` writes `Gamma` as the raw `IsSolid ? 1 : 0` mask; `Density_0` is
  0 inside solid cells.
- The SCGrid cohesion has no solid branch: the intra term reads `psi` of both
  cells, and a solid of density 0 gives `psi(0)=0`, so the pair contributes
  nothing while the fluid side keeps its whole fluid neighbourhood — a net
  force of ~`G*W*psi^2*3` into the wall (2.6 for the oil at `rho = 7.84`,
  `u ~ 0.2`). Set a ghost density in the solid cells (mean of the fluid they
  face) and the walls become neutral. The model's own wall term
  (`InterfacialG` `!sc && sn`) returns `Gs` with `psic = rho` (the *raw*
  density, not a psi), so `Gs = 1` is a force of order 2.6 and kills a run; a
  usable wetting coefficient is ~1e-3.
- `SCGridForces.h`'s interfacial coefficient sets both effects at once: it is
  the only coupling, so the interface thickness and the solubility move
  together. Measured on the solubility driver's 75x150 planar box, the 10-90 %
  width of the oil profile is 5.4 cells at `G12=0.005`, 5.4 at `0.05` and
  3.3 at `0.2`, while the CO2 bulk contrast goes from 3:1 to 2000:1 and the
  solubility x2 from 0.54 to 0.0003. Do not expect a visible CO2 interface
  *and* exsolution at the same `G12`: at the calibrated `G12` the oil is almost
  as rich in CO2 as the gas at high pressure (1.07:1 at 20 MPa), and at large
  `G12` there is nothing dissolved to exsolve. Plot composition or `rho1` when
  the interface must be seen.
- In a reservoir/buffer driver, measure the buffer pressure on the rows just
  above the prescribed ones (`nbc..nbc+3`), not over the whole buffer: a
  strongly repulsive pair pushes the oil/CO2 transition down into the buffer
  and a wide window then reports a pressure well below the one held (we saw
  3.8 MPa for a 6 MPa set point).
- A radicand floor must be counted only where the component is present
  (`rho > 0.5`). A dilute layer has `R ~ 2rho/3 - 2p < 0` by itself, so
  counting every held cell reports thousands of clamps in a healthy run.
- Trapping zones can be built from the grains instead of being drilled:
  `bench_porous --trap N --rc R --nring M` drops `M` grains of radius `R/2` on
  a circle of radius `R` around a *pore* cell and keeps the ring only if the
  hole in it has `>= 20` cells, is reachable from the buffer, and is reachable
  only through a passage of at most five cells. The passage must be counted as
  the fluid cells on the *thin circle at the ring radius*: an annulus of
  `+-1.5` cells also collects the open pore outside the ring, so every ring is
  rejected as "wide open". The hole must be fluid before the ring is added; a
  ring centred in solid leaves the hole sealed and every attempt is rejected.
- `struct Media` carries `nthroat/npock/npockc/npockg`, filled at the end of
  `BuildMedia`: a throat is a fluid cell with exactly two fluid neighbours, a
  body is a component of the throat-free fluid of 5..300 cells, and a chamber
  is a body that ends in a throat and contains a 2x2 open block (a sliver
  along a grain does not count). `--ovl` is the allowed interpenetration
  fraction of the random grains, `dmin = (1-ovl)*(ri+rk)`.
- A pore-averaged `x2` over a thick oil layer is not the solubility of the oil:
  the mean keeps drifting while a diffusion front is still crossing the layer,
  so a mean-drift tolerance can call it equilibrated with the deepest rows far
  from the value. Report the deep-row composition separately.
- `bench_porous` therefore also measures `x2_top` (top 15 % of the medium) and
  puts it in the drift test; the row is the 17th column of the log table and the
  20th of the CSV. The loading time constant scales roughly with the column
  length squared, so a taller column costs several times the steps.
- A wall (wetting) force that is stable in a short column can diverge in a
  taller one: the failure arrives in one chunk with `psi_min`, `n_clamped` and
  `a_gas` still healthy on the row before, so watch for a jump to NaN rather
  than for a warning.
- `Nthread` is the CUDA block size; `Nproc` affects host packing/transfers.
  There is no adaptive block-size controller.
- A custom boundary kernel launched from `Setup` must use `dom.Nthread` for
  both block size and grid calculation; do not hard-code 256.
- `cudaCollideAD` applies its entropic limiter only when `denom > 0` and
  `temp > 0`; unguarded `tau*F/(F-Feq)` is `-inf` at `F==Feq`. Negative
  layer-1 populations remaining after the two iterations are clamped to zero.

## 7. MPM and LBMMPM code facts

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
- LBMMPM CUDA is D3Q15-only and keeps `MPMDOM.OneStepCPI` on the CPU. It is
  built with `--fmad=false`; without it the facet-edge `Gamma` classification
  differs from the CPU.
- MechSys host/CPU code is double. CUDA precision is selectable with
  `USE_GPU_DOUBLE`; `mechsyscc` and CMake enable it by default.
- The legacy ghost-population copy in the facet kernel is not a validated
  closure and must not be reintroduced as a physics fix.

## 8. Exactness protocol

1. Recreate a clean baseline from the chosen commit in a separate worktree.
2. Run baseline and modified programs with `Nproc=1`.
3. Compare **HDF5 datasets**, not whole-file MD5. Container metadata is not
   deterministic.
4. Expect `neq []` and identical printed energies.
5. Run the relevant multithreaded case separately; thread-order differences are
   expected there.

```python
import h5py, numpy as np
b = h5py.File("baseline.h5", "r")
o = h5py.File("optimized.h5", "r")
for k in b:
    if isinstance(b[k], h5py.Dataset) and not np.array_equal(b[k][()], o[k][()]):
        print("DIFF", k)
```

Do not compare the modified tree against itself. Keep output names separate so
a later run does not overwrite the baseline.

## 9. Hard-won traps

- **HDF5 whole-file hashes are useless for exactness.** Compare datasets.
- **`Array::Find()` returns `-1` on failure.** Check the signed result before
  assigning to `size_t`.
- **Feature containers often hold pointers** (`Array<Edge*>`, not values).
  Type traits can silently misclassify them.
- **Planar face bounds** can reject valid periodic contacts; keep only the
  conservative plane test.
- **`TheFileKey == NULL`** must not be passed to `String::Printf("%s", ...)`.
- **Changing `MaxD` or the clock API affects LBM-DEM.** Update
  `lib/lbmdem/Domain.h` when shared APIs change.
- **Guard device-only code with `#ifdef USE_CUDA`.**
- **Preserve `tdem/test_cu_04.cu` CRLF endings.**
- **Do not delete uncommitted optimization changes or generated benchmark
  inputs** while experimenting.
- **`Domain::AddPlane(Tag, X, R, Lx, Ly, rho, Angle, Axis)`** builds the face
  from local vertices `(+-Lx/2, +-Ly/2, 0)` and then rotates it with
  `NormalizeRotation(Angle, Axis, q)`.  With the default axis and `Angle=0`
  the plane normal is always `+z`; a vertical wall with normal `+-x` needs
  `Angle=M_PI/2, Axis=(0,1,0)`.  Face index is `F[0]=0,3,2,1`.
- **`Domain::DelParticles(Tags)`** only copies the survivors with
  `Array::DelItems` and resets `Particles[i]->Index`; it does not delete the
  `Particle` objects and does not shrink the device buffers.  Deleting
  particles and adding planes between two `Solve()` calls on the CUDA path can
  leave the host contact lists inconsistent and crash inside
  `Domain::UpdateContacts()`.
- **Non-finite particle coordinates poison the whole domain.**  A single NaN
  position corrupts `BoundingBox` / `LCellDim`, and `LinkedCell::Resize` with a
  garbage size then manifests as heap corruption (`free(): double free`) inside
  `UpdateContacts`, far from the real cause.  Validate any device-written
  position before the next force pass.
- **Frozen-particle kinematics on the GPU path.**  Position-Verlet sets
  `xa = 2x - xb`; prescribing a displacement `d` through `xb = x - d` makes the
  particle advance by `d` in that step (`v = d/dt`), which is the correct way
  to impose a velocity on a frozen lid or seed patch.

## 10. Short verification checklist

After changing `lib/dem/*`:

```bash
cd /home/sergio/mechsys/tdem
make -j8 test_periodic
./test_periodic tper 8
make -j8 test_cu_01 test_cu_02 test_cu_03 test_cu_04
```

After changing shared CUDA/LBM-DEM code, also build the relevant
`tlbmdem`, `tflbm`, or `tlbmmpm` target. Use a temporary reduced copy for a
smoke run; do not modify the checked-in test just to shorten it.

## 11. Memory maintenance

At the end of a prompt, record only a durable **code** fact: architecture,
API/invariant, build command, failure mode, or code fix. Do not write about an
individual MechSys simulation or test: no case names as evidence, no run
inputs, no timings, no benchmark tables, no experimental plans, and no
simulation-derived conclusions. Report those in the conversation instead.

If nothing code-level was learned, make no memory edit. Run
`git diff --check`; never commit or push unless explicitly asked.
