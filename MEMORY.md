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
- Constructors allocate `G`/`Gs`/`Rhoref`/`Psi` and never write values: a
  Navier-Stokes driver must set `dom.G[0]`/`dom.Gs[0]` (0 = no multiphase force)
  before `Solve`, or a stale `G[0]` silently turns on the cell-pair force path.
- `Solve` sets `tout = Time` and writes only while `Time < Tf`, so `dtOut >= Tf`
  yields a single frame; `dtOut < Tf` is a driver precondition.
- Collide kernels use `tau = 0.5*(tau0 + sqrt(tau0^2 + 6*Q*Sc/rho))` with
  default `Sc = 0.17`; BGK requires an explicit `dom.Sc = 0`.
- Streaming is periodic on all axes on both paths; a periodic closure cell
  needs no boundary kernel, all other BCs go through the `Setup` callback.
- `WriteXDMF` writes `Gamma` as the raw `IsSolid ? 1 : 0` mask; `Density_0` is
  0 inside solid cells.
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
