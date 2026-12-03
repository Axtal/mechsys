---
name: mechsys
description: Use when a task mentions MechSys, tdem, tlbmdem, DEM/Particle/Voronoi optimization, CUDA DEM tests, LBM-DEM, or the MechSys simulation library in this workspace.
whenToUse: Any request to inspect, build, benchmark, debug, optimize, or document this MechSys checkout, especially its CPU DEM, CUDA DEM, LBM-DEM, or FLBM paths.
---

This is the visible, downloadable copy of the MechSys skill. DSH discovers
`.agents/skills/mechsys/SKILL.md`; keep the two files in sync.

# MechSys

This is the project-local skill for the MechSys checkout. It is discovered
automatically from `.agents/skills/mechsys`; do not install a separate plugin
just to provide this static guidance.

The authoritative context is:

1. `AGENTS.md` — automatic, concise code and operational rules.
2. `MECHSYS_HANDBOOK.md` — architecture, build/run commands, exactness
   procedure, and known traps.
3. `MEMORY.md` — distilled code invariants and a short verification checklist.

Read the relevant documents before making substantive changes.

## Memory rule: code only

Do not record individual MechSys simulations or test campaigns in agent
memory: no case-specific inputs, outputs, timings, benchmark tables, planned
experiments, expected results, or conclusions derived from a run. Record only
durable code facts: architecture, APIs, invariants, build commands, failure
modes, and fixes. Report measurements in the conversation or a user-requested
report instead. Update `AGENTS.md`, `MEMORY.md`, and this skill only when a
code-level fact changed.

## Non-negotiable code rules

- Do not assume a given checkout or `HEAD` contains the optimized state.
  Check `git status`; compare against a clean baseline from the chosen commit.
- CPU DEM exactness is checked at `Nproc=1` by comparing HDF5 **datasets**, not
  whole-file MD5. Expect `neq []` and matching printed energies.
- Preserve candidate-list order and the original `Distance` arithmetic in the
  contact path. Do not sort the lists.
- The CPU Verlet cutoff is `Rsum + 4.0*ContactDispGlobal()`. Do not lower it
  without a new safe derivation and an exact comparison.
- Broadphase bounds must be conservative. If in doubt, remove a rejection
  rather than risk a missed contact.
- CUDA `test_cu_03/04` use `atomicAdd`; the baseline is non-deterministic. Do
  not claim bitwise equality for those GPU runs. Verify block-size occupancy
  after register-heavy changes; do not assume a large block is valid.
- CPU MPM exactness is dataset-bitwise at `Nproc=1`; at `Nproc>1` node sums may
  reorder. Keep the `Node` hot cache line, the first-touch `VNodes` list, and
  the cached shape-function multiplication order.
- CUDA MPM keeps hot node fields in SoA arrays; scatter builds the touched-node
  list, reset uses the previous list, and the final `cudaDeviceSynchronize()`
  in `Solve` must stay. `ParticleCU` has 64 node slots (cubic limit); GPU
  atomics mean no general bitwise claim. The standalone `MPM::Domain::Solve`
  CPDI branch is implemented; LBMMPM still uses CPU `MPMDOM.OneStepCPI`.
- Device `F` addressing uses `FLBM::FIDX(Ncells,Nneigh,il,k,ic)` from
  `lib/flbm/lbm.cuh`; do not duplicate the direction-major index formula in
  test kernels.
- The device 3x3 solver is `Mat3::SolAlt` in `lib/linalg/matvec.h`; do not
  duplicate it in LBMMPM kernels.
- LBMMPM CUDA is D3Q15-only and leaves `MPMDOM.OneStepCPI` on the CPU. The
  facet marking pass must precede the force pass; build with `--fmad=false`
  (CMake targets do) so `Gamma` edge classification matches CPU `SolAlt`.
  `Solve` must imprint once after `UpLoadDevice` before the first output, or
  `frame 0000` lacks the initial body `Gamma`.
- Keep the separate `pTranslate` + `pRotate` fallback. Making fused movement
  unconditional broke custom movement.
- The outer solve loop owns `Time`/`iter`; publish them to CUDA with `SetClock`.
  Do not add independent clock increments in DEM or LBM substeps.
- After changing `lib/dem/*`, build at least one CPU target, one CUDA target,
  and the relevant LBM-DEM target.
- No adaptive block-size or Verlet-distance controller exists. Do not assume
  `AdaptiveNthread`, `AdaptNthread*`, or `AdaptiveAlpha` fields.

## Rotation caches

`Particle` owns `wrot = Rotation(w,Q)` and `Qc = Conjugate(Q)`. They are
refreshed by `CalcProps`, `InitializeVelocity`, `Rotate`, `UpdateContacts`, and
after a user `Setup` callback.

- CUDA `UploadParticle` copies the host caches; it does not recompute them.
- CUDA `DnloadParticle` copies the device caches back.
- Built-in device movement kernels refresh the device caches after changing
  `Q`/`w`.
- A custom GPU movement/rotation kernel that changes `Q`/`w` must refresh
  `DPar[].wrot`/`DPar[].Qc` itself.
- Host code that assigns `Q`/`w` directly and bypasses the normal paths must
  call `Particle::UpdateRotCache()` before using the caches.

## Build and run

From the repository root:

```bash
cd tdem
make -j8 test_periodic
make -j8 test_cu_01 test_cu_02 test_cu_03 test_cu_04
./test_periodic tper 8

cd ../tlbmdem
make -j8 tlbmdem01 tlbmdem02
make -j8 tlbmdem_cu_01
```

`test_periodic` takes a FileKey prefix (the `.inp` suffix is appended).
`test_cu_03` takes `Nproc`, Verlet distance, and threads per block:
`./test_cu_03 1 0.05 128`. Use a temporary reduced copy for smoke tests; do not
modify the checked-in test just to shorten it.

For one-off cases, use the configured standalone compiler `./mechsyscc` from
the repository root (or the equivalent `mechsyscc` in the current installation)
on the separate `.cu` source.

## FLBM / GPU fluid code facts

- `lib/flbm/Domain.h` is the fluid LBM; `lib/flbm/lbm.cuh` holds the CUDA
  kernels. Use `D2Q9` with `iVec3_t(nx,ny,1)` for a 2-D GPU run.
- The GPU streaming kernel resets `BForce` every step. A constant body force
  must be written back to `dom.pBForce` on the device in the `Setup` callback
  before collision; setting the host array once is not enough.
- `dom.Nthread` controls the CUDA block size. The `Nproc` argument of
  `Domain::Solve` affects host packing/transfers on the GPU path.
- Constructors allocate `G`/`Gs`/`Rhoref`/`Psi` and never initialize them, so a
  Navier-Stokes driver must set `dom.G[0]`/`dom.Gs[0]` (0 = no multiphase force)
  before `Solve`. `Solve` writes output only while `Time < Tf` starting from
  `tout = Time`, so `dtOut >= Tf` produces a single frame; require `dtOut < Tf`.
- A custom kernel launched from `Setup` must use `dom.Nthread` for both block
  size and grid, with ceiling division; do not hard-code 256.
- Both active paths report the raw second moment `u = sum_k f_k c_k/rho`; the
  `+0.5*dt*BForce` velocity belongs to the unused `StreamEFS_SRT`. Do not apply
  a blind half-force correction.
- The collide kernels set `tau = 0.5*(tau0 + sqrt(tau0^2 + 6*Q*Sc/rho))` with
  constructor default `Sc = 0.17`, so the default is **not** laminar BGK; a BGK
  driver must set `dom.Sc = 0` explicitly.
- Streaming is periodic on all three axes on both the CPU (`StreamSC`) and GPU
  (`cudaFusedStreamMacro`) paths, so a fully periodic closure cell needs no
  boundary kernel; inlets/outlets/walls must come from the `Setup` callback.
- `WriteXDMF` writes `Gamma` as the raw `IsSolid ? 1 : 0` mask (not a smooth
  volume fraction) and `Density_0` is 0 inside solid cells.
- Cite examples only by checked-in paths under `tdem/`, `tlbmdem/`, `tflbm/`,
  `tlbmmpm/`, `tmpm/`, or `tlbm/`; do not cite external, removed, or
  hypothetical files. Keep one-off FLBM cases outside the checkout; do not add
  them to `tflbm/` unless they belong in the library test suite.

## Reporting

Report measured wall times in the conversation when the user asks for a
benchmark, separate solve time from total wall time, and explicitly distinguish
what compiled, what ran, what matched a baseline, and what was faster. Do not
copy those results into agent memory.
