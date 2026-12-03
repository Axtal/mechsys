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
(`file format not recognized`). Copy the source to a `.cpp` name first, or add
`-- -x c++`; the CUDA path is the normal one for `.cu`.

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
- The `Domain` constructors allocate `G`, `Gs`, `Rhoref` and `Psi` with `new
  double[Nl]` and never write values. A Navier-Stokes driver must set
  `dom.G[0]`/`dom.Gs[0]` (0 = no intermolecular force) before `Solve`; a stale
  non-zero `G[0]` silently enables `cudaApplyForcesSC`/`ApplyForcesSC` on top of
  the body force. Fresh heap can read back as 0, so never treat the observed
  value as an initialized default.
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
  fraction) and `Density_0` is 0 inside solid cells.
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
