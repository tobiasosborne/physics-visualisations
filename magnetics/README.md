# MFEM magnetics integration seam

Status: pinned runtime feasibility is proved; the uniform v2 and smooth compact
v3 analytic benchmarks are retained as rejected evidence. No magnetic result
is accepted and no semiconductor current is transferred yet.

This seam wraps MFEM's Tesla implementation. MFEM owns the Nedelec `H(curl)`
vector potential, Raviart–Thomas `H(div)` magnetic flux density, discrete curl,
source projection, divergence cleaning, Hypre AMS preconditioner, and linear
solves. Project code freezes the physical source, generates a conforming mesh,
adapts the API, recomputes diagnostics, and packages raw fields.

## Pinned stack

- MFEM `4.9`, commit
  `d9d6526cc1749980a2ba1da16e2c1ca1e07d82ec`, BSD-3-Clause;
- official MFEM CPU base image digest
  `sha256:eccc2ccc8b6d6cf14fec979b1eb1fe994c89c23f2f86180c95ef7e527808ab7f`;
- OpenMPI `4.1.2`, Hypre `2.27.0`, METIS, and Clang `14` from that image;
- Gmsh `4.15.2`, GPL-2.0-or-later with the Gmsh linking exception, installed
  from the exact `uv.lock` geometry dependency;
- mpmath `1.4.0`, released 2026-02-23 under BSD-3-Clause, pinned as a direct
  dependency for the independent 80-decimal-digit normalization and on-axis
  Biot-Savart oracle. The pinned sdist SHA-256 is
  `d272b40c031ba0ee385e7e5fc735b48560d9838a0d7fbca109919efd23580a22`.

`Dockerfile.mfem` builds the pristine upstream `tesla` executable and a thin
`mfem-annular-loop` adapter. The adapter-linked Tesla source has read-only
getters for solver-owned `A`, `B`, `H`, cleaned `J`, raw `J`, and the source
dual, plus separately opt-in direct and mass-Riesz source seams. The pristine
upstream executable is built before those patches. `tesla-linear-solver.patch`
is retained as a rejected FGMRES control and is not applied by the Docker
build; the primary curl-curl AMS/PCG path remains upstream.

## Evidence so far

`runs/2026-07-16-mfem-v4p9-probe/` proves that the exact pinned runtime builds
and runs upstream Tesla on two MPI ranks. Its coarse ring case reports 79 H1,
202 H(curl), and 180 H(div) unknowns, six PCG iterations, and a
`4.4867e-15` final relative residual. This is feasibility evidence only.

`runs/2026-07-16-mfem-annular-loop-v0-rejected/` freezes the first genuine
uniform annular-current study. The project callback is normalized to

```text
J = I / ((r_out - r_in) (z_max - z_min)) e_phi,
```

so every fixed-phi cross-section analytically carries exactly `I`. The run is
rejected: the stock ball mesh cuts the source, cleaned current is lost, refined
PCG solves exhaust their iteration budget with enormous residuals, and the
analytic field gates fail. The artifact and its strict thresholds are
immutable.

The post-run source audit found a load-bearing upstream lifecycle issue at the
pinned commit: `TeslaSolver::Update()` populates `ess_bdr_tdofs_`, but upstream
does not call `Update()` before its first solve. The v0 adapter followed that
sequence, so its declared outer tangential-`A` condition was not assembled.
This is recorded as a cause to test, not used to relabel v0.
The exact pinned-source findings are machine-readable in
`tesla-lifecycle-audit.json`.

The next frozen successor, `benchmarks/mfem-annular-loop-v2.json`, uses a Gmsh
OCC sphere/annular-cylinder fragment with a conforming four-surface source
interface and invokes Tesla's public `Update()` before `Assemble()`. It restores
upstream PCG/AMS so lifecycle and Krylov changes are not confounded. Its mesh
random factor (`1e-12`) and seed (`1`) are explicit; two independent builds of
the audit mesh produced identical SHA-256
`c68b0e85f2f92ef4b38e392a00675d18fcd1282abcdfb831916ce9dc14de465e`.
The adapter also follows upstream by calling `ParMesh::Finalize(true)` before
constructing TeslaSolver.

v2 is nevertheless rejected at 68/89 gates. PCG converges in 14--16
iterations with final residuals from `2.25e-13` to `8.67e-13`, weak cleaned
current divergence is about `1e-16`, and relative `div(B)` is about `2e-15`.
Those algebraic results do not rescue the physics gates: cleaned-current errors
are `6.6%`--`12.4%`, Ampere errors are `66%`--`132%`, and fine analytic `Bz`
errors are `51%`--`94%`.

`benchmarks/mfem-annular-loop-v3.json` freezes the separately approved compact
profile

```text
J_phi = C (r-r_in) (r_out-r) (z-z_min) (z_max-z),
C = 36 I / ((r_out-r_in)^3 (z_max-z_min)^3).
```

It vanishes at all four source interfaces and has midpoint magnitude
`225 A/m^2`. Every v2 mesh, solver, physics, and acceptance threshold remains
unchanged. The independent 80-digit oracle recovers `1 A` to `2.11e-81`
relative error, but `runs/2026-07-16-mfem-annular-loop-v3/` is also rejected at
68/89 gates. PCG and divergence remain excellent, while cleaned current is only
`0.6491`--`0.7193 A`, the Ampere contour recovers `0.3653`--`0.4778 A`, and
fine analytic `Bz` errors are `48.9%`--`58.7%`. Smoothness therefore did not
localize the integration discrepancy to v2's tangential source jump.

A later association audit prevents those failed observables from being reused.
v2/v3 sampled normal current from Nedelec H(curl) `J`, tangential field from
Raviart--Thomas H(div) `B`, and point `B` on the symmetry axis. Those are not
the conforming traces of their FE spaces. On the identical coarse mesh, merely
changing order 1 to order 2 moved the old v3 raw/clean cut currents from
`0.779/0.719 A` to `1.617/1.602 A` and the old tangential-`B` Ampere value from
`0.478 A` to `1.247 A`. The values remain immutable rejected evidence, not
valid flux or line observables.

`runs/2026-07-16-mfem-annular-loop-v4-coarse-diagnostic/` tests the corrected
seams once, without launching a convergence study. A Gmsh `Constant` volume
field increases source tetrahedra from 114 to 1,467. The source is then
assembled directly with MFEM `ParLinearForm` and
`VectorFEDomainLFIntegrator`, Ampere uses Tesla-owned H(curl) `H`, and analytic
field comparisons use 0.01 m axial `H` line averages. The direct load fails the
required discrete-gradient compatibility check at `8.92e-4` versus `1e-10`;
singular AMS/PCG consequently ends at residual `5.99e3`. H-Ampere values are
about `1.0e3 A`. The diagnostic is rejected and a full v4 is stopped.

`runs/2026-07-16-mfem-annular-loop-v5-riesz-coarse-diagnostic/` freezes the
successor discriminator. MFEM assembles callback linear form `f`, solves a
separate H(curl) mass Riesz problem `M jr=f`, passes `jr` through the unchanged
upstream `DivergenceFreeProjector`, and forms the source dual with the unchanged
upstream `M j`. Mass PCG converges in 39 iterations at `9.80e-13`; primary
AMS/PCG converges in 16 iterations at `6.79e-13`; and source-gradient
compatibility is `3.97e-16`. The coarse Riesz field still has `42.18%` relative
callback L2 error. Projector difference/raw L2 is `2.22e-4`, with `2.46e-8`
norm loss. H-Ampere at 128/256/512 points per side is
`0.91891/0.92127/0.92107 A`; axial-segment errors at `z=0/0.1/0.2 m` are
`3.54%/15.07%/18.56%`. Algebraic compatibility is repaired, but one coarse run
does not pass the unchanged 2% Ampere or 1% analytic budgets and cannot
establish convergence.

`benchmarks/mfem-annular-loop-v6.json` freezes the unexecuted full successor.
Its mesh study holds the `1.6 m` air sphere and `0.10 m` air size fixed while
source sizes decrease `0.04 -> 0.02 -> 0.01 m`; its air study holds mesh sizes
at `0.01/0.10 m` while radii increase `0.8 -> 1.2 -> 1.6 m`. The schema and
validator cover mass-Riesz convergence/error, projector loss, compatible RHS,
primary residual, H-Ampere quadrature repeats, axial-segment oracle error,
`div(B)`, and segment mesh/air changes. The canonical generator now runs the
preflight before creating a mesh, pins the exact adapter image, independently
recomputes analytic errors and mesh/air comparisons from per-run H-segment
values, verifies scientific/comparison and raw-file hashes, and rejects missing
oracle diagnostics or false Riesz/primary convergence. Timeout, nonzero exit,
or missing metrics closes a checksummed execution-failure bundle with status
`rejected`; it cannot create an accepted study result. Mutation tests cover
these seams, but no v6 solver configuration has been launched.

## Commands

From the repository root:

```sh
make mfem-image
make mfem-probe
make mfem-v6-preflight
make mfem-v6-generate
make mfem-v6-validate
```

`mfem-v6-generate` first runs the v6 preflight and intentionally returns
nonzero if any generation or scientific gate fails. `mfem-v6-validate`
independently reopens the resulting `study-result.json`; it cannot turn a
rejected run into an accepted one.

The old v3 commands are preserved solely for reproducing immutable rejected
evidence:

```sh
make mfem-v3-rejected-generate
make mfem-v3-rejected-validate
```

The lower-level one-off diagnostic remains available when explicitly named:

```sh

uv run --group geometry --frozen python \
  -m physics_visualisations.magnetics diagnose-configuration \
  --benchmark benchmarks/mfem-annular-loop-v3.json \
  --study mesh --configuration coarse \
  --output-dir runs/2026-07-16-mfem-annular-loop-v4-coarse-diagnostic
```

Do not weaken a threshold or renormalize solver-owned cleaned current after
projection.

## Scope boundary

This analytic loop is independent integration evidence. A cropped diode is not
a divergence-free magnetostatic source. Semiconductor-to-MFEM transfer remains
blocked until the benchmark defines contacts, leads, and a physical return path
and conservatively transfers the accepted total conventional current through
that complete conductor.
