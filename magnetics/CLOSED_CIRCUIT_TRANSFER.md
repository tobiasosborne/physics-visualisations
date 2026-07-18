# MFEM closed-circuit current-transfer adapter

Status: implementation, pinned-image compilation, and MFEM reader/API preflight
complete; physical transfer solve not yet executed.

This seam consumes exactly one admitted non-equilibrium state from the direct-3D
full-face symmetry study. It cannot consume the 1D/2D artifacts, an equilibrium
state, a render chunk, a partial-contact result, or the synthetic 1 A control.
The control at
`tests/fixtures/closed-circuit-mfem-transfer-preflight-control.json` is only a
schema, hash, reader-argument, and failure-wiring fixture. It is not a current
field and supports no semiconductor or magnetic claim.

## MFEM-owned formulation

The C++ adapter uses only MFEM 4.9 finite-element and Hypre algebra objects:

- the exact content-addressed parent Gmsh mesh is read as a `ParMesh`;
- MFEM `ParSubMesh` extracts the eleven metal/contact/lead/return volumes;
- `RT_FECollection` owns the metal current in H(div), and a discontinuous
  `L2_FECollection` owns the mixed divergence multiplier;
- `VectorFEMassIntegrator` and `VectorFEDivergenceIntegrator` form the standard
  minimum-L2 mixed Darcy extension;
- MFEM projects the admitted signed `(J_axis,0,0)` normal trace on both open
  metal/semiconductor faces and zero normal trace on every conductor-air face;
- MFEM `MINRESSolver`, a block preconditioner, and Hypre own the solve;
- a second MFEM semiconductor `ParSubMesh` holds the admitted uniform full-face
  symmetry current, and `ParSubMesh::Transfer` places both subfields in one RT
  GridFunction on the exact parent topology.

No vector formula is supplied in elbow volumes. No value is normalized or
rescaled before or after the solve. The signed cycle current remains the value
derived from the admitted terminal pair:

```text
J_axis = (J_anode - J_cathode) / 2
I_cycle = J_axis * 1e-12 m^2
```

The raw adapter reports all twelve oriented interface integrals, exterior flux,
integrated and weak divergence, unpreconditioned mixed-system residual, solver
status, FE family/order, and exact input hashes. Python adds only file hashes and
frozen interface identities, independently recomputes every acceptance gate, and
can package `current-transfer-report/v0`. It cannot turn failed metrics into an
accepted report.

## Completed no-execution checks

The local reader validates the current contract, source/control bytes, mesh
manifest, MSH bytes, topology hash, all region/interface tags, SI units, MFEM
commit, FE policy, output association, and adapter-source hash:

```sh
uv run --frozen python -m physics_visualisations.mfem_current_transfer \
  validate-input \
  --input tests/fixtures/closed-circuit-mfem-transfer-preflight-control.json
```

The exact future MFEM argument vector can be emitted without executing it:

```sh
uv run --frozen python -m physics_visualisations.mfem_current_transfer \
  emit-argv \
  --input tests/fixtures/closed-circuit-mfem-transfer-preflight-control.json \
  --executable /opt/mfem-v4.9/bin/mfem-current-transfer \
  --output-dir runs/ACTIVATION-NOT-RUN \
  --preflight-only
```

Removing `--preflight-only` from that synthetic control fails before process
launch. Focused mutations prove that changed source current, unit, mesh hash,
topology hash, physical tag, activation status, or adapter hash also fail.

The adapter was then compiled in the immutable MFEM 4.9 image and its synthetic
reader-only path executed against the exact nominal MSH file. The retained,
checksummed evidence is
`runs/2026-07-16-closed-circuit-current-transfer-api-preflight/`. It records
MFEM 4.9, one MPI rank, 25,086 tetrahedra, 227,958 RT true degrees of freedom,
and 100,344 discontinuous-L2 true degrees of freedom. No matrix was assembled
or solved. Compilation exposed one const-correctness mismatch, and the first
reader invocation exposed incorrectly flattened array arguments; both adapter
seams were corrected and regression-tested before the retained preflight passed.

A hash-distinct successor now refreshes this reader/compiler seam against the
current transfer-contract SHA and immutable mesh-seam-v1 without changing the
older evidence. It uses a smaller observer that can instantiate only the exact
MFEM `Mesh`/`ParMesh`, RT(1), L2(1), and `ParFiniteElementSpace` API path; it
contains no submesh, GridFunction, form, matrix, assembly, or solve API. See
`magnetics/CLOSED_CIRCUIT_TRANSFER_READER_V1.md` and run:

```sh
make current-transfer-reader-v1-preflight
make current-transfer-reader-v1-image
make current-transfer-reader-v1-validate
```

The accepted successor at
`runs/2026-07-16-closed-circuit-current-transfer-reader-v1/` passes 40/40
reader/topology gates. It confirms API compatibility only and does not change
the physical activation sequence below.

## Physical activation sequence

Only after the direct-3D artifact is accepted, generate a production input from
the exact runtime index hash and one admitted non-equilibrium state:

```sh
uv run --frozen python -m physics_visualisations.mfem_current_transfer \
  build-input \
  --source-index runs/2026-07-16-pn-junction-3d-symmetry-study-v0/index.json \
  --source-sha256 "$DIRECT3D_INDEX_SHA256" \
  --state forward-0p1V \
  --output runs/2026-07-16-closed-circuit-current-transfer-v0/input.json
```

The pinned-image compile and reader gate have passed. A physical solve still
must not start until an accepted direct-3D source produces a production manifest;
the synthetic control remains permanently solve-disabled.

After that reader gate passes, the production manifest emits the solve arguments:

```sh
uv run --frozen python -m physics_visualisations.mfem_current_transfer \
  emit-argv \
  --input runs/2026-07-16-closed-circuit-current-transfer-v0/input.json \
  --executable /opt/mfem-v4.9/bin/mfem-current-transfer \
  --output-dir runs/2026-07-16-closed-circuit-current-transfer-v0
```

The process must be bounded, serial, and retain `process.json`, stdout, stderr,
and `failure.json` on nonzero exit or timeout. On a zero exit, finalize the raw
observables and independently re-run the frozen gates:

```sh
uv run --frozen python -m physics_visualisations.mfem_current_transfer \
  finalize \
  --input runs/2026-07-16-closed-circuit-current-transfer-v0/input.json \
  --output-dir runs/2026-07-16-closed-circuit-current-transfer-v0
```

## Remaining activation risks

- MFEM `ParSubMesh` regenerates boundary attributes. Reader/API construction has
  passed, but the first physical solve must still prove that mapped normal traces
  and all twelve oriented fluxes preserve the exact parent-interface identities.
- The pure-normal-current mixed system has a constant multiplier nullspace. The
  seam uses MFEM `OrthoSolver` on the pressure-Schur preconditioner and a zero
  initial iterate. Compile/preflight must confirm this API, and the first solve
  must retain nonconvergence honestly if the singular compatible system needs a
  different MFEM-supported gauge treatment.
- The MFEM GridFunction stores the accepted uniform semiconductor symmetry
  coefficient, not the source DEVSIM element-edge array pointwise. This is the
  already frozen scalar symmetry mapping and is forbidden for partial contacts
  or failed uniformity/transverse-current gates. A future nonuniform source
  requires a separately specified conservative transfer; it cannot reuse this
  shortcut.
- No Tesla or magnetostatic solve is part of this adapter. Magnetics remains
  blocked until this exact H(div) field and report pass every transfer gate.
