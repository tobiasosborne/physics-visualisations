# Full-objective implementation plan

Status: active execution plan, 2026-07-16

This plan turns the definition of done in `PN_JUNCTION_SCOPE.md` into gated,
reproducible increments. The target is the first trustworthy release, not
general-purpose TCAD parity: a user can select an accepted DC state and inspect
the semiconductor and closed-circuit self-field in 3D, while every displayed
quantity remains tied to a converged, conserved, independently checked solve.

The magnetic target in this plan is the diode's stationary **self-field**. An
externally applied field and two-way magnetic transport effects remain outside
the first release. This follows the scope's release definition; it does not add
Hall transport, magnetoresistance, transient displacement current, or magnetic
feedback.

## Dependency order

```text
accepted 1D tracer
  -> DC sweep + mesh/tolerance evidence
  -> independent ChargeTransport/VoronoiFVM agreement
  -> complete 1D scientific viewer
  -> Gmsh/DEVSIM 2D symmetry agreement
  -> evidence gate for direct 3D semiconductor solve
  -> closed conductor + divergence-free current transfer
  -> MFEM magnetostatics + analytic/refinement evidence
  -> combined 3D field bundle and release viewer
```

Later arrows consume accepted artifacts. They do not repair or reinterpret a
failed upstream result.

## Milestone 1 — verified stationary 1D device

### Evidence status

Complete for the frozen 1D benchmark and eleven-state bias envelope. The
primary DEVSIM sweep is accepted at
`runs/2026-07-16-pn-junction-dc-sweep-v0/`; the independent 1,341-node
ChargeTransport/VoronoiFVM comparison passes 149/149 gates and is frozen at
`runs/2026-07-16-charge-transport-v2-accepted/`. The rejected Float64 and
701-node predecessors remain available as mutation/refinement evidence.

The separate method-of-manufactured-solutions operator gate is also complete.
V0 is retained as a nonlinear-stopping rejection and v1 as a converged
scientific rejection. The preregistered v2 successor corrects only the audited
DEVSIM contact-current orientation and selects 161/321/641-node levels from
v1's measured orders. Its fresh run passes 54/54 potential, carrier, current,
assembly, contact, convergence-order, and local/global continuity gates at
`runs/2026-07-16-semiconductor-manufactured-operators-v2/`.

The independent manufactured Poisson and bipolar-continuity operator gate is
also accepted at
`runs/2026-07-16-semiconductor-manufactured-operators-v2/`: 54/54 frozen
sign, unit, contact-current replay, refinement, accuracy, and conservation
gates pass. V0 remains rejected nonconvergence evidence and v1 remains a
rejected converged result with an explicitly diagnosed contact-normal mismatch
and under-refined current errors. This operator evidence does not widen the
accepted physical diode, dimensional, or bias envelope.

### Work

- Freeze a DC study specification separate from the small tracer benchmark.
  The accepted bias envelope is evidence-defined; the previously proposed
  `-1.0 V` to `+0.7 V` range is not automatically valid for the baseline model.
- Continue solutions from neighbouring bias states and retain convergence and
  iteration histories for every attempted state, including rejected edges.
- Run at least three declared mesh levels and a tighter nonlinear-tolerance
  study. Compare terminal current, potential, `log10(n)`, and `log10(p)` on a
  fixed physical sampling grid.
- Independently reproduce the same material functions, contacts, doping, and
  biases with ChargeTransport.jl/VoronoiFVM.jl. The reference path may share
  the benchmark and comparison grid, but no DEVSIM implementation code.
- Emit a machine-readable study report and immutable run bundle containing
  both solver manifests, raw outputs or hashes, comparison results, and logs.

### Exit gates

- Nonzero terminal-current imbalance is at most `1e-6` relative.
- Successive accepted mesh refinement changes terminal current by less than
  `0.5%`; field probes and norms must show a convergent trend. No order claim is
  made unless the measured levels support it.
- Tightened solver tolerances change observables by less than `0.05%`, one
  tenth of the mesh-current budget.
- Cross-solver max potential error is at most `1 mV`, carrier error is at most
  `0.02 decades` away from declared floors, and nonzero terminal-current error
  is at most `1%` on the accepted common bias set.
- Deliberate unit, sign, convergence, doping, and current mutations fail named
  gates.

## Milestone 2 — complete 1D scientific viewer

### Work

- Select among `n`, `p`, net doping, charge, potential, SRH rate, `E`, `Jn`,
  `Jp`, and total `J` without changing the underlying bundle values.
- Use association-correct probes: piecewise-linear interpolation only for
  node fields and containing-edge values for edge fields.
- Add a numeric 1D profile and terminal current versus accepted bias. The
  accepted fine-mesh artifact now provides eleven solved states at 0.1 V
  spacing; plot lines may join those samples but must not imply intervening
  solved bias states.
- Keep density-only logarithmic transforms and zero-aware diverging transforms
  for signed fields. Legends and probes always expose raw units and values.

### Exit gates

- Unit tests cover every field's association, unit, transform, and probe rule.
- Browser probes and plotted samples match the raw float64 bundle within their
  declared comparison tolerance.
- Rejected, malformed, non-finite, incorrectly associated, or wrongly unitised
  bundles cannot render.

## Milestone 3 — reproducible 2D symmetry benchmark

### Evidence status

The integration seam and acceptance contract are now explicit. V0 is rejected
because its horizontal-edge selector amplified harmless row-coordinate
roundoff through a normalized direction. V1 corrected only that selector and
remains a rejected single-mesh tracer: 162/183 gates passed, with the frozen
transverse-potential bound and ownership-phase electric-field probes exposing
the failures. The content-addressed three-level refinement study passed all
132 declared characterization gates but is deliberately not an acceptance
artifact.

Before executing v2, the measured deterministic transverse-potential floor
froze a round `1e-11 V` budget. V2 inherits every other model, convention,
association, and threshold; replaces only the rejected electric-field probe
with exact overlap and voltage-integral metrics; requires all 132 study gates;
and requires a fresh eleven-state extended-precision solve on the fine mesh.
The accepted bundle is emitted only when every fresh and inherited gate passes.

That fresh run is now accepted at 327/327 gates: all 132 refinement-evidence
gates plus 195 fresh gates. The accepted run is
`runs/2026-07-16-pn-junction-2d-symmetry-v2/`. This closes only the bounded
full-face symmetry benchmark; partial-contact behavior remains separate.

### Work

- Pin the stable Gmsh Python API and generate a rectangular `x-y` mesh with the
  abrupt junction on a conformal line, full-face contacts at `x-min/x-max`, and
  insulating transverse boundaries.
- Use named physical groups for the semiconductor, contacts, junction, and
  sidewalls. Export the geometry recipe, MSH file, mesh metrics, and hashes.
- Import that mesh through DEVSIM's supported Gmsh seam and solve the same
  model and accepted bias set; do not build a project-owned discretisation.
- Extend the field-bundle schema to dimension-aware line/triangle/tetrahedron
  topology with explicit boundary and region identities.
- Compare 2D centreline and transverse variation against the accepted 1D
  result before introducing finite contacts.

### Dependency record to freeze with the adapter

- Candidate stable Gmsh: `4.15.2` (2026-03-24), Python API, MSH format pinned
  explicitly. Gmsh is GPL-2.0-or-later with its documented linking exception.
- DEVSIM 2.10.0 already ships official `gmsh_diode2d.py` and
  `gmsh_diode3d.py` integration examples; project tests must still prove tag,
  orientation, unit, and association conversion for this benchmark.
- Local seam probe on 2026-07-16: Gmsh's default MSH 4.1 output is rejected by
  DEVSIM 2.10.0 (`MeshFormat 4.1 ... not supported`), while the identical
  149-node mesh written as MSH 2.2 imports with its `Bulk`, `Anode`, and
  `Cathode` physical groups intact. The production adapter must therefore set
  `Mesh.MshFileVersion=2.2`, assert it on read, and test that a default-format
  mutation fails loudly. MSH 2.2 is an explicit compatibility boundary, not a
  reason to pin an older Gmsh generator.

### Exit gates

- Physical-group identity and element orientation survive Gmsh-to-DEVSIM and
  DEVSIM-to-bundle conversion tests.
- Transverse variation of all nominally 1D fields is below a frozen numerical
  symmetry tolerance.
- Centreline potential, carrier profiles, and total current meet the 1D
  comparison budget, alongside the ordinary conservation and refinement gates.

Only then may a partial-contact 2D case demonstrate genuine edge effects.

## Milestone 4 — direct 3D semiconductor evidence

### Integration seam now established

The pinned Gmsh 4.15.2 OpenCASCADE path now produces a deterministic,
conformal two-volume MSH 2.2 mesh with 3,225 nodes and 12,288 positively
oriented tetrahedra. DEVSIM 2.10 imports `Bulk`, both full-face contacts, and
the junction/sidewall identities. The immutable run is
`runs/2026-07-16-pn-junction-3d-mesh-seam/`. Its manifest records that no PDE
model or solve was created; it closes only the topology/import risk and does
not satisfy any 3D physics gate.

The original gated study contract at
`benchmarks/pn-junction-3d-symmetry-study-v0.json` is retained as rejected
execution evidence. Its primary-fine discriminator was still converging when
the frozen `1800 s` process cap expired. The hash-distinct successor is
`benchmarks/pn-junction-3d-symmetry-study-v1.json`: every scientific, mesh,
state, precision, solver-tolerance, acceptance, and field-delivery value is
identical to v0, while execution now freezes `3600 s` for each of the five
screen lanes and `28800 s` for the conditional full lane. Its command surface
makes the stop condition explicit: `screen` runs only the bounded discriminator;
`generate` reruns that screen and proceeds to the full study only when every
screen gate permits it. Validation reopens the retained package and recomputes
the applicable evidence instead of trusting a process exit code.

```sh
make direct3d-preflight
make direct3d-screen
make direct3d-validate
make direct3d-conditional-full
```

`direct3d-conditional-full` cannot bypass or reuse a stale screen decision.
`make direct3d-v0-rejected-validate` independently reopens the retained v0
failure without making it the active default. The v1 validator checks the
execution-policy hash and each process's timeout class/value; a failed full
process emits a checksummed rejected report and cannot retain a canonical
field-bundle index. See `docs/DIRECT_3D_EXECUTION_POLICY.md`.
None of these stages is included in the bounded baseline `make smoke` target.

The v1 screen has now completed and is retained as rejected evidence. Four of
five lanes completed; the double-precision control failed its process gate
because the generic extended-precision absolute tolerance was below the
double-precision residual floor. The conditional full sweep was therefore not
run. More importantly, independent reopening showed that the old raw-edge
"uniform current" metric was not a conservative control-volume current and
that every structured tetrahedral family in the screen inflates DEVSIM's total
dual volume. At official tag `v2.10.0rc1` (commit
`58a9a87083db00c6cadc0b4011c801db2cec5844`),
`TetrahedronEdgeCouple.cc` has SHA-256
`36cdaec6f8de5ff99a7b9ba1186ebc22b547bad9106f54d5fecc0ecd8fd4e4f0`
and sums magnitudes of both circumcentric subface contributions. Ordinary
signed-Delaunay arguments therefore do not cure folded local duals.

The hash-distinct, no-equation v2 discriminator tested all four transfinite
surface arrangements and rejected them before physics: each has
dual/physical volume `1.3333333333333552` and x-flux row imbalance
`0.30769230769232125`. Gmsh-owned extrusion, native Delaunay, and HXT topology
families are being screened in separate immutable successors. No 3D PDE solve
is admissible until one topology passes every dual-volume, ownership,
row-invariance, symmetry, and quality gate.

### Work

- First generate the full-face-contact symmetric tetrahedral device and prove
  1D/2D/3D agreement. Use a partial-contact case only afterward.
- Benchmark DEVSIM's supported 3D Gmsh path for precision, memory, solve time,
  flux reconstruction, and conservative export. A different maintained
  semiconductor solver is considered only if this evidence exposes a concrete
  blocker; project-owned PDE numerics remain prohibited.
- Add scalable bundle loading and mesh-faithful surface/cut-plane rendering.
  Isosurfaces, resampling, glyphs, and streamlines are separate validated
  viewer increments, not prerequisites for accepting the solver.

### Exit gates

- The symmetric 3D case meets the same physical, conservation, refinement,
  cross-solver, and cross-dimensional error budgets.
- Float32 GPU coordinate/value conversion has a measured error bound and never
  replaces float64 analysis/probe data.
- Partial-contact differences are reported against the symmetric control and
  converge under mesh refinement.

## Milestone 5 — closed-circuit magnetostatics

### Integration and orchestration status

The deterministic nominal conductor/air mesh is retained at
`runs/2026-07-16-closed-circuit-mesh-seam-v1/`; it proves topology only. The
physical transfer contract and exact direct-3D source admission are frozen,
but no accepted H(div) transfer field exists yet. The pinned MFEM 4.9
reader/API successor at
`runs/2026-07-16-closed-circuit-current-transfer-reader-v1/` reopens the exact
mesh and current contract at 40/40 gates, including RT(1)/L2(1) space
construction, while creating no field, form, matrix, assembly, or solve. Audit
the retained mesh or independently reopen that reader evidence with:

```sh
make closed-circuit-mesh-audit
make closed-circuit-mesh
make closed-circuit-mesh-audit
make current-transfer-reader-v1-preflight
make current-transfer-reader-v1-validate
```

MFEM v6 is the active analytic integration contract. It has separate
preflight, generation, and independent revalidation commands; v3 remains
rejected evidence under targets whose names say so.

```sh
make mfem-image
make mfem-v6-preflight
make mfem-v6-generate
make mfem-v6-validate

# Diagnostic reproduction only; these cannot satisfy the active gate.
make mfem-v3-rejected-generate
make mfem-v3-rejected-validate
```

Generation returning nonzero is a recorded failed gate, not permission to
relax thresholds or relabel the result.

### Work

- Freeze a conductor geometry containing the semiconductor, contacts, leads,
  return path, and surrounding air. The same integrated current must cross
  every interface and the complete source must be divergence-free.
- Validate the MFEM integration first on a long straight conductor and a closed
  loop with analytic magnetic fields. Then transfer the accepted diode current
  conservatively into the closed conductor model.
- Use the magnetostatic vector-potential formulation with compatible
  `H(curl)`/`H(div)` spaces, explicit gauge handling, and surrounding-domain
  convergence. Never solve magnetics on the cropped two-terminal diode alone.
- Emit `A` and `B` with basis, association, units, gauge, source-current hash,
  and validation provenance in a combined bundle.

### Dependency record to freeze with the adapter

- Candidate stable MFEM: `4.9` (2025-12-11), BSD-3-Clause. Its Tesla miniapp
  provides magnetostatic current-source machinery and explicit divergence
  cleaning; the project should wrap the supported MFEM implementation rather
  than reproduce it.
- MFEM/Tesla is parallel-first. The bootstrap must pin the compiler, MPI,
  Hypre, MFEM build options, and exact source revision before it becomes a
  release gate.

### Exit gates

- Straight-wire and closed-loop analytic errors meet frozen discretisation
  budgets.
- Discrete source divergence, `div(B)`, Ampere-loop residual, current transfer,
  and gauge diagnostics all pass.
- Selected `B` probes and norms change by less than `1%` under mesh and air-
  domain refinement.

## Milestone 6 — provenance-backed silicon model pack

The numerical benchmark remains permanently available. A separate moderate-
doping silicon model may add source-provenanced temperature/doping mobility,
consistent intrinsic density, SRH, Auger, radiative, and applicable surface
recombination one rung at a time. Each rung receives its own validity envelope,
regressions, and reference comparison. Fermi-Dirac statistics, incomplete
ionisation, band-gap narrowing, high-field transport, breakdown, tunnelling,
quantum correction, and self-heating do not enter implicitly.

### Current integration evidence

`model-packs/silicon-moderate-doping-v1.json` now freezes an additive SI
contract for Arora low-field mobility, the measured Misiakos--Tsamakis
intrinsic-density shape explicitly reconciled to Altermatt's 300 K value,
explicit single-level SRH inputs, traditional Dziewior--Schmid Auger
coefficients as reported by Richter, and Trupke's 300 K radiative coefficient.
Its pure evaluators reject source-envelope extrapolation and its opt-in DEVSIM
and ChargeTransport mappings use supported external-solver seams. The focused
tests include known points, equilibrium-zero rates, SI/native conversions,
domain rejection, and deliberate coefficient/unit/sign/provenance mutations.

This closes only the model-input and expression-integration seam. No device
solve or independent reference comparison has been performed with this rung,
so it is not yet a semiconductor acceptance artifact and cannot replace the
numerical benchmark. Surface recombination and Richter's advanced
Coulomb-enhanced Auger parameterisation remain absent rather than implicit.

## Release assembly

The release gate runs locally from exact locks and produces one dated evidence
package. It contains benchmark and geometry specifications, dependency/build
manifests, solver logs, raw and accepted field bundles, refinement and
cross-solver reports, analytic magnetic reports, artifact hashes, browser
numeric tests, and an explicit limitations statement.

The no-solve composition seam is now frozen in
`docs/COMBINED_FIELD_BUNDLE.md`. It accepts only an exact hash chain from an
accepted direct-3D semiconductor index through an accepted physical
closed-circuit current-transfer report to an accepted MFEM diode-self-field
index. It independently binds the transfer's numeric source values to the exact
selected semiconductor state, binds the H(div) field and magnetics solve to the
same content-addressed mesh topology, and admits only the pinned
`pn-junction-closed-circuit-magnetics-v0` benchmark and its schema-valid,
benchmark-gate-complete report. It preserves SI frame, state/bias, association,
basis/order, and field provenance in a lazy-load reference index. This closes the
assembly contract only. The strict `combined-bundle-compose` command now stages,
reopens, and atomically publishes the index while retaining checksummed rejection
evidence, but no production combined bundle can be emitted until all three
upstream artifacts exist and pass their own evidence gates.

Once those artifacts exist, source admission and validation are invoked with
explicit paths and the caller-supplied direct-3D index digest:

```sh
make current-transfer-admit \
  DIRECT_3D_INDEX=/path/to/direct-3d/index.json \
  DIRECT_3D_INDEX_SHA256=<64-hex-sha256> \
  DIRECT_3D_STATE=forward-0p1V

make current-transfer-validate \
  CURRENT_TRANSFER_REPORT=/path/to/current-transfer-report.json \
  DIRECT_3D_INDEX=/path/to/direct-3d/index.json \
  DIRECT_3D_INDEX_SHA256=<64-hex-sha256> \
  DIRECT_3D_STATE=forward-0p1V

make combined-bundle-compose \
  COMBINED_ARTIFACT_ROOT=/path/to/relocatable-root \
  COMBINED_OUTPUT_INDEX=/path/to/relocatable-root/combined-field-bundle-index.json \
  COMBINED_EVIDENCE_DIR=/path/to/fresh-evidence \
  DIRECT_3D_INDEX=... DIRECT_3D_INDEX_SHA256=... \
  CURRENT_TRANSFER_REPORT=... CURRENT_TRANSFER_REPORT_SHA256=... \
  MAGNETICS_INDEX=... MAGNETICS_INDEX_SHA256=... \
  MAGNETICS_VALIDATION_REPORT=... MAGNETICS_VALIDATION_REPORT_SHA256=...

make combined-bundle-validate COMBINED_INDEX=/path/to/combined-index.json
```

These are admission/composition/revalidation commands, not solvers or substitutes
for the missing upstream artifacts. There is no aggregate `full-release` target
and the baseline `make smoke` target makes no full-release claim.

No milestone is renamed "validated" because its image looks reasonable. If an
upstream solver disagreement, licensing issue, non-divergence-free current, or
unsupported 3D mesh prevents an exit gate, execution stops at that named gate
with a minimal reproduction instead of substituting unreviewed numerics.
