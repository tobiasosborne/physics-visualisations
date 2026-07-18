# Combined semiconductor and magnetics field bundle

Status: composition contract and atomic production command implemented; production
assembly blocked on accepted upstream artifacts, 2026-07-16.

The combined field bundle is a small content-addressed index. It does not copy,
resample, smooth, normalize, or solve any scientific field. Its only job is to
prove that one accepted direct-3D semiconductor state, the accepted closed-circuit
current transfer derived from that exact state, and the accepted MFEM self-field
derived from that exact transfer form one immutable chain.

No production combined index exists yet. In particular, the synthetic 1 A current
control and the analytic annular-loop magnetics studies are not diode artifacts and
cannot satisfy this contract.

## Artifact chain

The schema is `schemas/combined-field-bundle-index.schema.json`; the composer and
independent revalidator are in
`src/physics_visualisations/combined_bundle.py`. Admission is fail closed:

```text
accepted field-bundle-index/v0
  claim: mesh-refined-3d-symmetry
  selected non-equilibrium state + float64 analysis chunk
        |
        | exact index, validation-report, state-chunk SHA-256
        v
accepted current-transfer-report/v0
  claim: closed-circuit-current-transfer
  MFEM Raviart-Thomas H(div) current, no post-solve rescaling
        |
        | exact transfer-report and H(div)-field SHA-256
        v
accepted magnetics-field-bundle-index/v0
  claim: closed-circuit-diode-self-field
  MFEM Nedelec H(curl) A and Raviart-Thomas H(div) B
        |
        v
combined-field-bundle-index/v0
  claim: content-integrity-and-state-linkage only
```

Every JSON index, validation report, mesh, environment record, current field, and
magnetic field referenced along that path must exist below the relocatable combined
artifact root and match its declared SHA-256. The combined index records byte
lengths for its three top-level JSON references. A missing file, path escape,
changed byte, rejected status, failed upstream gate, or broken source-hash link is
fatal.

The composer invokes the full scalable direct-3D index validator, including its
chunk hash, range, dtype, shape, cardinality, and render-error checks. It then
validates the physical transfer report against
`schemas/current-transfer-report.schema.json`. A
`current-transfer-control/v0` document is structurally different and is never an
admissible substitute. The magnetics index uses
`schemas/magnetics-field-bundle-index.schema.json`; its report is separately frozen
by `schemas/magnetics-validation-report.schema.json` and the exact benchmark
`benchmarks/pn-junction-closed-circuit-magnetics-v0.json`. Acceptance requires MFEM
4.9, the exact benchmark bytes and identity, the complete benchmark-defined gate
set with unchanged thresholds, and exact references back to the physical transfer
report, H(div) source field, and owning transfer mesh. A hash-linked arbitrary JSON
benchmark or self-declared report cannot satisfy this boundary.

The transfer report's terminal currents, source diagnostics, selected analysis
chunk, axis current, and cycle current are re-derived from the already fully
validated direct-3D state. A self-consistent transfer report that references the
right state but substitutes different numeric source values is rejected. The
Raviart--Thomas GridFunction records `topology_reference=mesh.artifact` and the
exact mesh SHA-256. The magnetics source and solve mesh must both be that same
accepted transfer mesh; a field file cannot be detached from its finite-element
topology or silently reassociated to another mesh.

## Frames, states, and fields

The frozen full-face transfer contract embeds the semiconductor device frame into
the closed-circuit frame with the identity transform. Both are right-handed
Cartesian SI frames with `x,y,z` axes and origin `[0,0,0] m`. The combined index
records the transform and the SHA-256 of the transfer benchmark that defines it.
Changing an axis, unit, origin, handedness, or transform invalidates the index.

V0 composes one solved stationary state at a time. The semiconductor state id and
three terminal-bias values must exactly match the transfer selection and the
magnetics state. A later multi-state release may contain multiple independently
composed v0 indexes or introduce a separately reviewed schema version; it must not
infer magnetic states between solved biases.

The field catalog copies, without reinterpretation:

- each selected semiconductor field's unit, association, topology reference,
  component names, basis order, analysis dtype, and state-chunk hash;
- the transferred total conventional-current field's `A/m^2` unit,
  Raviart--Thomas H(div) association/family/order, float64 type, field hash,
  topology reference, and exact owning-mesh hash;
- MFEM vector potential `A` in `T*m` in its Nedelec H(curl) GridFunction and
  magnetic flux density `B` in `T` in its Raviart--Thomas H(div) GridFunction,
  including basis orders, topology references, and analysis hashes.

The index is the lazy-load viewer entry point: indexes are loaded first, every
requested payload hash is checked before use, state data is lazy, raw analysis
values are authoritative, and the renderer is forbidden to repair data.
Semiconductor `E` and total `J` are available as exact float64 element-edge
component/magnitude probes only; the direct-3D v0 schema provides no render
payload for those vectors.

Native MFEM finite-element coefficients are still never interpreted directly in
JavaScript. `A` and `B` rendering requires a second, explicit, accepted
`mfem-viewer-sampling-bundle/v0` derived index that hash-links back to these exact
combined-index bytes and upstream fields. That governed derivative provides
MFEM-evaluated float64 tetrahedron-barycentre probes and bounded float32 render
copies. The transferred H(div) `J` remains unavailable because no corresponding
browser-sampling schema exists; its catalog entry is disabled rather than
reassociated or inferred.

## Python API and controls

`compose_combined_bundle(...)` requires caller-supplied expected SHA-256 values for
all three upstream indexes and an explicit selected state. All paths must already
be inside the output index's parent directory, making the result relocatable.
`validate_combined_bundle(...)` reloads every source, reruns admission, reconstructs
the complete combined metadata, and requires byte-for-byte semantic equality with
the stored JSON object.

## Atomic production composition

The production command takes four explicit, caller-hash-bound JSON inputs: the
semiconductor index, current-transfer report, MFEM magnetics index, and the MFEM
validation report already referenced by that index. It does not discover a
"latest" run or trust an index to select its own report. The explicit report path
and SHA-256 must exactly equal the magnetics index reference.

The `--artifact-root` necessarily already contains the complete immutable upstream
chain, so it is not an empty output directory. This is required by the existing
relocatable no-copy contract: every lazy-load path is relative to the combined
index and no scientific field is copied into a new package. The final index must
be a new direct child of that root. Composer-owned bytes are first written to a
fixed, new staging path on the same filesystem and to a separate caller-specified
fresh evidence directory. The staged index is reopened through the full combined
validator. The atomic rename to the final index is the last write and never
replaces an existing file.

For both admitted and rejected attempts the evidence directory contains
`composition-request.json`, the schema-backed `composition-report.json`, and a
complete sorted `SHA256SUMS`. Contract, serialization, validation, and publication
failures retain `status=rejected`, the failing stage and error, while removing only
a staging file created by that attempt. A pre-existing final index or staging path
is rejected and left byte-for-byte untouched. Rejection evidence cannot be loaded
as an accepted combined index. A successful attempt report says
`status=admitted`, not `accepted`: it records the validated candidate before the
final rename, so a process crash cannot leave evidence that falsely claims an
unpublished index exists. The atomically published combined index itself carries
the acceptance status.

```sh
make combined-bundle-compose \
  COMBINED_ARTIFACT_ROOT=/path/to/relocatable-root \
  COMBINED_OUTPUT_INDEX=/path/to/relocatable-root/combined-field-bundle-index.json \
  COMBINED_EVIDENCE_DIR=/path/to/fresh-composition-evidence \
  DIRECT_3D_INDEX=/path/to/relocatable-root/semiconductor/field-bundle-index.json \
  DIRECT_3D_INDEX_SHA256=<admitted-sha256> \
  CURRENT_TRANSFER_REPORT=/path/to/relocatable-root/current-transfer-report.json \
  CURRENT_TRANSFER_REPORT_SHA256=<admitted-sha256> \
  MAGNETICS_INDEX=/path/to/relocatable-root/magnetics-field-bundle-index.json \
  MAGNETICS_INDEX_SHA256=<admitted-sha256> \
  MAGNETICS_VALIDATION_REPORT=/path/to/relocatable-root/magnetics/validation-report.json \
  MAGNETICS_VALIDATION_REPORT_SHA256=<admitted-sha256> \
  DIRECT_3D_STATE=forward-0p1V
```

All four source paths must resolve below `COMBINED_ARTIFACT_ROOT`; path escapes,
symlink escapes, omitted hashes, and stale output paths fail before admission. The
command runs no DEVSIM, Gmsh, transfer, or MFEM process.

The focused tests create ephemeral synthetic accepted-shaped artifacts in a
temporary directory. Those files are never installed under `runs/`, carry explicit
synthetic-control limitations, and make no physics claim. The tests prove that
hash, acceptance status, SI unit, coordinate frame, state mapping, and combined
field-metadata mutations fail. Additional red/green controls prove that coherently
forged transfer-source values, a mismatched current or solve mesh, an arbitrary
magnetics benchmark, and a minimal self-declared magnetics report fail admission.

Revalidate a published production index only by naming it explicitly:

```sh
make combined-bundle-validate COMBINED_INDEX=/path/to/combined-index.json
```

This reloads and re-admits the entire referenced chain; it is not a solver command.
No canonical production index exists until all three upstream artifacts are
accepted. In particular, implementing the composer does not unblock the absent
accepted direct-3D, H(div) current-transfer, or diode-self-field evidence.

```sh
uv run --frozen ruff check \
  src/physics_visualisations/combined_bundle.py tests/test_combined_bundle.py
uv run --frozen ruff format --check \
  src/physics_visualisations/combined_bundle.py tests/test_combined_bundle.py
uv run --frozen pytest -q tests/test_combined_bundle.py
```
