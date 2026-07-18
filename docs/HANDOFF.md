# Handoff to the next agent

Last updated: 2026-07-18

## Stop condition

The repository is paused at the user's request. **Do not automatically resume
implementation, builds, tests, containers, or solver executions.** Wait until
the user explicitly asks to continue. When work resumes, first confirm which of
the two tracks below the user wants.

Read these files before taking action:

1. `AGENTS.md`
2. `docs/WORKLOG.md`
3. `docs/PN_JUNCTION_SCOPE.md`
4. `docs/FULL_OBJECTIVE_PLAN.md`
5. `docs/CONVENTIONS.md`
6. `docs/CLOSED_CIRCUIT_CURRENT_TRANSFER.md`
7. `docs/MFEM_VIEWER_SAMPLING.md`
8. the combined-field-bundle contract/documentation in `docs/`

Treat `docs/WORKLOG.md` as the current status overlay. Some older planning
documents describe the intended objective but predate the 2026-07-18 MFEM D1
evidence.

## Current truth in one paragraph

The 1D and 2D semiconductor gates are accepted; production direct 3D is not.
The ChargeTransport v6 direct-3D result is only an
`accepted-bounded-biased-tracer`. Closed-circuit topology and the MFEM transfer
reader are accepted, but no transferred current field exists. The MFEM annular
v3 solve is numerically healthy and fully sealed, yet correctly rejected by its
original contract because three spatial accuracy gates miss 1--2% limits. It
would pass a separately governed 5% visualization policy. No coupled
semiconductor-current-to-MFEM solve or full solver-backed browser bundle exists.

## Non-negotiable evidence rules

- Never edit, replace, append producer data to, or relabel v1, v2, or v3 run
  evidence. In particular, v3 remains `d1-rejected`.
- Never weaken a frozen contract after observing its result.
- A relaxed policy must be hash-distinct, bind the original report and seals,
  and derive its decision only from sealed primitive observables.
- Do not rerun the v1, v2, or v3 PDE solve merely to change policy.
- Do not promote the bounded ChargeTransport tracer to production direct-3D
  evidence.
- Do not claim that the current-transfer reader creates a current field. It
  currently validates input and constructs spaces only.
- Do not rescale, renormalize, reassociate, or silently interpolate a field to
  make a gate pass.
- Do not let the normal viewer render a rejected bundle without an explicit,
  visibly labeled non-production preview route.
- Preserve units, basis, association, orientation, mesh hashes, source hashes,
  solver versions, and policy identity through every adapter.
- Fail loudly on mismatched mesh identity, current orientation, units, source
  state, or finite-element collection.

## Choose a track on resume

### Track A: visualization-first at 5% spatial accuracy

This is the fastest credible route to a complete visible pipeline if the user
does not currently care about solver accuracy. It must be presented as an
educational or visualization-grade result, not a quantitatively converged
release.

First obtain an explicit user decision on:

1. the policy name, recommended as `visualization-grade-5pct`;
2. whether it may enter the normal viewer as accepted-for-visualization, or
   must use a separately labeled preview route; and
3. whether the bounded ChargeTransport direct-3D tracer is an acceptable source
   for the first coupled smoke, or whether the smoke should initially use an
   explicitly synthetic/frozen source.

Recommended execution sequence follows.

#### A1. Create a no-solve policy successor for v3

Implement a new benchmark/policy evaluator. Use a new version and semantic
hash; do not edit the v3 contract or run directory.

The successor should:

- bind the v3 producer seal, validation seal, report SHA-256, contract semantic
  hash, and exact mesh hash;
- verify `SHA256SUMS` before evaluation;
- read sealed JSON observables, not MFEM `.gf` field files, for acceptance;
- reproduce the complete original gate inventory;
- change only the three spatial limits implicated by v3 to exactly 0.05:
  conformal discrete curl-H flux and the analytic average-Bz observation disks;
- keep primary PCG, source compatibility, source weak divergence, H recovery,
  div-B, marker, quadrature, resource, topology, and provenance limits exactly
  strict;
- emit a status no stronger than `visualization-grade` or
  `d1-pass-proceed-to-convergence`;
- keep a separate `release_acceptance: false` assertion; and
- make clear that no new PDE solve occurred.

Add tests that perturb at least the threshold, source report hash, producer
seal, validation seal, gate inventory, and a strict non-spatial tolerance.
Every perturbation must reject. Also prove that the original v3 status remains
unchanged.

This is a policy/evidence operation only. It should not start Docker or MFEM.

#### A2. Freeze the first coupled state

Select exactly one semiconductor state for the tracer smoke, likely `+0.1 V`
if that state is present in the accepted/bounded source evidence. Verify the
actual state before freezing it; do not rely on this suggestion alone.

Record:

- input bundle SHA-256 and producing contract;
- bias, temperature, material parameters, geometry, and coordinate convention;
- current density units and sign convention;
- whether values are nodal, cellwise, face/flux, or quadrature-associated;
- exact source mesh identity; and
- the claim boundary: bounded integration smoke, not production accuracy.

#### A3. Implement the actual current-transfer field

Start from `docs/CLOSED_CIRCUIT_CURRENT_TRANSFER.md`, the existing schema and
contract, and the accepted reader evidence. Extend the adapter so it produces
an H(div)-conforming closed-circuit field on the exact target mesh.

Required invariants:

- the device current is integrated on a declared terminal cross-section;
- leads and the return path carry the same signed total current;
- all interface normals and current orientations are explicit;
- the transfer field is closed and satisfies the predeclared divergence gate;
- source/target mesh hashes and any mapping identity are recorded;
- no hidden global rescaling occurs;
- transfer residuals and current conservation are computed from primitive
  integrals; and
- the produced field has a versioned schema and immutable artifact hashes.

Important finite-element trap: the existing transfer reader constructs
`RT_FECollection(1)` and `L2_FECollection(1)`, while the Tesla order-1 output
seen in this repository is named `RT_3D_P0`. Do not assume matching integer
labels imply matching spaces. Inspect dimension, order convention, basis,
Piola mapping, orientation, and collection metadata explicitly.

Before running an expensive coupled solve, add manufactured transfer tests for:

- constant straight current;
- orientation reversal;
- mismatched units;
- mismatched mesh hash;
- a deliberately open circuit;
- a deliberately divergent field; and
- equal-current checks at the device, lead, loop, and return interfaces.

#### A4. Replace the analytic source with the transferred field

Create a new coupled MFEM/Tesla adapter and a new benchmark identity. It must
consume the transfer field on the exact expected mesh rather than invoking the
analytic annular-current callback.

Keep the v3 outer-only projector/boundary-marker correction. Verify that every
translation unit using the changed MFEM header is rebuilt together; v3 showed
that a header-only change can otherwise create an ODR seam with
`libmfem-common`.

The preflight should reject before solve on:

- source/target mesh mismatch;
- wrong RT collection, dimension, order, or association;
- units or orientation mismatch;
- current-conservation or divergence failure;
- missing provenance/seals; or
- unexpected boundary attributes, especially embedded observer attributes
  101--104 versus physical outer boundary attribute 1.

Use one bounded raw execution only after the contract, command, input hashes,
resource limits, and failure behavior are frozen. Do not add fallback solves or
post-observation parameter changes.

#### A5. Export a browser-native field bundle

The browser must not parse MFEM `.gf` files. Add a deterministic exporter that
produces a versioned, checksummed bundle containing the minimum data needed by
the viewer:

- display mesh topology and coordinates;
- field names, units, basis/association, component order, and coordinate frame;
- magnetic B and any displayed semiconductor fields;
- source-state, transfer, solver, mesh, policy, and artifact provenance;
- acceptance class and an unambiguous non-production label; and
- explicit resampling metadata if a surface, cut plane, glyph grid, or streamline
  seed lattice is derived from the native field.

Follow `docs/MFEM_VIEWER_SAMPLING.md` and the existing combined-field-bundle
contract. Preserve native values in the scientific artifacts even if the web
bundle contains derived samples. Add numeric probe tests at fixed coordinates
and schema/hash rejection tests.

#### A6. Wire real data into the Three.js viewer

Keep rendering separate from scientific acceptance. The viewer should:

- load only schema-valid, checksum-valid bundles;
- display the source bias, units, policy class, mesh/solver provenance, and
  visualization-grade warning;
- expose a small set of fixed numeric probes that agree with exporter tests;
- distinguish native from interpolated/resampled quantities;
- fail visibly for missing, malformed, rejected, or policy-incompatible data;
  and
- avoid silently falling back to mock data.

If a diagnostic preview route is chosen, make its UI visually unmistakable and
keep it outside the normal accepted-bundle path.

#### A7. Add the tracer-bullet smoke

Provide one bounded command that starts from the exact frozen semiconductor
artifact and ends at a viewer-loadable bundle. The command should be
restart-safe and should not recompute accepted upstream artifacts by default.

The smoke must assert:

1. all input hashes and policy identities match;
2. the current-transfer conservation and divergence gates pass;
3. the coupled MFEM run consumes that exact transferred source;
4. the browser exporter consumes that exact MFEM result;
5. fixed numeric probes survive the export within declared serialization or
   sampling tolerance; and
6. a rejected or tampered artifact cannot reach the normal renderer.

The resulting claim should be limited to end-to-end integration and visible
solver-backed data. It must not claim production semiconductor accuracy,
magnetic convergence, or research-grade release acceptance.

### Track B: research-grade field acceptance

Choose this track if the user wants quantitative release evidence before the
full viewer integration.

Do not reinterpret v3 as a pass. Instead:

1. create a hash-distinct D0 successor derived from the accepted D0 generator;
2. refine locally around the conformal Ampere surface and observation disks,
   while controlling the air-domain boundary;
3. freeze a new topology/oracle contract and verify resource budgets before any
   solve;
4. run one new D1 solve only after preflight passes;
5. demonstrate mesh, observer, and air-domain convergence rather than a
   single-mesh threshold crossing;
6. complete accepted straight-conductor field evidence; and
7. only then promote annular-loop magnetic evidence toward release acceptance.

This track is materially more expensive. It still does not remove the need for
the current-transfer, browser-export, and viewer tasks in A3--A7.

## Suggested first read-only checks after authorization

Run read-only checks before modifying anything:

```bash
git status --short
ps -ef | rg 'docker|mfem|tesla|gmsh|devsim|julia' || true
sha256sum -c runs/2026-07-18-mfem-annular-loop-v8-d1-v3/SHA256SUMS
```

Then inspect, without editing, the v3 contract, report, independent validation,
and producer observables:

```bash
sed -n '1,240p' benchmarks/mfem-annular-loop-v8-d1-v3.json
sed -n '1,240p' runs/2026-07-18-mfem-annular-loop-v8-d1-v3/report.json
sed -n '1,240p' runs/2026-07-18-mfem-annular-loop-v8-d1-v3/validation-report.json
sed -n '1,240p' runs/2026-07-18-mfem-annular-loop-v8-d1-v3/producer-observables.json
```

Do not assume the worktree is clean. Preserve all unrelated and untracked user
files. Use `rg`/`rg --files` for discovery and `apply_patch` for hand edits.

## Verification discipline on resume

For each new milestone:

1. freeze the contract and exact command first;
2. add unit and perturbation tests before a costly raw run;
3. run focused tests and targeted lint;
4. run the full test suite when the integration boundary warrants it;
5. record the distinction between pre-existing lint failures and new failures;
6. perform preflight resource checks before containers or PDE solves;
7. run each raw evidence job at most as authorized by its contract;
8. seal outputs before interpretation; and
9. validate from sealed primitive artifacts using an independent path where
   required.

Never report whole-repository Ruff as passing until the 73 known pre-existing
errors in `mfem_annular_v8_d1_topology_d0.py` have actually been addressed in a
separately authorized change.

## Definition of the next meaningful milestone

For Track A, the next meaningful milestone is not merely “the v3 numbers pass
at 5%.” It is:

> A hash-distinct, tested, no-solve visualization policy accepts the immutable
> v3 observables without changing any strict numerical-integrity gate, while v3
> itself remains rejected and release acceptance remains false.

After that, the next implementation milestone is:

> One frozen semiconductor state produces a sealed, conservative closed-circuit
> H(div) current artifact whose total current, units, orientation, topology, and
> provenance are independently checkable before MFEM consumes it.

Do not skip directly to browser polish. The current-transfer artifact is the
critical seam and should be made trustworthy first.

## Files and facts most likely to prevent mistakes

- Canonical v3 run: `runs/2026-07-18-mfem-annular-loop-v8-d1-v3/`
- Canonical v3 status: `d1-rejected`
- Canonical v3 producer seal:
  `febac8c7fffba6e941d064474d5c781db64e55ce808125f8d2312c1816793cfd`
- Canonical v3 validation seal:
  `149e49c55d7ec61ffcc93b7baaa39859e83e5d51d8ac358fc33798745e6fe4ea`
- Canonical accepted D0 mesh SHA-256:
  `9e9c91cb18caf72131c309e94bf6a537f5ed0b9ad248e175841f347bc2116527`
- v3 has excellent algebraic behavior; its three failures are spatial accuracy
  only.
- A 5% spatial policy would pass the observed v3 errors, but is not convergence.
- The transfer reader is not the transfer implementation.
- The bounded direct-3D tracer is not production direct-3D evidence.
- The basic viewer is not the completed solver-backed coupled visualization.

## Pause state for the next agent

At handoff, no further work is authorized. Acknowledge the existing evidence,
ask the user which track to resume if their next instruction does not make that
clear, and only then create a new implementation plan. Do not start a solver or
modify an immutable run while waiting.
