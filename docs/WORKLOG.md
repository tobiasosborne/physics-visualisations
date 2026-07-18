# Project worklog

Last updated: 2026-07-18

Status: **paused at the user's request**. No implementation, build, test, solver,
container, or subagent work should resume until the user explicitly asks for it.

This document records the current evidence state. It does not change the status
of any immutable run bundle or relax any benchmark contract.

## Objective

Build an open-source, research-grade semiconductor-to-magnetostatics pipeline
and a Three.js scientific viewer. The intended production path is:

1. solve the semiconductor device;
2. export a unit-explicit current field with immutable provenance;
3. construct a conservative closed-circuit H(div) current field;
4. solve magnetostatics with MFEM/Tesla;
5. export a versioned browser field bundle; and
6. render only evidence accepted for the selected, clearly named policy.

The project policy is integration rather than reimplementation:

- DEVSIM is the primary semiconductor solver;
- ChargeTransport.jl/VoronoiFVM is an independent or alternate solver path;
- Gmsh owns mesh generation;
- MFEM/Tesla owns magnetostatics; and
- Three.js owns browser visualization.

## Accepted evidence

The following run directories are the canonical accepted evidence currently in
the repository:

| Capability | Evidence | Result |
| --- | --- | --- |
| DEVSIM 1D stationary DC sweep | `runs/2026-07-16-pn-junction-dc-sweep-v0/` | accepted |
| ChargeTransport/VoronoiFVM 1D comparison | `runs/2026-07-16-charge-transport-v2-accepted/` | accepted, 149/149 gates |
| Manufactured semiconductor operators | `runs/2026-07-16-semiconductor-manufactured-operators-v2/` | accepted, 54/54 gates |
| DEVSIM 2D symmetry | `runs/2026-07-16-pn-junction-2d-symmetry-v2/` | accepted, 327/327 gates |
| Closed-circuit topology mesh | `runs/2026-07-16-closed-circuit-mesh-seam-v1/` | topology evidence only |
| MFEM current-transfer reader | `runs/2026-07-16-closed-circuit-current-transfer-reader-v1/` | accepted, 40/40 gates; spaces only |
| Straight-conductor magnetics D0 | `runs/2026-07-16-mfem-straight-conductor-v1-mesh-d0/` | accepted topology/oracle; no field solve |
| Annular-loop MFEM v8 D0 | `runs/2026-07-16-mfem-annular-loop-v8-d1-topology-d0-v3/` | accepted topology/oracle; no field solve |

The accepted annular D0 mesh has SHA-256
`9e9c91cb18caf72131c309e94bf6a537f5ed0b9ad248e175841f347bc2116527`.
It contains 202,779 tetrahedra, with 35,727 H1 DOFs, 242,382
`ND_3D_P1` DOFs, and 409,435 `RT_3D_P0` DOFs.

The completed ChargeTransport direct-3D v6 tracer is intentionally narrower
than production evidence. Its correct status is
`accepted-bounded-biased-tracer`: it is a single-mesh symmetry-case tracer, not
an accepted production direct-3D semiconductor solve. Its one raw execution
completed in 111.19 seconds with exit code 0 and peak RSS 1,455,940 KiB.

## Rejected and incomplete evidence

The DEVSIM direct-3D topology candidates v2, v3, and v4 are rejected no-solve
evidence because of dual-volume/topology defects. They must not be treated as
accepted direct-3D device evidence.

The current-transfer reader evidence constructs `RT(1)` and `L2(1)` spaces but
does not create a current field, assemble a form or matrix, or run a solve. The
closed-circuit mesh evidence proves topology only.

The basic Three.js smoke viewer exists, but it is not yet the full coupled
semiconductor-to-MFEM viewer.

## MFEM annular-loop D1 lineage

### v1: immutable preflight rejection

Run: `runs/2026-07-18-mfem-annular-loop-v8-d1-v1/`

The regular-96-gon source-volume identity was invalid. The preflight failed and
no PDE solve ran. Producer seal:
`c36fda9f29b944dbc12f6dc55b668a6c0c6698b6122204d9872cbd58a6fa804f`.

### v2: immutable solver rejection

Run: `runs/2026-07-18-mfem-annular-loop-v8-d1-v2/`

Preflight passed and Tesla ran exactly once, but primary PCG diverged: the best
residual was approximately `2.273e-7` at iteration 9 and the final residual was
`2.14497` at iteration 21. Outer-only source compatibility
(`8.468784e-8`), weak divergence (`2.889999e-10`), source flux error (3.28%),
and disk checks failed. A post-solve runner key bug
(`normalization_coefficient`) prevented normal report construction, but the
failure bundle was sealed. Producer seal:
`a11eff1ed46c1f0d8d178868bf2fcb77eda36b94a6f3338effcb9dbffc4c3505`.

Root cause: upstream MFEM `DivergenceFreeProjector` treated every positive
boundary attribute as essential, including embedded observation surfaces
101--104. Tesla's curl-curl problem used only outer attribute 1. The mismatched
boundary treatment made the right-hand side incompatible with the singular
curl-curl gradient kernel.

### v3: immutable scientific rejection with healthy numerics

Run: `runs/2026-07-18-mfem-annular-loop-v8-d1-v3/`

v3 changed one scientific axis: it propagated the outer-only boundary marker
into MFEM's source projector. `libmfem-common` was rebuilt against the patched
header to avoid an ODR seam.

Identity and provenance:

- contract semantic SHA-256:
  `15ae2d9712d16b6fb89f329e7b3ed9134f7c3dc11d96f7645b46adb9ba186fc2`;
- frozen raw contract SHA-256:
  `d133556ee6ff23ee8b47cd304dd6e96b7e908f70be8bcd3b2e694441a22f6dda`;
- image ID:
  `sha256:5bf9be1a19fbd818795b8c4ba2d60186801ae4ce087390124599c486a8ee948e`;
- producer executable SHA-256:
  `960edf94ee9377a16e47c9ab02fbf0170301f34889c466db46b5a81963953495`;
- preflight executable SHA-256:
  `63001364d564faef7e07ccb16b531f425fef46569c3a513c6777c900634067c6`.

Numerical result:

- primary PCG converged monotonically in 17 iterations to
  `4.10854e-13`;
- source weak divergence was `1.6993818037773804e-18`;
- source gradient compatibility was `5.2845203256524971e-16`;
- H recovery was `7.2808438564e-13`;
- solve wall time was `220.98054717999185` seconds;
- preflight wall time was `7.306741806998616` seconds;
- peak memory was 542,834,688 bytes; and
- retry count was zero.

All solver, topology, marker, quadrature, resource, field-integrity,
compatibility, divergence, and recovery gates passed. Three predeclared spatial
accuracy gates failed:

| Gate | Observed | Contract limit |
| --- | ---: | ---: |
| conformal discrete curl-H flux / Ampere | 3.5051445854% | 2% |
| disk 103 analytic average Bz | 1.4121889516% | 1% |
| disk 104 analytic average Bz | 1.4997495607% | 1% |

Disk 102 passed at approximately 0.4259%. The canonical status is and must
remain `d1-rejected`. This is a scientific rejection, not an execution-pipeline
failure.

All 18 producer artifacts pass `SHA256SUMS`. Independent validation also
reported `d1-rejected`.

- producer seal:
  `febac8c7fffba6e941d064474d5c781db64e55ce808125f8d2312c1816793cfd`;
- report SHA-256:
  `561a15846fbc70f8e1f5857399b8c6faef14289829c17b1a83eedd68097e33b2`;
- validation SHA-256:
  `ede526bd89fcdaafabb4ba3ef199965c22bf70ae1a662ab56ea5a26582e0149c`;
- validation seal:
  `149e49c55d7ec61ffcc93b7baaa39859e83e5d51d8ac358fc33798745e6fe4ea`.

Primary files:

- `runs/2026-07-18-mfem-annular-loop-v8-d1-v3/report.json`
- `runs/2026-07-18-mfem-annular-loop-v8-d1-v3/validation-report.json`
- `runs/2026-07-18-mfem-annular-loop-v8-d1-v3/producer-observables.json`
- `benchmarks/mfem-annular-loop-v8-d1-v3.json`
- `src/physics_visualisations/mfem_annular_v8_d1_v3.py`

The relevant MFEM/Tesla patches and container definition are:

- `magnetics/pfem-extras-outer-only-projector.patch`
- `magnetics/tesla-projector-boundary-marker.patch`
- `magnetics/annular_loop_v8_d1_producer_v3.patch`
- `magnetics/Dockerfile.mfem-annular-v8-d1-v3`

## Interpretation of a 5% visualization tolerance

If a new, predeclared visualization policy set the three spatial field-accuracy
limits above to 5%, the already sealed v3 observables would pass every gate.
That would justify a narrowly named status such as
`visualization-grade` or `d1-pass-proceed-to-convergence`. It would not prove
mesh convergence or quantitative production accuracy.

The v3 run itself must remain rejected under its original contract. Any relaxed
interpretation must be a hash-distinct policy successor that binds to the v3
seals, recomputes gates from sealed primitive observables, and does not rerun or
mutate v3. Only spatial display-accuracy gates may be relaxed. Solver residual,
conservation, compatibility, divergence, field-integrity, topology, resource,
and provenance gates must remain strict.

## Verification state at pause

Before the v3 raw run:

- the full Python test suite passed: 376 tests in 178.44 seconds;
- focused D1 tests passed: 26 tests; and
- targeted Ruff checks for the v3 runner and tests passed.

The repository-wide `ruff check .` did not pass. It reported 73 pre-existing
style errors in
`src/physics_visualisations/mfem_annular_v8_d1_topology_d0.py`. Those unrelated
errors were not changed. Do not report whole-repository lint as green.

No tests or solvers were run while creating this worklog and handoff.

## Remaining work

Ignoring solver accuracy for the moment, approximately 40--50% of the full
integration path remains. Reusing the existing annular-loop MFEM result only to
drive a viewer would leave approximately 10--20% of that narrower demonstration.

The material remaining work is:

1. Produce acceptable production direct-3D semiconductor evidence, or formally
   scope a bounded visualization-grade source state.
2. Export its current with stable units, association, orientation, mesh identity,
   and solver provenance.
3. Construct an actual conservative, closed-circuit H(div)/RT current field.
4. Feed that transferred field into MFEM/Tesla instead of the analytic annular
   source callback.
5. Export MFEM mesh and fields into a versioned browser bundle; the browser
   must not parse MFEM `.gf` files directly.
6. Connect real solver output to the Three.js viewer with explicit
   accepted/preview policy behavior.
7. Add a bounded, one-command end-to-end smoke test from a frozen semiconductor
   state through the visible browser result.
8. For research-grade release claims, add mesh/observer/air-domain convergence
   and accepted straight-conductor and annular-loop field evidence.

The largest integration risk is the semiconductor-current-to-MFEM seam, not the
viewer rendering code.

## Pause record

Work was stopped on 2026-07-18 at the user's request. At the pause point there
were no intentionally active solver or container processes and all delegated
agents had been stopped. The next agent must begin with the instructions in
`docs/HANDOFF.md` and must wait for explicit user authorization before starting
implementation.
