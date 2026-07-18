# AGENTS.md — physics-visualisations

This repository is building a research-grade semiconductor simulation and
scientific-visualisation pipeline. The first bounded target is a silicon p-n
junction. Treat the repository as both software and a reproducible numerical
record.

The central failure mode is a physically plausible picture backed by an
untraceable, unconverged, incorrectly interpreted, or silently rescaled
calculation. A successful render is not evidence that the physics is correct.

This file applies to the whole repository. A more local `AGENTS.md` may add
directory-specific instructions but must not weaken the laws below.

## Entry point and current state

Read, in order, before substantive work:

1. `AGENTS.md`.
2. `docs/PN_JUNCTION_SCOPE.md`, currently the product and physics contract.
3. `docs/FULL_OBJECTIVE_PLAN.md` for the active gated delivery sequence.
4. `benchmarks/pn-junction-1d-v0.json` and `docs/CONVENTIONS.md` for the
   accepted tracer contract.
5. The relevant adapter, schema, validation, and viewer documentation.
6. The producing run bundle before interpreting any generated field data.

The repository now has an accepted tracer benchmark, pinned DEVSIM adapter,
association-corrected mesh/tolerance DC study, immutable eleven-state
fine-mesh sweep bundle, independent project validation, Three.js smoke viewer,
and an accepted mesh-refined full-face 2D symmetry benchmark at
`runs/2026-07-16-pn-junction-2d-symmetry-v2/`. That 2D result is bounded to a
numerically one-dimensional symmetry case, not general finite-contact 2D
behavior. The direct-3D v0 discriminator is retained as rejected timeout
evidence. The hash-distinct v1 screen completed four of five process lanes and
is rejected; its double-precision control used an inadmissible stopping policy,
and the retained primary meshes expose transverse bias plus an unsigned
circumcentric-dual volume defect. The prohibited conditional full sweep did
not run. The no-solve v2 D0 geometry discriminator at
`runs/2026-07-16-pn-junction-3d-geometry-discriminator-v2/` independently
reopens the rejected v1 evidence and rejects all four distinct Gmsh transfinite
surface arrangements before any equation is created. The hash-distinct v3
topology discriminator at
`runs/2026-07-16-pn-junction-3d-topology-discriminator-v3/` also rejects a
reflection-symmetric y-z extrusion and native 3D Delaunay after geometry
import, and rejects native HXT at a near-degenerate-tetrahedron preflight; no
candidate is eligible for a PDE screen. The no-solve v4 BCC discriminator
shows an ideal local lattice can be dual-exact but rejects both maintained
Gmsh-owned embedded-site production candidates on the frozen dual, row, and
symmetry gates. The accepted independent
ChargeTransport/VoronoiFVM comparison is frozen at
`runs/2026-07-16-charge-transport-v2-accepted/`. That accepted 1D comparison is
not an oracle for the direct-3D candidate. The ChargeTransport direct-3D v2
no-solve tensor/contact preflight passed, but its bounded Float64 tracer timed
out during the first 1D equilibrium assembly; every scientific gate remains
not-evaluated in
`runs/2026-07-16-charge-transport-3d-tracer-v2-rejected-timeout/`. The
3D-first ChargeTransport v3 screen is retained at
`runs/2026-07-16-charge-transport-3d-equilibrium-v3-screen/` as
`adapter-contract-invalid-before-equilibrium`: the project adapter's boundary
region 0 reached a one-based upstream contact lookup before equilibrium. This
is not a ChargeTransport/VoronoiFVM no-go, all physics gates are not evaluated,
and the source-supported positive-region `InterfaceNone` correction remains a
proposal requiring no-solve preflight review before any further PDE run. The
manufactured Poisson and
continuity-operator study is accepted at 54/54 gates in
`runs/2026-07-16-semiconductor-manufactured-operators-v2/`; its v0 and v1
predecessors remain rejected evidence. The straight-conductor v1 conformal
mesh/API D0 is accepted at 89/89 gates in
`runs/2026-07-16-mfem-straight-conductor-v1-mesh-d0/`; it creates no field or
finite-element form, runs no Tesla solve, and only makes a separately reviewed
exact-observer successor eligible. The closed-circuit mesh run is
explicitly topology-only. Its hash-distinct pinned MFEM 4.9 reader/API successor
is accepted at 40/40 gates in
`runs/2026-07-16-closed-circuit-current-transfer-reader-v1/`; it creates only
the RT(1)/L2(1) spaces and no field, form, matrix, assembly, or solve. The
combined-bundle seam remains no-solve and blocked on accepted direct-3D
transfer and diode-self-field artifacts. The top-level
`diode_1d.dat` predates those contracts and remains an ignored exploratory output,
not a canonical fixture.

The user decision of 2026-07-16 requires an open-source-only development and
acceptance path. Commercial packages may be discussed as a capability
reference, but neither development nor acceptance may depend on access to
them.

## The five laws

### 1. Physics before pixels

Three.js is the renderer, never the physics engine. Display only values derived
from a declared model, solver, mesh, and post-processing operation. Do not
invent particles, smooth away physical magnitude, finite-difference screen
pixels, or imply that a symmetry extrusion is a solved 3D field.

Every displayed field must preserve its name, physical meaning, units, sign
convention, association (node, edge, face, or cell), basis/interpolation order,
and provenance through the complete solver-to-viewer path.

### 2. Integrate before reimplementing

Use established open-source numerical libraries for meshing, semiconductor
transport, sparse algebra, and compatible electromagnetics. Project-owned code
should specify models, adapt library APIs, validate outputs, define exchange
formats, and render results.

Do not create a new PDE discretisation, mesh generator, nonlinear solver,
sparse linear solver, or field-line integrator merely because wrapping a
library is awkward. A custom numerical core requires an explicit architecture
decision record that identifies a demonstrated integration gap, evaluates
maintained open-source alternatives, states validation oracles, and receives
user approval before implementation.

The current integration direction is:

- DEVSIM as the primary drift-diffusion device solver;
- Gmsh for reproducible geometry and meshing when an external mesh is needed;
- ChargeTransport.jl/VoronoiFVM.jl as an independent semiconductor reference,
  not a shared implementation path;
- MFEM for a later compatible magnetostatic solve;
- Charon as an optional additional oracle only if its build is reproducible;
- PETSc only when a future accepted integration needs scalable algebra that the
  owning solver does not already provide.

These are integration defaults, not unsupported superiority claims. Record the
accepted version, capability, license, failure semantics, numerical limits, and
replacement cost before making any one of them a release dependency.

### 3. Model, conventions, and provenance before computation

No benchmark result is canonical until a versioned specification freezes the
geometry, mesh policy, material parameters and sources, temperature, doping,
statistics, mobility, recombination, contacts, boundary conditions, bias,
solver settings, and validity envelope.

Use SI units inside project-owned computation and schemas. A solver adapter may
convert to a library's native units only at one explicit, tested boundary.
Record both sides of every conversion. Never infer units from magnitude.

Record load-bearing conventions before code depends on them, including:

- coordinate axes and contact orientation;
- positive charge and current directions;
- `q > 0`, `E = -grad(psi)`, and the conventional electron-current sign;
- doping sign and ionisation conventions;
- potential gauge and terminal-voltage definition;
- scalar/vector component order and mesh association;
- residual norms, denominators, tolerances, and numerical floors;
- symmetry operations and whether data was solved or derived.

Never silently mix material-model rungs, statistics, mobility laws,
recombination models, or parameter sources.

### 4. Convergence is necessary, not sufficient

"The solver returned" and "the residual decreased" are not passing tests.
Validate the independent physical quantity or invariant that the calculation
exists to preserve.

At minimum, the applicable gates include positivity, equilibrium mass action,
constant equilibrium Fermi level, bulk neutrality, current continuity,
terminal-current balance, analytic limiting cases, mesh refinement, tolerance
refinement, and agreement with an independent implementation.

Keep the production and independent-reference paths genuinely independent.
They may share the frozen benchmark specification and comparison grid; they
must not share discretisation code or silently translate one solver's result
into the other's oracle.

### 5. Fail loud and report honestly

Nonconvergence, non-finite fields, negative carrier concentrations,
inconsistent units, missing provenance, unsupported models, invalid mesh
associations, failed conservation gates, and out-of-envelope bias are errors,
not display warnings to suppress.

Never relax a tolerance, change a denominator, clip a field, discard a bad
cell, alter a golden artifact, or relabel a warning merely to make a gate pass.
Root-cause the discrepancy. If a result is retained for diagnosis, mark it
invalid and make it impossible for the normal viewer path to present it as a
successful solve.

Do not use marketing claims such as "COMSOL quality", "best in class",
"validated", or "production ready" without a named, dated evidence package
that supports the precise claim. Report concrete metrics and limitations.

## Domain traps that look plausible

- Electron density `n` is mobile conduction-band carrier concentration, not
  atom-scale charge density and not a count of animated dots.
- Net charge is not `-q*n`; it includes holes, ionised dopants, and every
  enabled trap or fixed-charge term.
- Conventional electron current points opposite to physical electron drift.
- A log colour transform is presentation metadata. Raw values and physical
  units remain available and unchanged.
- An extruded 1D solution must be labelled **symmetry extrusion** everywhere
  it can be mistaken for a 3D solve.
- A small nonlinear residual does not prove local conservation or mesh
  convergence.
- Pointwise electric-field peaks at abrupt interfaces or ideal contacts can be
  mesh-sensitive. Use declared integral norms and off-singularity probes.
- Gmsh element orientation, DEVSIM edge models, and viewer vertex buffers do
  not automatically share the same ordering or field association. Conversion
  is a tested contract.
- The baseline Einstein relation assumes nondegenerate statistics. Do not use
  it unchanged with a Fermi-Dirac model.
- A cropped diode with current entering and leaving terminals is not a closed
  magnetostatic source. No magnetic result is allowed until leads and a return
  path make the complete current divergence-free.
- Agreement with an analytic depletion or Shockley approximation is a sanity
  check inside that approximation's envelope, not an exact oracle for the
  coupled numerical model.

## Architecture boundaries

The intended data flow is one-way and explicit:

```text
versioned benchmark specification
        -> geometry / mesh recipe
        -> solver adapter and pinned external solver
        -> validation report
        -> immutable field bundle
        -> scientific viewer
```

Maintain these boundaries as the scaffold grows:

- **Benchmark specifications** contain physical intent and accepted numerical
  policy, with no UI state.
- **Adapters** translate specifications to library APIs and library output to
  project schemas. Keep conversions visible; do not hide model choices in
  convenience defaults.
- **Validation** consumes raw output and recomputes diagnostics where possible.
  A solver's `converged=true` flag is evidence, not the entire report.
- **Field bundles** are the only solver/viewer contract. The browser does not
  parse solver-native dumps.
- **The viewer** may derive labelled presentation geometry, slices, glyphs, and
  display transforms. It must not repair or reinterpret failed physics.
- **Independent references** live behind separate adapters and produce their
  own reports before comparison on a declared common sampling grid.
- **Magnetics** is a later one-way consumer of a validated, conservatively
  transferred, closed-circuit current field. It is not part of the initial
  diode smoke path.

A likely top-level layout is `benchmarks/`, `adapters/`, `schemas/`,
`validation/`, `viewer/`, `tests/`, `runs/`, and `docs/`. Treat this as a
boundary map, not permission to create empty directories. Add structure only
with the first real owner and update this file when the accepted layout
differs.

## Field-bundle and run discipline

The field-bundle schema is versioned. A bundle must contain, directly or by
content-addressed reference:

- benchmark and schema versions;
- geometry and mesh, region/boundary/contact identities, and element types;
- raw scalar/vector fields with units, component names, association, basis
  order, and value type;
- bias, temperature, enabled physical models, and material provenance;
- external library names and exact versions;
- solver options, convergence status, iteration history, residual definitions,
  conservation metrics, warnings, and validity envelope;
- input, mesh, and output hashes plus the producing command or API entry point;
- exact physical extrema and optional recommended display transforms.

Raw scientific values remain double precision. GPU-specific centring, scaling,
quantisation, or resampling is a derived viewer artifact with a tested error
bound; it never overwrites the raw bundle.

Every result cited in documentation or used as a regression oracle belongs in
a reproducible run bundle, for example `runs/<YYYY-MM-DD>-<slug>/`, containing
the frozen inputs, environment/solver manifest, command, captured logs, raw
outputs or their hashes, validation report, and a short README stating the
question and result. Pin random seeds and thread counts where relevant.

Do not write new generated solver outputs at repository root. Do not hand-edit
generated outputs. Curated fixtures must state which run they came from and why
their size and precision are sufficient. Review generated diffs; do not stage
entire run trees blindly.

## Validation and test discipline

Use the narrowest fast check while iterating, then the milestone-relevant gate.
New behaviour should follow red-green-refactor or port-and-verify: first observe
an invariant fail, then implement or integrate the change, then prove the test
can detect a deliberate perturbation when that is not obvious.

Prefer this evidence ladder, strongest first when practical:

1. exact or analytic construction under the same conventions;
2. independently recomputed conservation law or physical invariant;
3. independent open-source solver with matched inputs;
4. mesh and tolerance convergence study;
5. manufactured solution or property-based test;
6. solver-internal residual and status;
7. visual inspection or screenshot.

Required test layers as they become applicable:

- schema and unit-conversion contract tests;
- tiny adapter/API tests with explicit solver-version checks;
- equilibrium and biased-device physics invariants;
- nonconvergence and malformed-data rejection tests;
- mesh/tolerance refinement and terminal conservation tests;
- cross-solver comparison tests on frozen sampling points;
- viewer probes, units, transforms, component/sign selection, and
  symmetry-extrusion labelling;
- an end-to-end smoke test from frozen model input to browser-visible probe.

Keep screenshot comparisons secondary to numeric DOM/data assertions. Put
timeouts on solver processes and exploratory sweeps. Run resource-heavy or
cache-conflicting solver jobs serially unless their isolation has been proved.
Tests must not require network access after dependencies and declared fixtures
have been acquired.

When a gate fails, report the exact command, solver version, input hash,
observed metric, threshold, and relevant log path. Do not describe a numeric
difference as floating-point noise until it has been localised and tested under
higher precision, tighter tolerances, or an independent route.

## Dependency and source policy

Before adding or upgrading a numerical dependency, consult its current primary
documentation and release material. Record:

- exact version and reproducible installation route;
- upstream source and release date;
- license and redistribution/linking implications;
- supported dimensions, element types, platforms, scalar/index widths, and
  parallel model;
- relevant algorithms and project-owned assumptions around them;
- failure behaviour, determinism, maintenance state, and known limitations;
- why the dependency is used and how its adapter can be replaced.

Pin production and reference environments independently. Do not vendor an
upstream project merely for convenience, copy proprietary model decks, or
derive acceptance fixtures from commercial screenshots. Respect copyleft and
data licenses in both source distribution and deployed architecture.

Material constants and physical model formulae require primary-source
provenance with a precise local or stable citation. A web link alone is
acquisition metadata; the accepted benchmark must remain reproducible if a web
page changes.

## Working practice

1. Re-read this file after context compression and orient from repository
   files, not conversation memory.
2. Inspect the existing tree and, once Git exists, the working tree before
   editing. Preserve unrelated and user-generated work.
3. Work on the smallest coherent slice of the accepted milestone. Do not fold
   drive-by cleanup, dependency upgrades, or new physics into it.
4. Get feedback after each nontrivial seam: model-to-adapter,
   adapter-to-bundle, bundle-to-validator, and bundle-to-viewer.
5. Keep scientific source files cohesive and navigable. Split by ownership and
   contract, not an arbitrary line count.
6. Update schemas, benchmark specs, validation docs, and architecture decisions
   in the same change as the code they govern.
7. Use non-interactive commands and bounded runs. Never leave an unbounded
   nonlinear solve or parameter sweep occupying the session.
8. Do not add remote CI, deployment, telemetry, or network services unless the
   user asks. Local reproducibility is the initial acceptance source.
9. Commit or push only when the repository workflow and user authorization
   establish that responsibility. Never invent a remote or a required issue
   tracker.

## Canonical commands

Run from the repository root:

```sh
make bootstrap       # install exact Python/Node locks and Playwright Chromium
make generate        # regenerate the original single-state tracer fixture
make validate        # independently revalidate that tracer fixture
make dc-study        # regenerate the accepted local mesh/tolerance study
make dc-sweep-bundle # regenerate the accepted fine-mesh 11-state viewer input
make dc-sweep-validate # independently revalidate the sweep fixture
make direct3d-v2-d0-preflight # hash/version check; no equation or solve
make direct3d-v2-d0 # regenerate the four-arrangement geometry discriminator
make direct3d-v2-d0-validate # independently reimport and revalidate D0 evidence
make direct3d-v3-d0-preflight # reopen v2 and check new topology dependencies
make direct3d-v3-d0 # regenerate extrusion, Delaunay, and HXT no-solve evidence
make direct3d-v3-d0-validate # independently reopen and replay v3 evidence
make direct3d-v4-d0-preflight # check the BCC discriminator without solving
make direct3d-v4-d0-validate # independently reopen retained v4 evidence
make charge-transport-3d-v2-preflight # no-solve tensor/contact API check
make charge-transport-3d-v2-validate # reopen the retained rejected timeout
make charge-transport-3d-v3-validate # reopen adapter-contract evidence; no rerun
make direct3d-preflight # check the frozen direct-3D study without solving
make direct3d-screen # run only the bounded direct-3D discriminator
make direct3d-validate # independently reopen retained screen/full evidence
make direct3d-conditional-full # rerun screen, then full study only if permitted
make closed-circuit-mesh-audit # audit the retained topology-only mesh
make current-transfer-reader-v1-preflight # reopen current hashes; no form/solve
make current-transfer-reader-v1-validate # independently rerun the MFEM reader
make mfem-straight-v1-mesh-d0-preflight # check one coarse mesh-only contract
make mfem-straight-v1-mesh-d0-validate # reopen mesh topology and MFEM API evidence
make mfem-v6-preflight # check the active analytic MFEM contract without solving
make viewer          # local viewer at http://127.0.0.1:5173
make fast            # Python lint/tests plus client unit tests and build
make smoke           # bounded baseline only; not the full-release gate
```

`make fast` preserves the byte-exact
`src/physics_visualisations/devsim_3d_adapter.py` recorded by the retained
direct-3D v2/v3/v4 evidence. The target still lints that file and verifies its
frozen SHA-256 before excluding only that path from Ruff's formatting check.
It runs the Python tests marked as non-integration; `make test-python` remains
the complete Python suite, while `make test-python-integration` explicitly
runs tests that invoke a real external solver, mesh generator, or mesh
importer. `make smoke` includes that integration subset after its explicit
generator workflow.

`make help` lists the explicit manufactured, current-transfer, combined-bundle, and MFEM v6
generation/validation invocations and their required artifact arguments. The
rejected MFEM v3 reproducer is available only under targets containing
`v3-rejected`.

After `make bootstrap`, bounded baseline checks and fixture generation are
network-independent. Use targeted Python or client tests while iterating, then
`make smoke` for changes to its baseline seams. Heavy direct-3D, current-transfer,
MFEM, and combined-release gates remain separate and must be reported explicitly;
passing `make smoke` cannot imply they ran or passed.

## Stop conditions

Pause and ask the user rather than improvising when:

- the work would implement a numerical core instead of integrating an
  available maintained library;
- the benchmark leaves a load-bearing model, material source, unit, sign,
  boundary condition, bias envelope, or acceptance threshold undefined;
- a requested rendering would misrepresent derived, resampled, extruded, or
  nonconverged data;
- passing a gate appears to require weakening a tolerance or changing a golden
  result without a documented error-budget decision;
- dependency licensing or distribution constraints conflict with the intended
  product;
- two independent solvers disagree materially after convention, unit, mesh,
  and tolerance checks;
- a magnetic-field request lacks a physical closed current path;
- completing the task requires a commercial solver, unavailable credentials,
  or an external state change outside the user's request.

Attach a minimal reproduction, exact versions, observed metrics, and the
decision needed when escalating.

## Definition of done

A substantive change is done only when it is in accepted scope; preserves the
architecture boundaries; pins and records external integrations; has explicit
units, conventions, provenance, and failure semantics; passes the relevant
numeric and rendering invariants; records the producing command and artifacts;
updates governing docs and schemas; and reports both gates run and gates not
run.

A solver result additionally needs a structured validation report that cannot
mark invalid output successful. A viewer feature additionally needs a numeric
probe or data-contract test showing that the rendered value still means what
the field bundle says it means.
