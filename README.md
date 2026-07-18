# Physics visualisations

An integration-led, open-source semiconductor simulation and scientific
visualisation project. The accepted local path solves an idealised 1D silicon
p-n junction with DEVSIM, accepts the bounded full-face 2D symmetry case on a
refined Gmsh mesh, and renders eleven accepted 1D DC states as an explicitly
labelled 3D symmetry extrusion in Three.js.

This is a numerical integration benchmark, not a fabrication-specific silicon
model. The 1D path has an accepted independent-solver comparison, but the
direct-3D semiconductor, conservative closed-circuit current transfer, MFEM
self-field, and combined release bundle remain gated work.

## Prerequisites

- Python 3.12
- [`uv`](https://docs.astral.sh/uv/)
- Node.js 24 and npm 11
- a Linux x86-64 environment supported by the pinned DEVSIM wheel

## Canonical local workflow

```sh
make bootstrap       # install pinned Python/Node deps and Playwright Chromium
make generate        # regenerate the original single-state tracer fixture
make validate        # independently revalidate that tracer fixture
make dc-study        # regenerate the accepted mesh/tolerance DC evidence
make dc-sweep-bundle # validate that study, then regenerate the 11-state fixture
make dc-sweep-validate # independently revalidate the viewer's sweep fixture
make symmetry-2d-v2  # fresh fine-mesh 11-state 2D acceptance solve
make symmetry-2d-v2-validate # independently revalidate the accepted 2D bundle
make mesh-3d         # regenerate the tetrahedral Gmsh/DEVSIM import seam
make mesh-3d-audit   # audit its groups, counts, and tetrahedron orientation
make manufactured-v2-preflight # no-solve schema/assembly checks
make manufactured-v2-run # bounded manufactured-operator refinement study
make manufactured-v2-validate # independently reopen either terminal outcome
make closed-circuit-mesh-audit # audit the retained no-physics conductor mesh
make viewer          # local viewer at http://127.0.0.1:5173
make fast            # lint + Python/client unit tests + client build
make smoke           # bounded baseline regeneration/checks; not a release gate
```

After `make bootstrap`, the bounded baseline checks and fixture generation are
network-independent. No commercial solver, server, or remote CI is required;
the pinned MFEM container image is a separate prerequisite for MFEM commands.

The heavier, fail-closed stages are deliberately separate from `make smoke`:

```sh
make direct3d-v2-d0-preflight
make direct3d-v2-d0             # geometry-only; no equation or PDE solve
make direct3d-v2-d0-validate

make direct3d-v3-d0-preflight
make direct3d-v3-d0             # new Gmsh topology families; no PDE solve
make direct3d-v3-d0-validate

make direct3d-v4-d0-preflight
make direct3d-v4-d0             # Gmsh-owned BCC candidates; no PDE solve
make direct3d-v4-d0-validate

make charge-transport-3d-v2-preflight # library mesh/contact/version checks only
make charge-transport-3d-v2-validate  # reopen retained rejected timeout evidence
make charge-transport-3d-v3-validate  # reopen retained adapter-contract failure

make direct3d-preflight
make direct3d-screen
make direct3d-validate
make direct3d-conditional-full # reruns the screen; full sweep only if it passes

make closed-circuit-mesh       # regenerate the nominal topology-only mesh
make closed-circuit-mesh-audit

make mfem-image
make mfem-v6-preflight
make mfem-v6-generate          # returns nonzero if the analytic gates fail
make mfem-v6-validate
```

The v2 D0 geometry discriminator reopens hash-bound v1 evidence and rejects all
four distinct Gmsh transfinite surface arrangements before a PDE solve. The v3
successor rejects a reflection-symmetric extrusion and native 3D Delaunay, and
rejects native HXT before DEVSIM import because of a near-degenerate
tetrahedron. V4 proves the ideal BCC lattice is locally viable but rejects both
maintained Gmsh-owned embedded-BCC Delaunay and HXT production candidates on
the frozen dual, row, and symmetry gates. See
`docs/DIRECT_3D_GEOMETRY_DISCRIMINATOR.md`,
`docs/DIRECT_3D_TOPOLOGY_DISCRIMINATOR_V3.md`, and
`docs/DIRECT_3D_BCC_DISCRIMINATOR_V4.md`. The direct-3D screen commands
still refer to the hash-distinct v1 execution-policy successor. The v0 run
remains rejected `1800 s` timeout evidence and can be reopened with
`make direct3d-v0-rejected-validate`. See
`docs/DIRECT_3D_EXECUTION_POLICY.md`; none of v1, v2 D0, or v3 D0 is part of
`make smoke`.

ADR 0001 selects ChargeTransport/VoronoiFVM as the next direct-3D candidate
without changing DEVSIM's accepted 1D/2D oracle role or authorizing custom
numerics. Its no-solve tensor/contact preflight passed for 17-, 34-, and
68-node 1D/2D/3D grids. The v0 Double64 and v1/v2 Float64 tracer processes all
hit the frozen 180-second cap; v2 timed out in the first 1D equilibrium
assembly, so every scientific gate remains not-evaluated and no 3D result is
renderable. See
`docs/adr/0001-direct-3d-semiconductor-solver-candidate.md` and
`runs/2026-07-16-charge-transport-3d-tracer-v2-rejected-timeout/`.

The final 3D-first v3 screen exited before equilibrium because the project
adapter assigned sidewalls boundary region 0 and the pinned contact loop used
that value as a one-based array index. It is retained as
`adapter-contract-invalid-before-equilibrium`, not a ChargeTransport/VoronoiFVM
no-go; every physics gate is not evaluated. Pinned source review supports a
positive-region `InterfaceNone` sidewall mapping as a hash-distinct proposal
only. No corrected PDE run has been made. See
`docs/CHARGE_TRANSPORT_DIRECT3D_ADAPTER_REVIEW.md` and
`runs/2026-07-16-charge-transport-3d-equilibrium-v3-screen/`.

Current-transfer and combined-bundle admission require explicit, hash-bound
artifacts; there is no fallback to a lower-dimensional or synthetic source:

```sh
make current-transfer-admit \
  DIRECT_3D_INDEX=/path/inside/an/artifact-root/index.json \
  DIRECT_3D_INDEX_SHA256=<64-hex-sha256> \
  DIRECT_3D_STATE=forward-0p1V

make current-transfer-validate \
  CURRENT_TRANSFER_REPORT=/path/to/current-transfer-report.json \
  DIRECT_3D_INDEX=/path/inside/an/artifact-root/index.json \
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

The composition command only packages already accepted, hash-linked references;
it runs no solver and cannot emit an index while the production upstream chain is
absent. See `docs/COMBINED_FIELD_BUNDLE.md` for its atomic-publication contract.

Run `make help` for the compact command inventory. The old v3 MFEM reproducer
is retained only as `mfem-v3-rejected-generate` and
`mfem-v3-rejected-validate`; it cannot be mistaken for the active v6 path.

## Data flow

```text
pn-junction-1d-v0 benchmark
        -> pinned DEVSIM 2.10 adapter
        -> accepted three-mesh/two-tolerance DC study (-0.5 V ... +0.5 V)
        -> exact fine-mesh 11-state reproduction
        -> raw sweep field bundle
        -> independent project validator + accepted-study reproduction gates
        -> immutable sweep field bundle
        -> Three.js state selector, profiles, terminal-current plot, and
           explicitly labelled symmetry extrusion
```

The original accepted tracer remains under
`runs/2026-07-16-pn-junction-tracer/`. The viewer now consumes the byte-identical
copy of `runs/2026-07-16-pn-junction-dc-sweep-v0/field-bundle.json` at
`viewer/public/data/pn-junction-1d-dc-sweep-v0.field-bundle.json`. Its eleven
states are solved values, not interpolation between biases; the diagnostic
-1.0 V, +0.6 V, and +0.7 V study points are intentionally absent. The old
top-level `diode_1d.dat` is preserved and ignored as a pre-contract exploratory
output. It is not an oracle.

Read [AGENTS.md](AGENTS.md), [the conventions](docs/CONVENTIONS.md), and
[the physics scope](docs/PN_JUNCTION_SCOPE.md) before changing model or
validation behaviour.

The local DC evidence, accepted envelope, rejected predecessors, sweep
reproduction contract, and accepted independent ChargeTransport/VoronoiFVM
comparison are documented in
[the DC verification record](docs/DC_VERIFICATION.md). The independent
reference bundle is `runs/2026-07-16-charge-transport-v2-accepted/`.

The bounded 2D evidence chain is documented in
[`docs/TWO_DIMENSIONAL_VERIFICATION.md`](docs/TWO_DIMENSIONAL_VERIFICATION.md).
The v0 selector contract and v1 single-mesh tracer remain rejected; the
three-level study remains characterization-only. V2 passed 327/327 gates after
rechecking those 132 study gates and a fresh extended-precision fine-mesh
solve. Its approximately 1.6 GB raw-plus-accepted evidence is not copied into
the current browser fixture.

The bounded 3D topology tracer at
`runs/2026-07-16-pn-junction-3d-mesh-seam/` contains a conformal two-volume
tetrahedral Gmsh mesh and proof that DEVSIM imports its region and contacts.
It deliberately performs no semiconductor solve and is not 3D validation.

The manufactured Poisson/continuity integration, its immutable rejected v0/v1
evidence, and the accepted hash-distinct v2 contact-orientation/refinement run
are documented in
[`docs/MANUFACTURED_VERIFICATION.md`](docs/MANUFACTURED_VERIFICATION.md). V2
retains every scientific threshold, passes 54/54 gates, and records DEVSIM
contact-API current separately from the opposite region-outward boundary
convention. This is artificial-source operator evidence, not release-level
validation of the physical diode or direct 3D path.

The gated route from this tracer to the full trustworthy release is maintained
in [the full-objective implementation plan](docs/FULL_OBJECTIVE_PLAN.md). The
fail-closed, no-solve release composition contract is documented in
[the combined field-bundle record](docs/COMBINED_FIELD_BUNDLE.md); it cannot
produce a diode magnetic bundle until accepted direct-3D, current-transfer,
and MFEM self-field artifacts exist.
