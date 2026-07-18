# Finite-contact 3D execution contract

Status: topology/import seam and fail-closed production runner implemented;
first production mesh and semiconductor solve remain blocked, 2026-07-16.

`benchmarks/pn-junction-3d-partial-contact-study-v0.json` defines the first
genuinely three-dimensional contact-boundary case. It is downstream of, and
cannot replace, the direct full-face symmetry study. The canonical preflight
currently exits nonzero because the accepted full-face v1 report, field-bundle
index, fine raw result, and complete run inventory do not yet exist with exact
hashes frozen into this benchmark. The runner never admits mutable path-only
evidence.

## Geometry and boundary ownership

The silicon block remains `4 um x 1 um x 1 um`, with the abrupt conformal
junction at `x=2 um`. The anode and cathode are identical centred square
patches on `x-min` and `x-max`:

- `y = [0.25, 0.75] um`;
- `z = [0.25, 0.75] um`;
- area `0.25 um^2`, exactly 25% of each terminal face;
- outward normals `-x` at the anode and `+x` at the cathode.

The remainder of each terminal face is explicitly insulating, as are all four
transverse sidewalls. The contact footprint is not a display mask: its four
edges are shared Gmsh curves in the volume topology. The equal centred patches
retain reflection symmetry about `y=0.5 um` and `z=0.5 um`, but destroy the
one-dimensional transport symmetry of the full-face case.

The partial case has named `Bulk`, `Anode`, `Cathode`,
`AnodeTerminalInsulator`, `CathodeTerminalInsulator`, `Junction`, and
`Sidewalls` groups. A paired full-face control uses the identical nodes and
tetrahedra while assigning each complete terminal face to its ideal-ohmic
contact. The topology audit requires the two modes to have the same
volume-topology hash. This isolates the boundary-condition change from a mesh
change.

## Why the mesh construction differs from the symmetry seam

The geometry uses Gmsh 4.15.2's built-in `geo` kernel as an explicit
multiblock topology. It shares points, curves, surfaces, and volumes directly.
This avoids tolerance-dependent OpenCASCADE Boolean fragmentation of several
touching sub-micrometre boxes.

The MSH compatibility boundary is unchanged: ASCII MSH 2.2, linear
tetrahedra, single-threaded generation, and named physical groups for DEVSIM
2.10. The transfinite surface arrangement is frozen to `Left`. The deliberate
`AlternateRight` mutation produces lower-dimensional surface triangles that
do not match the tetrahedral boundary facets and is rejected by the ownership
audit. Every named exterior triangle must have one tetrahedron owner, every
junction triangle must have two, no facet may have more than two, and the
named exterior groups must cover the complete boundary exactly once.

Three production refinement policies are frozen before physics results. Their
node/tetrahedron counts are 21,789/102,912, 90,753/463,104, and
310,097/1,646,592. They are specifications, not retained meshes and not proof
that DEVSIM can solve the largest level within the available resource
envelope. The only implemented generator command is a 729-node, 3,072-tet
topology probe that is explicitly non-solve-admissible. The production runner
contains the generation path, but it is downstream of accepted-source
admission and has not been invoked.

## Conservative current and edge observables

The acceptance current is the sum of DEVSIM's electron and hole contact
equation currents from `get_contact_current`. Contact currents use DEVSIM's
outward convention, so a conserved biased state satisfies
`I_anode + I_cathode = 0`. Mean contact current density is the conservative
current divided by the exact `2.5e-13 m^2` patch area.

`element_from_edge_model` vector samples may support declared interior field
diagnostics, but they are not a conservative face-flux representation and may
not replace the contact-equation current. Four interior line cuts at
`x=0.25 um` and `x=3.75 um` cross the contact edges in `y` and `z`. They report
potential, carriers, electric field, carrier currents, and total current with
their native node or element-edge association on the same 257-point physical
line grid at every mesh level. Refinement changes use the declared norm of the
finer-minus-coarser field divided by the larger field norm or a unit-specific
frozen floor; the formulas and floors live in the benchmark rather than in a
future adapter default. Exact values on the ideal
contact-to-insulator edge are report-only because the mixed-boundary edge may
be singular.

Every partial-minus-control metric is reported with sign and units. There is
no minimum required edge effect and no expected-sign gate. Acceptance instead
requires convergence of the declared observables and the conservative
terminal current. The thresholds are inherited from the already documented
project budgets rather than fitted to this future result:

- terminal balance at most `1e-6` relative for nonzero current;
- equilibrium mean contact-current density at most `1e-10 A/m^2`;
- successive-mesh current and edge-observable changes at most `0.5%`;
- tight-tolerance changes at most `0.05%`;
- paired full-face agreement within `1 mV`, `0.02 decades`, and `1%` terminal
  current against the accepted symmetry evidence.

Nonconvergence, non-finite fields, non-positive carriers, failed conservation,
failed paired-control agreement, and nonconvergent refinement are hard stops.

## Exact production execution

The runner creates a fresh run directory only; it refuses to mix with or
overwrite an existing attempt. It reopens the complete accepted full-face v1
inventory, checks the four benchmark-frozen artifact hashes, checks the
report/index/raw mutual linkage, and runs the exact v1 validator immediately
before any production mesh or DEVSIM worker. The four currently all-zero
hashes are an explicit unfrozen sentinel, not wildcards.

The serial lane order is load-bearing:

1. partial and topology-matched control at coarse baseline tolerance;
2. partial and control at medium baseline tolerance;
3. partial and control at fine baseline tolerance;
4. partial and control at fine tight tolerance;
5. partial and control at fine baseline tolerance for all eleven states.

Each partial/control pair must pass its local solver, positive-carrier,
conservative terminal-current, total-current component-identity, and accepted
full-face control gates before the next level may launch. Medium and fine also
must pass the declared successive-refinement gates. Both tight lanes and the
complete screen must pass before either eleven-state worker launches.

The frozen worker timeout classes are 7,200 s coarse, 14,400 s medium,
43,200 s fine screen/tight, and 86,400 s fine full. Resident process-tree caps
are 12 GiB, 20 GiB, and 27 GiB respectively, with 2 GiB of available-memory
reserve required before launch. A Linux `/proc` process-tree sampler enforces
the cap once per second. On a cap or timeout breach, the new process group is
terminated, then killed after a frozen ten-second grace period. OpenMP and
common BLAS thread variables are pinned to one.

Every exact config and argv, config/command/log/output hash, timeout class,
memory cap, measured peak process-tree resident set, return code, and signal is
retained. Later lanes are still represented as exact skipped process evidence.
Any admission, mesh, process, or scientific failure produces a sorted complete
`SHA256SUMS`, a rejected execution report, and no `result-index.json`. Only a
fully accepted eleven-state paired result may create that index, and the index
explicitly remains non-viewer-admissible.

The raw result contract stores the current that acceptance actually uses:
separate DEVSIM electron and hole continuity-equation contact integrals in A,
their sum, exact contact area, and derived mean A/m2. Four 257-point physical
line profiles keep node scalars as containing-tetrahedron linear values and
retain vector reconstructions as all six DEVSIM local element-edge samples.
Those vectors are checked for `J = Jn + Jp` but are never integrated or
relabeled as conservative face flux.

## Bounded commands

The no-mesh preflight is expected to report `solve_admission: blocked` until
the four exact upstream hashes are frozen:

```sh
uv run --group geometry --frozen python -m \
  physics_visualisations.partial_contact_3d preflight \
  --study benchmarks/pn-junction-3d-partial-contact-study-v0.json
```

The only standalone generation surface is the small topology probe. It creates
no DEVSIM equation and performs no solve; production mesh generation is
available only inside the admitted staged runner:

```sh
uv run --group geometry --frozen python -m \
  physics_visualisations.partial_contact_3d topology-probe \
  --study benchmarks/pn-junction-3d-partial-contact-study-v0.json \
  --boundary-mode partial-contact \
  --output /tmp/pn-junction-3d-partial-contact-topology.msh

uv run --group geometry --frozen python -m \
  physics_visualisations.partial_contact_3d audit-topology-probe \
  --study benchmarks/pn-junction-3d-partial-contact-study-v0.json \
  --boundary-mode partial-contact \
  --mesh /tmp/pn-junction-3d-partial-contact-topology.msh
```

After upstream acceptance and benchmark re-freezing, the production and
independent-validation commands are:

```sh
uv run --group geometry --frozen python -m \
  physics_visualisations.partial_contact_3d run \
  --study benchmarks/pn-junction-3d-partial-contact-study-v0.json \
  --output-dir runs/2026-07-16-pn-junction-3d-partial-contact-study-v0

uv run --group geometry --frozen python -m \
  physics_visualisations.partial_contact_3d validate \
  --study benchmarks/pn-junction-3d-partial-contact-study-v0.json \
  --output-dir runs/2026-07-16-pn-junction-3d-partial-contact-study-v0
```

`solve-config` is an internal exact worker command. Running it manually does
not bypass admission: it rechecks the frozen source and exact config/mesh
identity before creating a DEVSIM device.

## What remains before the first semiconductor solve

1. Finish and independently revalidate the exact full-face v1 screen and
   eleven-state fine bundle at the required accepted claim level.
2. Freeze the byte SHA-256 values of its validation report, field-bundle
   index, `raw/primary-fine-full.json`, and `SHA256SUMS` in the partial-contact
   benchmark together. Until then the all-zero sentinel deliberately blocks.
3. Run preflight again in an otherwise quiet host. The exact v1 validator must
   return zero; Gmsh 4.15.2 and extended-precision DEVSIM 2.10.0 must remain
   available.
4. Execute a fresh coarse pair. This is the first unresolved contact-equation,
   wall-time, memory, containing-tetrahedron sampling, and conservative-current
   integration evidence. A failed coarse gate is retained and forbids medium.
5. Proceed through medium, fine, tight, and full only when the runner's frozen
   stage gates permit them. No threshold or resource policy may be changed from
   observations merely to pass.

The largest unresolved integration risk is not whether DEVSIM can name a
partial surface contact—the import probe proves that. It is whether the full
contact-equation model, nonlinear solve, and association-correct exported
diagnostics stay conservative, convergent, and within the frozen resource
envelope on all three conformal partial-contact levels. The production runner
now makes that first experiment reproducible; it does not supply its result.
