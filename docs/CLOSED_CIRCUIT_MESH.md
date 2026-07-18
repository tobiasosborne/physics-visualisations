# Closed-circuit Gmsh mesh seam

Status: topology-compatible; no physics, 2026-07-16.

The frozen mesh specification is
`benchmarks/pn-junction-closed-circuit-mesh-v0.json`. It content-addresses the
closed-circuit transfer geometry and supports both its `nominal` and `large`
air boxes. The retained run at
`runs/2026-07-16-closed-circuit-mesh-seam/` uses only the nominal box.

## What was integrated

Gmsh 4.15.2's OpenCASCADE kernel fragments the twelve conductor volumes and
one selected air box in a single operation. Physical volume attributes are
frozen for the semiconductor, two contacts, straight leads, four elbows, two
risers, return, and air. Twelve separate physical surface attributes identify
the full-face conductor interfaces. Two more surface attributes identify every
conductor/air face and the six outer-air faces.

The generator is deterministic on the pinned environment: one thread, Delaunay
3D algorithm `1`, random seed `1`, random factor `1e-12`, first-order
tetrahedra, and point/boundary sizing of `0.5 um` near the conductor and `5 um`
in air. The raw nominal MSH file was regenerated twice byte-for-byte with
SHA-256
`a555aedb58c45e71d3b9b5b991ddf86eebd601c68fc51fbe6ac4dc65bcde17d2`.

The explicit downstream reader boundary is Gmsh MSH 2.2 ASCII, `SaveAll=0`,
first order. Geometry numbers enter Gmsh in metres and MFEM is required to
interpret those unchanged numbers as metres, so the project-to-native factor
is exactly `1`. Internal named interface triangles are retained for topology
audit. This increment does not run MFEM; therefore the result is
`topology-compatible`, not an MFEM import, current-transfer, or magnetic
artifact.

## Independent written-file audit

The audit reparses the MSH file rather than trusting the live Gmsh model. It
checks exact physical names/dimensions/tags, selected air bounds, element type,
strictly positive signed tetrahedron volume, analytic box volumes, and full
interface areas. It constructs every tetrahedron face, rejects any nonmanifold
face with more than two tetrahedron owners, and proves that:

- each named internal interface triangle is one shared face with exactly the
  two declared conductor-region owners;
- each conductor-exterior triangle has exactly one conductor and one air
  owner;
- each outer-air triangle has exactly one air owner;
- the named surface groups exactly cover every outer or material-attribute
  face, with no duplicate or unclassified face.

The nominal retained mesh has 4,462 nodes, 25,086 tetrahedra, and 3,144 named
surface triangles. The minimum signed six-volume is
`2.822150285285439e-20 m^3`. Each interface has fourteen triangles; the largest
relative reconstructed area error is `6.058451752097371e-16`. The same adapter's
large-domain control, exercised by tests but not retained as a run bundle, has
10,520 nodes and 59,598 tetrahedra.

OpenCASCADE reports `BOPAlgo_AlertNotSplittableEdge` while fragmenting boxes
whose edges already match exactly. The warning is preserved in the run. It is
not suppressed or treated as topology evidence; the explicit written-file
face-owner, volume, area, and orientation audits are decisive.

The manifest binds every load-bearing project-owned module used by this seam:
`current_transfer_mesh.py`, the shared MSH parser in `gmsh_mesh_3d.py`, the
closed-circuit contract validator in `current_transfer.py`, and `io.py`. Their
individual SHA-256 values accompany the mesh-specification, geometry-contract,
raw-MSH, canonical-topology, and lockfile hashes. Changing a shared parser or
validator can therefore no longer leave the retained run apparently tied only to
an unchanged top-level adapter.

## Claims and remaining gates

The manifest schema forces false values for semiconductor solve, current
transfer, H(div) field, magnetic solve, and diode magnetic-field claims. There
is no current-density array in the run.

This closes only the deterministic geometry/tag/shared-topology prerequisite.
Activation remains blocked by the missing accepted direct-3D semiconductor
artifact. After that exists, a separate MFEM reader probe and Raviart--Thomas
H(div) transfer solve must pass the frozen flux, divergence, compatibility,
linear-residual, and refinement gates. This topology mesh cannot satisfy or
stand in for any of them.

Reproduce and audit:

```sh
make closed-circuit-mesh
make closed-circuit-mesh-audit
```

The corresponding explicit adapter commands are:

```sh
uv run --group geometry --frozen python -m physics_visualisations.current_transfer_mesh build --spec benchmarks/pn-junction-closed-circuit-mesh-v0.json --output-dir runs/2026-07-16-closed-circuit-mesh-seam --domain nominal
uv run --group geometry --frozen python -m physics_visualisations.current_transfer_mesh audit --spec benchmarks/pn-junction-closed-circuit-mesh-v0.json --mesh runs/2026-07-16-closed-circuit-mesh-seam/closed-circuit-nominal.msh --domain nominal
uv run --group geometry --frozen pytest -q tests/test_current_transfer_mesh.py
```
