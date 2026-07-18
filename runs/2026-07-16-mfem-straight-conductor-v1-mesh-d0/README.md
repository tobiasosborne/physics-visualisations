# Straight-conductor v1 conformal mesh/API D0

Question: can Gmsh 4.15.2 produce one deliberately coarse conformal MSH 2.2
mesh with all eight interior observation surfaces, and can pinned MFEM 4.9
apply its periodic mesh APIs while retaining only the four transverse outer
boundaries?

Result: **accepted at the mesh/API-only claim level**. All 89 gates
passed. The mesh contains 17506 nodes and
99637 positive tetrahedra. The matched z-face inventory
contains 1145 node pairs. Every selected
observation face has two same-attribute volume owners and none is exported as
an MFEM boundary element. After `CreatePeriodicVertexMapping`, `MakePeriodic`,
and `RemoveInternalBoundaries`, MFEM reports only boundary attribute 1.

The Gmsh `$Periodic` section is retained in `mesh.gmsh-periodic.msh` as native
provenance. `mesh.msh` differs only by removal of that metadata section so the
MFEM API probe exercises periodic identification itself rather than having the
Gmsh reader identify vertices during load.

No field, finite-element form, Tesla object, or solve was created. This result
only makes an exact-observer successor eligible for separate design and review.
It does not execute or validate the frozen inexact straight-conductor v1
observer.

Producing command:

```sh
uv run --group geometry --frozen python -m physics_visualisations.mfem_straight_conductor_mesh_d0 generate --benchmark benchmarks/mfem-straight-conductor-v1-mesh-d0.json --output-dir runs/2026-07-16-mfem-straight-conductor-v1-mesh-d0
```
