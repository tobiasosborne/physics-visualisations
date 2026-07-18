# Straight-conductor v1 conformal mesh/API D0

Status: one coarse Gmsh 4.15.2 conformal mesh and the pinned MFEM 4.9
mesh-topology API path are accepted at a strictly mesh-only claim level,
2026-07-16. No electromagnetic field, finite-element form, Tesla object, or
solve is part of this result.

## Question and boundary

The frozen straight-conductor v1 observer cannot become useful until a mesh
actually preserves its conformal face observations. This discriminator asks
only whether the integration seam can:

1. assign every tetrahedron exactly one material attribute: air `1`, inner
   conductor `2`, or return conductor `3`;
2. imprint four z-normal disks and four `y=0` rectangles as conformal interior
   faces, without exporting any of them as boundary elements;
3. make the z-min and z-max node sets exact translations of one another; and
4. load that Gmsh MSH 2.2 mesh in MFEM 4.9, apply
   `CreatePeriodicVertexMapping`, `MakePeriodic`, and
   `RemoveInternalBoundaries`, and retain only the four transverse outer
   boundaries.

It does not run the frozen, inexact
`magnetics/straight_conductor_v1_observer.cpp`. That source, its Dockerfile,
and its checksummed build record are reopened byte-for-byte and otherwise left
untouched. It also does not implement the separately required exact observer
successor described by the annular-loop exact replay evidence.

## Frozen coarse configuration

`benchmarks/mfem-straight-conductor-v1-mesh-d0.json` contains exactly one
configuration: outer half-width `0.6 m`, source size `0.04 m`, air size
`0.08 m`, and observation size `0.02 m`. `Mesh.MinimumCirclePoints=48` is a
frozen geometry-discretisation input so the smallest circular observation has
enough polygonal fidelity to meet the existing `0.5%` disk-area gate. It is
not a changed acceptance tolerance. The inherited gates remain `0.5%` for
disk area, `1e-12` for rectangle area and orientation defect, and require
exact face ownership and non-boundary status.

Gmsh uses OpenCASCADE Boolean fragments for the nested radial volumes and all
eight observation tools. Only the material volumes and true outer surfaces are
physical groups. Observation faces are recovered independently from the
tetrahedral face inventory; giving them a physical surface group would make
MSH 2.2 export them as MFEM boundary elements and is forbidden.

Gmsh's native periodic meshing constraint is required to copy the z-min mesh
onto z-max. Native MSH 2.2 then records a `$Periodic` metadata section, which
MFEM's Gmsh reader consumes during load. The run therefore retains two files:

- `mesh.gmsh-periodic.msh`, the unmodified native Gmsh artifact; and
- `mesh.msh`, produced by removing only that one metadata section after the
  endpoint coordinate correspondence has been audited.

Nodes and elements are byte-identical between the two representations. The
second representation deliberately leaves the matched endpoint vertices
distinct at load time, making the required MFEM periodic APIs observable
instead of turning them into a no-op. Independent validation repeats this
single transformation and requires exact byte equality.

## Read-only MFEM probe

The separately pinned C++ source is
`magnetics/straight_conductor_v1_mesh_api_probe.cpp`. Its image contains only a
mesh loader and topology queries. It reports raw region/boundary attributes,
reopens the eight face-owner sets, constructs the periodic vertex mapping,
calls `Mesh::MakePeriodic`, removes internal boundary elements, and reports the
remaining boundary semantics. Source checks reject finite-element-space,
GridFunction, linear/bilinear-form, or Tesla tokens. Runtime output also binds
`field=false`, `finite_element_form=false`, and `solve=false`.

The image is built from the already pinned MFEM 4.9 base with network disabled
and BuildKit provenance attestations disabled, then checked by image ID,
labels, and executable SHA-256. The APIs follow the
[MFEM periodic-boundary guidance](https://mfem.org/howto/periodic-boundaries/).
Gmsh periodic surface matching and MSH 2.2 behavior follow the
[Gmsh 4.15.2 reference manual](https://gmsh.info/doc/texinfo/gmsh.html).

## Commands

From the repository root:

```sh
make mfem-straight-v1-mesh-d0-preflight
make mfem-straight-v1-mesh-d0-image
make mfem-straight-v1-mesh-d0
make mfem-straight-v1-mesh-d0-validate
```

Preflight performs no image build, mesh generation, field operation, or solve.
Generation is intentionally fail-closed and admits one configuration only.
Validation reopens the exact inventory and hashes, repeats the raw-to-MFEM
metadata transformation, independently reconstructs all tetrahedron faces,
and reruns the pinned MFEM probe read-only.

The immutable accepted evidence is in
`runs/2026-07-16-mfem-straight-conductor-v1-mesh-d0/`. Passing it changes only
the successor policy to `eligible_for_exact_observer_successor=true`.
`tesla_execution_permitted` remains false.
