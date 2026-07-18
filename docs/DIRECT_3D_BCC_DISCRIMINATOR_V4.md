# Direct-3D BCC discriminator v4

## Question

Can a supported, scalable Gmsh-owned embedded-site recipe reproduce the local
dual exactness of an ideal body-centred-cubic (BCC) Delaunay honeycomb while
also preserving the full-face device boundaries, junction, discrete row
invariants, and transverse symmetries required by the direct-3D gate?

This is a topology and solver-geometry discriminator. It creates no DEVSIM
equation and performs no semiconductor or other PDE solve.

## Two deliberately separate paths

The analytic path hand-enumerates a finite neighbourhood of the ideal BCC
tetragonal-disphenoid honeycomb. It is diagnostic-only and cannot emit, scale,
or supply connectivity to the production path. Its interior disphenoid and a
boundary orthoscheme are dual-exact. Central corner and body-centre stencils
each have 24 incident tetrahedra, 14 edges, exact transverse automorphisms,
balanced linear rows, and the expected quadratic row.

The production candidates give Gmsh the geometry, conformal junction and
boundary sites, cubic sites, and body-centre sites. Gmsh 4.15.2 alone owns the
tetrahedral connectivity, using either its three-dimensional Delaunay
algorithm (`1`) or HXT (`10`). Each mesh is generated twice in DEVSIM-native
centimetres and byte/topology determinism is checked before the existing v3
geometry and unsigned-circumcentric-dual audit is applied.

## Frozen result

Both production candidates are rejected before any PDE solve:

| Candidate | Tetrahedra | Dual / physical volume | Maximum x-row imbalance | Result |
| --- | ---: | ---: | ---: | --- |
| Embedded BCC + Delaunay | 683 | 1.100911458333344 | 0.1999999999999965 | rejected |
| Embedded BCC + HXT | 667 | 1.1184895833333428 | 0.1428571428571420 | rejected |

Both are deterministic, import into DEVSIM, preserve total physical volume,
pass the local Delaunay-clearance and element-quality gates, and fail the
frozen total-dual-volume, row-invariance, and volume-automorphism gates. Their
surface topology also fails the `y/z` exchange automorphism. No candidate is
eligible for the direct-3D screen.

This demonstrates a bounded integration gap: the ideal local construction is
viable, but the maintained Gmsh-owned embedded-site route does not select a
globally conformal dual-exact topology satisfying every accepted gate. The
result does not authorize handwritten production connectivity or a custom
mesher. Such a numerical core still requires the architecture decision and
user approval mandated by `AGENTS.md`.

## Provenance and commands

The benchmark pins Gmsh 4.15.2, DEVSIM 2.10.0, predecessor-v3 hashes, project
source/schema hashes, and the exact upstream DEVSIM source files defining its
unsigned tetrahedral edge-couple and node-volume geometry. The immutable run
is `runs/2026-07-16-pn-junction-3d-bcc-discriminator-v4/`.

```sh
make direct3d-v4-d0-preflight
make direct3d-v4-d0
make direct3d-v4-d0-validate
```
