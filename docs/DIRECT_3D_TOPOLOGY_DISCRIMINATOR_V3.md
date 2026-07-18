# Direct-3D v3 topology discriminator

## Decision

None of the three small Gmsh-owned topology families is eligible for a
semiconductor screen. The reflection-symmetric cross-section extrusion and
native 3D Delaunay candidate are rejected after DEVSIM geometry import. The
native HXT candidate is rejected before import because it contains a
near-degenerate junction tetrahedron. No equation was created and no PDE solve
was run.

This result is hash-distinct from v2. Loading or validating v3 first reopens the
complete v2 report and checksum inventory; v1 and v2 remain immutable evidence.

## Why signed Delaunay theory is insufficient

The source diagnosis is bound to the official DEVSIM `v2.10.0rc1` tag at
commit `58a9a87083db00c6cadc0b4011c801db2cec5844`:

- `src/GeomModels/TetrahedronEdgeCouple.cc`, SHA-256
  `36cdaec6f8de5ff99a7b9ba1186ebc22b547bad9106f54d5fecc0ecd8fd4e4f0`;
- `src/GeomModels/TetrahedronNodeVolume.cc`, SHA-256
  `c7981105a7fa2b24fa2a3062a5289b81c8eea464f1f8a3f9dc37a5a76d2f4ae6`.

DEVSIM forms each tetrahedral edge couple from the sum of magnitudes of two
circumcentric cross products, then forms node-volume contributions as
`EdgeLength * ElementEdgeCouple / 6`. The local contributions are unsigned.
Consequently, signed cancellation across a Delaunay face cannot repair a
folded dual. A usable mesh must make this unsigned local construction
dual-exact, for example through well-centred tetrahedra or a demonstrated
equivalent geometry.

The project replay deliberately uses the same magnitude construction. It does
not substitute signed project-owned couples.

## Candidates

### Reflection-symmetric y-z extrusion

Gmsh owns an eight-triangle y-z fan made from the four corners, four edge
midpoints, and centre of the square cross-section. That surface triangulation
has exact y reflection, z reflection, 180-degree yz rotation, and y/z exchange
automorphisms. Gmsh then extrudes it through two layers on either side of the
junction and emits the tetrahedral connectivity.

The resulting 45-node, 96-tetrahedron mesh is deterministic byte-for-byte and
has correct physical ownership and coverage. However, Gmsh's triangular-prism
split destroys every required 3D reflection/rotation automorphism; y/z
exchange preserves only half the tetrahedra. Eighteen circumcentres are outside
and 78 lie on a boundary. The total dual is `1.1875` times physical volume.

### Native 3D Delaunay

Gmsh's native 3D Delaunay algorithm owns the connectivity of a coarse
two-volume OCC box. Geometry is supplied to Gmsh at the explicit external
centimetre boundary to avoid micron-scale OCC tolerance ambiguity, then a
separately verified Gmsh affine conversion produces the SI audit mesh. The
native centimetre mesh is passed unchanged to DEVSIM.

The 40-node, 91-tetrahedron result is deterministic byte-for-byte and preserves
the surface automorphisms, ownership, coverage, and local Delaunay condition.
It does not preserve any complete 3D reflection/rotation automorphism. Ten
circumcentres are outside, 57 are on a boundary, and 24 are strictly inside.
The total dual is `1.2083333333333335` times physical volume.

### Native 3D HXT

The same bounded geometry is passed to Gmsh HXT. Its repeated output is
deterministic, but the minimum absolute six-volume normalized by the cube of
the tetrahedron's longest edge is about `2.21e-16`, below the frozen `1e-12`
floor. The candidate is rejected at mesh preflight. DEVSIM is not asked to
import it, and all dual, row, Delaunay, volume-automorphism, and quality gates
are recorded as not evaluated.

## Numeric result

| Candidate | Dual / physical | x-flux imbalance | normalized coefficient deviation | quadratic-row spread | 3D automorphisms `(y,z,180,yz)` | Result |
| --- | ---: | ---: | ---: | ---: | --- | --- |
| symmetric y-z extrusion | 1.1875 | 0.307692307692308 | 0.522457475004665 | 3.46684055909408 | `(0,0,0,0.5)` | rejected |
| native 3D Delaunay | 1.208333333333334 | 0.488372093023256 | 0.344427244582043 | 3.00717024203225 | `(0,0,0,0.78021978021978)` | rejected |
| native 3D HXT | not evaluated | not evaluated | not evaluated | not evaluated | not evaluated | rejected before import |

The imported and replayed quantities agree. Maximum absolute differences
normalized by each candidate's global measure scale are below `2e-15` for
`EdgeCouple`, `EdgeNodeVolume`, and `NodeVolume`, against the frozen `1e-10`
limit.

Pointwise relative errors are also retained diagnostically. They can be
order-one for theoretically zero, cospherical edge couples around `1e-27 m²`
after SI-to-centimetre rounding. Gating uses the declared global scale so these
numerical zeros cannot hide association errors or dominate a relative
denominator. The physical NodeVolume and total-dual failures remain many
orders of magnitude larger.

## Gates and short-circuit policy

Every importable candidate must pass:

- repeat topology identity and physical-volume reconstruction;
- positive orientation and normalized tetrahedral volume;
- exact surface and volume automorphisms;
- association-correct replay of `EdgeCouple`, `EdgeNodeVolume`, and
  `NodeVolume`;
- total dual volume, finite/nonnegative couples, ownership, and coverage;
- x-flux, normalized-coefficient, and quadratic-row invariance;
- local Delaunay and bounded aspect/mean-ratio quality.

The well-centred inventory remains diagnostic rather than a universal theorem,
but the unsigned DEVSIM construction means a locally folded candidate still
has to demonstrate an equivalent exact dual. A failed hard mesh preflight
prevents DEVSIM import and marks downstream gates not evaluated instead of
inventing values.

## Commands

```sh
make direct3d-v3-d0-preflight
make direct3d-v3-d0
make direct3d-v3-d0-validate
```

Generation refuses to overwrite a non-empty directory. Validation is
read-only: it reopens the v2 checksum tree, validates v3 schemas and project
source hashes, independently replays every importable candidate, and verifies
the v3 checksum inventory.

## Next bounded candidate

A body-centred-cubic or tetragonal-disphenoid Delaunay honeycomb is a plausible
analytic discriminator, not an accepted solution. The next step is to
enumerate one tiny cell and test circumcentric barycentric coordinates, dual
sum, x-row balance, and automorphisms. Any scalable successor must still be a
Gmsh-owned recipe, such as Gmsh Delaunay/HXT over embedded BCC sites. Do not
ship handwritten tetrahedral connectivity. If a maintained mesher cannot emit
the required conformal, well-centred boundary closure, record the integration
gap and stop for architecture review.
