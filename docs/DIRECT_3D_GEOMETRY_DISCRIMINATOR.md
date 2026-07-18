# Direct-3D v2 D0 geometry discriminator

## Decision

None of Gmsh's four distinct transfinite surface arrangements is admissible
for a DEVSIM full-face x-only direct-3D successor. `Left`, `Right`,
`AlternateLeft`, and `AlternateRight` are all rejected before an equation is
created or a PDE is solved.

This is a bounded geometry decision, not a semiconductor result. It closes the
standard transfinite-arrangement branch and prevents another expensive solve
on a coefficient geometry that cannot reproduce the declared symmetry state.

The frozen contract is
`benchmarks/pn-junction-3d-geometry-discriminator-v2.json`; its immutable
evidence belongs in
`runs/2026-07-16-pn-junction-3d-geometry-discriminator-v2/`.

## Why this discriminator exists

The retained v1 direct-3D screen failed one of five screen gates and therefore
did not permit its full sweep. Reopening the hash-bound coarse, medium, and
fine meshes exposed a mesh-invariant geometry failure:

- one third of tetrahedral circumcentres are outside their tetrahedra and the
  remaining two thirds are on a boundary;
- the replayed and DEVSIM-owned dual volume is `4/3` of the physical volume at
  all three levels;
- x-only coefficient-row imbalance decreases under refinement but does not
  vanish, while the junction quadratic-row spread remains about `0.25`;
- every interior face is locally Delaunay, mostly cospherical, demonstrating
  that a local Delaunay check alone is insufficient;
- no y reflection, z reflection, or 180-degree yz rotation preserves the
  tetrahedron set; y/z exchange preserves only one third.

The v1 benchmark, decision, and all three meshes are referenced by exact
SHA-256 in the v2 contract. They are evidence inputs and are not modified by
this discriminator.

## D0 method

For each arrangement, the adapter builds the same tiny physical box and
full-face junction with 225 nodes and 768 tetrahedra. It then:

1. replays DEVSIM's circumcentric `EdgeCouple`, `EdgeNodeVolume`, and
   `NodeVolume` construction from the SI Gmsh mesh;
2. converts a separate mesh to DEVSIM's native centimetre boundary and imports
   it without creating equations;
3. compares the solver-owned values to the association-correct replay;
4. checks total dual volume, finite nonnegative couples, physical-face
   ownership and coverage, exact x-only row conditions, and bounded element
   quality;
5. records well-centredness, local Delaunay status, and topology
   automorphisms as diagnostics.

The replay is project-owned validation of a library integration, not a new PDE
discretisation. DEVSIM remains the owner of the quantities used for admission.

## Admission versus diagnosis

The admission conditions are necessary for this declared full-face x-only
symmetry problem:

| Condition | Threshold |
| --- | ---: |
| Built-in/replay scaled error for all three measures | `<= 1e-10` |
| Relative total dual-volume error | `<= 1e-12` |
| Finite, nonnegative edge couples | zero failures |
| Physical-face ownership and coverage mismatches | zero |
| x-flux, normalized-coefficient, quadratic-row variation | `<= 1e-12` |
| Maximum edge/minimum-altitude ratio | `<= 5` |
| Minimum mean-ratio quality | `>= 0.5` |

Strictly interior circumcentres and exact geometric automorphisms are useful
sufficient diagnostics, but are not treated as universal necessary conditions.
Likewise, local Delaunay adjacency is recorded but is not an admission oracle.

## Enumerated result

All four arrangements have the same broken volume dual and row coefficients.
Only `Left` has correct physical-face ownership and coverage.

| Arrangement | Dual/physical | ownership / coverage mismatch | x-flux imbalance | normalized coefficient deviation | quadratic-row spread | Result |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| Left | 1.333333333333355 | 0 / 0 | 0.307692307692321 | 0.468217411331198 | 9.672961768770364 | rejected |
| Right | 1.333333333333355 | 352 / 704 | 0.307692307692321 | 0.468217411331198 | 9.672961768770364 | rejected |
| AlternateLeft | 1.333333333333355 | 176 / 352 | 0.307692307692321 | 0.468217411331198 | 9.672961768770364 | rejected |
| AlternateRight | 1.333333333333355 | 176 / 352 | 0.307692307692321 | 0.468217411331198 | 9.672961768770364 | rejected |

For every arrangement, 256 circumcentres are outside, 512 are on a boundary,
and none is strictly inside. There are no local Delaunay violations. The
maximum edge/minimum-altitude ratio is `3.6742346141747895`, and the minimum
mean-ratio quality is `0.5217391304347808`; ordinary aspect and quality metrics
therefore do not detect the failing dual.

The largest built-in/replay scaled errors are `2.30e-12` for `EdgeCouple`,
`2.34e-13` for `EdgeNodeVolume`, and `4.05e-15` for `NodeVolume`. The replay
matches the imported solver geometry well enough to localise the rejection to
the geometry itself rather than an association or unit-conversion error.

## Precision successor policy

The contract records, but does not execute, the policy for a later admitted
PDE successor. DEVSIM requires both absolute and relative update limits. A
double-precision potential solve therefore uses `1e-10` for both limits rather
than inheriting v1's extended-precision `1e-20` values. The double
drift-diffusion absolute limit is a mixed-native-scale stopping guard only;
independent field, terminal-current, weighted-conservation, transverse, and
electric-field comparisons remain the physical acceptance criteria.

## Commands

```sh
make direct3d-v2-d0-preflight
make direct3d-v2-d0
make direct3d-v2-d0-validate
```

Generation refuses to overwrite a non-empty run directory. Validation reopens
the retained hashes, validates the report schema and file checksums, imports
each frozen candidate into DEVSIM again, and recomputes every metric. Neither
command creates an equation or calls a solver.

## Next bounded branch

Do not run equilibrium on any of these four arrangements. The hash-distinct v3
successor evaluates the proposed Gmsh-owned symmetric extrusion and native 3D
Delaunay/HXT families; none is eligible for a PDE screen. See
`docs/DIRECT_3D_TOPOLOGY_DISCRIMINATOR_V3.md`. Any later topology remains bound
to the same fail-closed geometry and dual admission before a tiny equilibrium
solve can be authorized.
