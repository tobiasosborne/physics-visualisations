# Closed-circuit current-transfer reader/API v1

Status: accepted only as a pinned MFEM 4.9 reader/compiler and finite-element
space API preflight. It creates no transfer field, submesh, variational form,
matrix, operator, assembly, or solve.

The hash-distinct contract is
`benchmarks/mfem-current-transfer-reader-api-v1.json`. It binds the current
closed-circuit transfer contract SHA-256
`bfe1e6f072e31174edfba6161aea8923a31f3e470aaf92767bc38a66c1272c3e`,
the current synthetic preflight fixture, all bytes in the immutable
`closed-circuit-mesh-seam-v1`, and all four files in the older API-preflight
run. The older evidence is reopened by hash and is never rewritten.

## Exact scope

The C++ observer loads the immutable Gmsh MSH 2.2 mesh through MFEM `Mesh`,
wraps it in a one-rank `ParMesh`, and instantiates only:

- `RT_FECollection(1)` and its `ParFiniteElementSpace` for the declared H(div)
  current API;
- `L2_FECollection(1)` and its `ParFiniteElementSpace` for the declared mixed
  multiplier API.

Before the parallel wrap, the serial MFEM mesh reader audits all thirteen
volume attributes and fourteen named-face attributes. The twelve conductor
interfaces must each have exactly two expected volume owners. Attribute 301
must separate one conductor region from air, and attribute 302 must be a
one-owner outer-air boundary. A separate Python MSH reader recomputes the same
topology; neither path trusts the mesh manifest's counts as its oracle.

The accepted evidence records 4,462 vertices, 25,086 tetrahedra, 50,900
topological faces, 3,144 named triangles, 227,958 RT(1) true degrees of
freedom, and 100,344 discontinuous-L2(1) true degrees of freedom. All 40 gates
pass.

## Reproduce and reopen

The build is network-disabled and starts from the already pinned MFEM 4.9 base
image. The expected image ID and executable SHA-256 are checked explicitly.

```sh
make current-transfer-reader-v1-preflight
make current-transfer-reader-v1-image
make current-transfer-reader-v1-generate
make current-transfer-reader-v1-validate
```

The immutable run bundle is
`runs/2026-07-16-closed-circuit-current-transfer-reader-v1/`. Generation must
target a nonexistent directory; validation checks the exact file inventory and
SHA256SUMS, reopens every bound predecessor, recomputes mesh topology, and
reruns the pinned reader.

## Boundary of the claim

The passing reader/space seam says only that current MFEM 4.9 can read the
frozen mesh and represent the two declared finite-element spaces with stable
attribute ownership. The synthetic 1 A control is not a semiconductor state.
There is still no accepted direct-3D current source, H(div) field, current
transfer report, or diode magnetic field. Physical transfer remains blocked;
this run cannot be used to activate the existing mixed-solve adapter.
