# ChargeTransport direct-3D equilibrium v4 no-solve API preflight

This preflight tested the hash-distinct positive-sidewall adapter correction
before any equilibrium call. It used the pinned Julia 1.12.5,
ChargeTransport 1.8.0, ExtendableGrids 1.14.2, JSON3 1.14.3, and
VoronoiFVM 3.5.0 environment with one Julia thread and normal compilation.

The library-owned tensor-simplex System has 68 nodes and 96 tetrahedra.
Boundary regions are exactly 1, 2, and 3; there are no region-0 faces.
Contacts 1 and 2 each retain two full-face triangles and four nodes at their
exact x coordinates and transverse extents. All 128 sidewall triangles use
region 3.

After System construction, `boundaryType` was exactly `OhmicContact`,
`OhmicContact`, `InterfaceNone`. The exported
`set_contact!(system, 3; Δu = 0.0)` call returned without changing contact
voltage or boundary type. The preflight exited 0 in 63.01 seconds under its
180-second cap.

This is system and boundary-API evidence only. It created the pinned equation
System but performed no equilibrium/nonlinear solve, returned no PDE field,
and evaluated no semiconductor physics gate. It does not make a result
renderable or physics-accepted.
