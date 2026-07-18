# ADR 0001: Direct-3D semiconductor solver candidate

- Status: accepted architecture direction; numerical acceptance pending
- Date: 2026-07-16

## Context

DEVSIM remains the accepted primary solver for the frozen 1D tracer and the
bounded full-face 2D symmetry benchmark. Direct 3D exposed a concrete geometry
integration gap before a trustworthy semiconductor solve could be admitted:

- D0 v2 rejected four maintained Gmsh surface arrangements before equations;
- D0 v3 rejected symmetric extrusion and native Delaunay after DEVSIM geometry
  import, and rejected native HXT at mesh preflight;
- D0 v4 showed an ideal local BCC honeycomb is dual-exact, but both maintained
  Gmsh-owned embedded-BCC candidates failed the frozen unsigned-dual, row, and
  symmetry gates.

Handwritten tetrahedral connectivity or a custom discretisation would cross
the repository's numerical-core boundary. The official ChargeTransport 1.8.0
3D example already demonstrates a supported three-dimensional system, while
ExtendableGrids 1.14.2 provides library-owned tensor-simplex construction and
VoronoiFVM 3.5.0 owns the finite-volume discretisation and nonlinear algebra.

## Decision

1. DEVSIM remains the accepted 1D and 2D production/dimensional oracle. Its
   current direct-3D geometry route is closed pending a new maintained mesher
   integration that passes the unchanged v4 gates.
2. ChargeTransport/VoronoiFVM becomes the direct-3D semiconductor candidate.
   The first lane is only a tiny full-face tensor-simplex architecture tracer
   at equilibrium and +0.1 V, with explicit process caps and fail-closed
   positivity, boundary, symmetry, residual, current, unit, and oracle gates.
3. Project code may map the frozen model, invoke supported APIs, validate, and
   package results. It may not implement mesh connectivity, a PDE
   discretisation, nonlinear solver, sparse algebra, or field-line integrator.
4. ChargeTransport dimensional 1D/2D runs share the 3D implementation. They
   test dimensional consistency and are not independent evidence. The accepted
   ChargeTransport v2 1D comparison grants no inherited acceptance to this 3D
   lane and is not an oracle for it.
5. The accepted DEVSIM 1D bundle and 2D validation report remain hash-bound
   external dimensional/adapter oracles. Analytic equilibrium mass action and
   built-in potential remain limited-case checks.
6. Charon is reserved as a future additional oracle if a reproducible
   open-source build is obtained, especially for a later partial-contact case.
   It is not a dependency of this tracer.

## Consequences

ChargeTransport's AGPL implementation stays in a separate local process; it is
not linked into the browser or the Apache-licensed DEVSIM adapter. Exact Julia
and package locks, official source hashes, contact-face ownership, process
timeouts, and failure logs are part of every result.

The v0 Double64 and v1/v2 Float64 tracers are execution-policy discriminators,
not production precision decisions. A timeout cannot be relabelled as a
physics failure or bypassed by extending the cap. No direct-3D result becomes
renderable until a hash-distinct successor completes and passes every frozen
scientific gate plus later mesh/tolerance refinement and independent-oracle
requirements.

The 3D-first v3 discriminator did not time out. It stopped before equilibrium
because the project adapter assigned tensor-grid sidewalls boundary region 0,
which the pinned equilibrium contact loop used as a one-based `boundaryType`
index. This is retained as `adapter-contract-invalid-before-equilibrium`, not
as a ChargeTransport/VoronoiFVM no-go. Pinned source review supports a proposed
hash-distinct correction that assigns sidewalls a positive region left at the
default `InterfaceNone`; it requires a no-solve adapter preflight before any
further PDE run. See `docs/CHARGE_TRANSPORT_DIRECT3D_ADAPTER_REVIEW.md`.
