# ChargeTransport direct-3D adapter review

## Retained v3 result

The one permitted v3 screen did not time out and did not return a PDE result.
It exited with `BoundsError` after 69.05 seconds when the project adapter's
zero-valued tensor-grid sidewall region reached
`ChargeTransport.equilibrium_solve!`.

The terminal classification is
`adapter-contract-invalid-before-equilibrium`. It is not a direct-3D backend
no-go, a numerical nonconvergence, or a physics result. The retained bundle is
`runs/2026-07-16-charge-transport-3d-equilibrium-v3-screen/`; its read-only
validator is `make charge-transport-3d-v3-validate`.

## Root cause

The v3 runner constructed the library-owned tensor-simplex grid with contact
regions 1 and 2 and sidewall region 0. Its boundary audit correctly verified
that requested mapping, and `Data` consequently allocated a two-entry
`boundaryType` vector.

The pinned ChargeTransport 1.8.0 equilibrium implementation iterates every
entry in `grid[BFaceRegions]` and passes it to `set_contact!`. That dispatch
indexes `boundaryType[ibreg]`; region 0 is not a valid Julia vector index. The
failure therefore precedes a returned equilibrium solution. The retained
system checkpoint says `pde_solve_started: false`, and every physics gate is
not evaluated.

The official tensor 3D example also masks outer sidewalls to region 0. That
example is inconsistent with the pinned equilibrium loop on this call path;
it does not make zero a supported index and does not justify an upstream or
local numerical patch.

## Read-only supported-path review

The same pinned release provides a positive-region boundary path:

- `Data` initializes every positive boundary region to `InterfaceNone`.
- `set_contact!` dispatch for an `InterfaceModelType`, which includes
  `InterfaceNone`, returns without applying a contact.
- `breaction!` and `bstorage!` for `InterfaceNone` are empty operations.
- The official unstructured 3D and 2D examples allocate positive no-flux
  region 5 and assign it to their outer no-flux facets.

Exact source lines and SHA-256 digests are frozen in the v3 run's
`upstream-supported-sidewall-source-excerpt.txt`.

## Hash-distinct correction proposal

A successor may change only the adapter's tensor-grid boundary map from

```text
[0, 2, 0, 1, 0, 0]
```

to

```text
[3, 2, 3, 1, 3, 3]
```

under the already audited ExtendableGrids face ordering. Contacts remain
regions 1 and 2. Region 3 remains the `Data` default `InterfaceNone`; it is not
relabeled as a contact. The successor boundary audit must require exactly 128
sidewall triangles in region 3, no region 0, no region above 3, the unchanged
two contact faces and four contact nodes per contact, and unchanged exact
contact coordinates and transverse extents.

The proposal does not change mesh coordinates/connectivity, semiconductor
physics, material values, Float64, tolerances, homotopy, normal compilation,
one thread, or the 180-second process cap. It must be a new benchmark and
runner hash. Before any PDE run, a no-solve preflight must prove:

1. `NumBFaceRegions == 3` and `length(data.boundaryType) == 3`;
2. regions 1 and 2 are `OhmicContact` and region 3 is `InterfaceNone`;
3. invoking the public zero-voltage contact path for every distinct boundary
   region completes without mutation of region 3 into a contact;
4. the exact contact/sidewall ownership and face counts above still pass;
5. no equilibrium/nonlinear solve or PDE result is created.

This is a proposal only. No corrected runner, benchmark, preflight, or PDE run
has been created from it.
