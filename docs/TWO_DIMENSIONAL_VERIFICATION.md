# Two-dimensional symmetry verification

Status: v2 accepted after a fresh producing solve, 2026-07-16.

This record concerns the deliberately transverse-uniform full-face-contact
silicon p-n junction. It validates the Gmsh-to-DEVSIM 2D integration and the
dimension-aware field contract; it does not claim validation of finite-contact
edge effects or a general 2D device.

## Preserved evidence chain

- `pn-junction-2d-symmetry-v0` is rejected. Its normalized-direction
  horizontal-edge selector omitted physically horizontal edges when harmless
  sub-attometre Gmsh row roundoff was normalized.
- `pn-junction-2d-symmetry-v1` changes only that selector. It remains a
  rejected single-mesh tracer with 162/183 gates passing: ten states exceeded
  the frozen `1e-12 V` transverse-potential bound, and all eleven failed the
  pointwise ownership-phase electric-field comparison.
- `pn-junction-2d-refinement-study-v0` is characterization-only. Its three
  Gmsh meshes, extended-precision repeat, tighter-tolerance control, and
  deliberately nonconverged double-precision control passed all 132 declared
  study gates. The maximum observed transverse-potential range was
  `5.286771020962533e-12 V`.
- `pn-junction-2d-symmetry-v2` content-addresses all predecessors and requires
  a fresh eleven-state extended-precision solve on the 22,533-node,
  42,880-triangle fine mesh. It never reuses the study solution as its accepted
  result.

## Pre-solve numerical-floor decision

The v2 transverse-potential bound is `1e-11 V`. This round value was frozen
before the v2 solve. It is one decade above v1's rejected bound, 1.8915 times
the worst characterized deterministic floor, and `1e8` below the unchanged
`1e-3 V` cross-dimensional potential budget. Repeat and tighter extended-
precision controls produced the same selected observables. The double-
precision control did not meet the inherited potential-solve tolerance, so v2
requires DEVSIM extended model, equation, and solver precision.

No other inherited physical model, unit, association, denominator, or
acceptance threshold changes. The bound is an explicit numerical error budget,
not a claim that the physical solution has transverse variation.

## Electric-field metric revision

V1's pointwise metric depended on which piecewise-constant edge owned a probe
located at a partition boundary. V2 replaces it with the metric frozen by the
study:

```text
sqrt(integral((E_2d-E_1d)^2 dx))
-------------------------------------------------------------
max(sqrt(integral(E_2d^2 dx)), sqrt(integral(E_1d^2 dx)), floor)
```

The integral is evaluated exactly over the union of the 2D centreline and 1D
edge partitions. Exact `integral(E_x dx)` voltage drops over the declared
off-contact and junction intervals are also compared. Both relative budgets
remain `1%`; no PDE, flux, or interpolated screen-space derivative is added.

## Reproduction

```sh
make symmetry-2d-v2
make symmetry-2d-v2-validate
```

Generation is serial and bounded to 900 seconds. Failure writes diagnostic
logs and a rejected report but removes or withholds `field-bundle.json`; only a
fully passing report can emit the accepted content-addressed bundle.

## Accepted v2 result

The fresh fine-mesh solve and validator passed all `327/327` gates: the
required `132/132` content-addressed refinement gates plus 195 fresh schema,
topology, units, associations, precision, convergence, conservation, symmetry,
and cross-dimensional gates.

Worst metrics over all eleven states were `5.286771020962533e-12 V`
transverse potential against `1e-11 V`, `0.0052667549783061264` exact-overlap
electric-field L2 error against `0.01`, `8.836418470325166e-8` voltage-drop
error against `0.01`, `1.4732808866418923e-4 V` centreline potential error,
`0.002475533086279569` carrier decades, and `5.3648514916609085e-5` nonzero
terminal-current relative error.

The accepted bundle contains 11 states on 22,533 nodes, 65,412 global edges,
and 42,880 triangles. Its raw and accepted JSON bundles occupy approximately
1.6 GB together and are not the current browser fixture.

Content identities:

- v2 benchmark: `b1338579582528bd800cbc03b99db05de463025b033324b2bfd9b116447caa14`;
- accepted bundle: `48ec1890143b0e14ace9cc9bb72b71593b04c8a600f1be70d9cdfe3d9fee3356`;
- raw bundle: `984844ec2e574afd96770f21541b2e338cd8b6afb50c399adc26bb835279d3c8`;
- report: `3cd9c2843e286cbb8bae202f42d064979876919fe15d6129b438119717006111`.

V0 and v1 remain rejected, and the refinement study remains
characterization-only. V2 acceptance does not rewrite their status.
