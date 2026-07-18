# MFEM annular-loop v7 D0 v2 exact replay

Question: does the stored H field satisfy the exact H-recovery algebra used by
the pinned MFEM 4.9 TeslaSolver, with the same spaces, integrators, and explicit
`OrderW + 2*order` quadrature rule?

Result: `exact-replay-rejected`. Relative residuals: fine=0.0038759278586632476, air-large=0.0038759278586632476. The unchanged
gate is `<= 1e-10`.
D1 permitted: `false`.

This is a read-only diagnostic. No mesh, projection, rescaling, linear recovery
solve, curl-curl solve, or acceptance operation was performed. The immutable v1
result remains at `runs/2026-07-16-mfem-annular-loop-v7-d0/` and is not relabelled.

Producing command:

```sh
uv run --frozen python -m physics_visualisations.mfem_annular_v7_d0_v2 run --benchmark benchmarks/mfem-annular-loop-v7-d0-v2.json --image-tag physics-visualisations-mfem-annular-v7-d0-v2:r1 --expected-image-id sha256:52700b6d8ea16abbe06bfae25a020f62e02ccbf2d52a33ee4835dfafb270b699 --container-executable /opt/mfem-v4.9/bin/mfem-annular-v7-d0-v2-r1 --output-dir runs/2026-07-16-mfem-annular-loop-v7-d0-v2-r1
```

Independent reopen command:

```sh
uv run --frozen python -m physics_visualisations.mfem_annular_v7_d0_v2 validate-bundle --bundle runs/2026-07-16-mfem-annular-loop-v7-d0-v2-r1
```

`SHA256SUMS` covers every other file in this directory and is written by the
independent reopen step.
