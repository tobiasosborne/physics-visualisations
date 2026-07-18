# MFEM annular-loop v7 D0 v2 exact H-recovery replay

Status: the serial reopen is independently rejected; the hash-distinct
producer-side v3 successor is independently accepted, 2026-07-16. D1 is now
permitted by that bounded D0 gate but was not run.

## Question and immutable predecessors

The immutable v1 D0 report recorded a stored-H residual of
`0.003875927858663248`, but its audit assembled the right-hand side through a
`VectorGridFunctionCoefficient` and `VectorFEDomainLFIntegrator`. That is not
the API path used by pinned MFEM 4.9 `TeslaSolver::Solve()`.

V2 reopens the same immutable mesh, H, and B bytes and asks only whether the
stored H vector satisfies Tesla's exact recovery algebra. It does not relabel
v1, validate the rejected magnetic observables, mesh, project, rescale, solve a
linear system, solve curl-curl, or perform acceptance.

The v1 source, benchmark, and run remain unchanged. The first v2 attempt is
also retained at `runs/2026-07-16-mfem-annular-loop-v7-d0-v2/` with its own
benchmark snapshot, logs, independent validation, and `SHA256SUMS`.

## Exact MFEM replay pattern

The accepted r1 diagnostic source is
`magnetics/annular_loop_v7_d0_v2_exact_replay_r1.cpp`, SHA-256
`e70e88c0f37c694e3d1242f167084864e5108defb1d0d7fb22f8caf4575b6dcf`.
It reproduces Tesla's algebra as follows:

1. Load the stored Nedelec H(curl) H and Raviart--Thomas H(div) B grid
   functions on the frozen mesh.
2. Compute `irOrder = OrderW + 2*order` and obtain the matching MFEM
   integration rule.
3. Assemble the H(curl) mass form with `VectorFEMassIntegrator` and that
   explicit rule.
4. Assemble `MixedBilinearForm(HDiv, HCurl)` with
   `VectorFEMassIntegrator(mu^-1)` and the identical rule.
5. Compute the RHS with `mixed.Mult(B, bd)`.
6. Compute `M_H*H` directly with `mass.Mult(H, mass_times_stored_H)` and report
   `||M_H H - bd||_2 / max(||bd||_2, min_positive_float64)`.

No CG call is present. `FormLinearSystem` is intentionally not used to
evaluate the stored vector: its default `copy_interior=0` policy prepares a
solver initial guess by zeroing unconstrained entries. The immutable v2 r0
attempt used that API as a stored-vector operation and therefore reported the
diagnostic artefact `1.0`; its failure was preserved rather than overwritten.

This pattern is also the required starting point for a future hash-distinct
straight-conductor observer successor. The existing straight-observer source,
image, and build record remain predecessor diagnostic evidence and were not
changed by this work.

## Result

The pinned r1 image is
`sha256:52700b6d8ea16abbe06bfae25a020f62e02ccbf2d52a33ee4835dfafb270b699`.
Its exact in-image executable SHA-256 is recorded in the report producer.

Both byte-identical artifact paths produced the same values:

- `||M_H H||_2 = 0.089436210366350327`;
- `||bd||_2 = 0.089434620833954676`;
- `||M_H H - bd||_2 = 0.00034664213841930941`;
- relative residual `0.0038759278586632476`;
- frozen gate `<= 1e-10`: failed.

An exploratory same-process comparison found the exact mixed-form RHS and the
coefficient/linear-form RHS differed by only `1.4895353182891085e-17` in L2 on
this first-order tetrahedral artifact. Thus the old `0.0038759` result was not
caused by the RHS API difference for these bytes; the exact replay confirms a
material stored-H inconsistency. This observation does not weaken the rule
that the diagnostic must use Tesla's exact assembly path.

The immutable accepted evidence bundle is
`runs/2026-07-16-mfem-annular-loop-v7-d0-v2-r1/`. Its independent validation
status is `independent-reopen-rejected`, and `d1_permitted` is `false`.

## Reproduction

Build, after checking the base tag still resolves to the frozen base image ID:

```sh
docker build --network=none \
  --file magnetics/Dockerfile.mfem-v7-d0-v2-r1 \
  --build-arg MFEM_BASE_IMAGE=physics-visualisations-mfem:4.9 \
  --build-arg MFEM_BASE_IMAGE_ID=sha256:2255cb24d160aa61ade1e305a3ba1cba965a86c3ae044169e154c09d4130c5f5 \
  --build-arg ADAPTER_SOURCE_SHA256=e70e88c0f37c694e3d1242f167084864e5108defb1d0d7fb22f8caf4575b6dcf \
  --tag physics-visualisations-mfem-annular-v7-d0-v2:r1 \
  .
```

Run and independently reopen with the exact commands frozen in
`benchmarks/mfem-annular-loop-v7-d0-v2.json`. The run command returns nonzero
after writing the rejected report because the residual gate fails. The
independent reopen command succeeds when it verifies that rejected evidence.

Do not run D1 from the serial-reopen result alone.

## Producer-side v3 disposition

The r2 one-rank reopen attempt is sealed at
`runs/2026-07-16-mfem-annular-loop-v7-d0-v2-parallel-r2/`. It failed before
form assembly because it called the MFEM global-GridFunction constructor with
a null partition map; MFEM 4.9 documents that this does not copy the global
data. The subsequent round trip reported a vector-size mismatch. R2 therefore
measured neither a serialization delta nor a parallel residual and cannot be
used as physics evidence.

The decisive hash-distinct successor is frozen by
`benchmarks/mfem-annular-loop-v7-d0-v3-producer-audit.json`. It wraps the
unchanged v6 thin producer and measures immediately after `TeslaSolver::Solve()`
returns, before any `SaveAsOne` or `PrintAsOne` call. The audit uses Tesla's
owned H, B, stored `bd_`, persistent `hCurlMass_`, and persistent
`hDivHCurlMuInv_`. It performs the true-DOF transform with
`copy_interior=1`, evaluates the residual without another H-recovery solve,
and separately checks stored `bd_` against a mixed-form recomputation.

The two pre-registered v6 `fine` and `air-large` inputs are byte-identical
(SHA-256
`e86de5a8dd4413ff0ed2c0a24cc12217e6a20ba50c7f82b16b6f3d238ae63117`).
Both producer-side runs reported:

- `||M_H H||_2 = 0.08943575698482141`;
- `||bd||_2 = 0.089435756984821216`;
- `||M_H H - bd||_2 = 5.9384428219691886e-14`;
- relative residual `6.6398977569754838e-13`;
- unchanged gate `<= 1e-10`: passed;
- stored-versus-mixed-recomputed dual relative delta `0`.

The byte-identical repeat residual delta is exactly zero. The independently
reopened bundle is
`runs/2026-07-16-mfem-annular-loop-v7-d0-v3-producer-audit/`; its report status
is `producer-audit-accepted`, validation status is
`independent-reopen-accepted`, and `d1_run` is false.

Canonical no-solve/read-only checks are:

```sh
make mfem-v7-d0-v3-producer-preflight
make mfem-v7-d0-v3-producer-validate
```

The validation target copies the sealed bundle to a temporary directory before
calling the validator, because the validator regenerates validation metadata
and `SHA256SUMS`. It therefore verifies the canonical evidence without writing
to the retained run directory. Neither target runs the producer or D1.

Together, the passing producer measurement and failing serial replay localize
the `0.0038759` discrepancy to the serialization/reopen interpretation seam,
not Tesla's in-process H-recovery solve. They do not by themselves identify
whether serialization ordering, orientation metadata, or the serial loading
path owns that seam, and they do not validate any magnetic observable.
