# MFEM annular-loop v7 producer-side D0 audit

This bundle measures TeslaSolver's exact parallel true-DOF H-recovery residual
inside the producing process, immediately after `Solve()` and before any mesh
or GridFunction serialization. Only the pre-registered byte-identical v6
`fine` and `air-large` inputs were rerun.

The unchanged `1e-10` gate **passed**. Observed stored-dual relative
residuals were `6.6398977569754838e-13` (fine) and
`6.6398977569754838e-13` (air-large). The repeat relative delta was
`0`.

The audit also recomputed the dual with Tesla's persistent mixed form and
records that comparison in each `producer-audit.json`. It performed no
additional H-recovery solve, mesh generation, projection, coefficient
reordering, or rescaling. D1 was not run.
