# MFEM annular-loop v7 D0 v2 parallel r2

This immutable diagnostic asks whether the retained one-rank `SaveAsOne` H/B
fields can be reopened through the attempted `ParGridFunction` constructor and
round-tripped before evaluating a parallel true-DOF residual.

It failed closed before form assembly. The attempted constructor passed a null
partition map; MFEM 4.9 documents that this does not copy the global
GridFunction data. The subsequent serial round trip reported an H/B vector-size
mismatch and wrote no native result. Exact differing sizes are not available
because r2 verified the combined equality before emitting JSON.

Therefore this bundle is transfer-preflight rejection evidence only. It did
not measure a parallel residual, run a solve, reorder coefficients, authorize
D1, or run D1. See `r2-rejection-report.json` and `validation-report.json`.
