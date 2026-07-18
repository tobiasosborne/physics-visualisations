# ChargeTransport v2 independent-reference evidence

Status: **accepted and immutable**.

Frozen at 2026-07-16T08:49:18.617Z.
This is an independent ChargeTransport.jl / VoronoiFVM.jl reference for the
accepted DEVSIM `pn-junction-1d-dc-sweep-v0` production bundle. It uses the
pinned environment and exact source snapshots in this directory. The
production bundle is referenced by byte hash in the comparison report and is
not duplicated here.

Failed gates:

- None.

Producing commands, from repository root:

```sh
JULIA_NUM_THREADS=1 julia --startup-file=no --project=references/charge_transport/v2 references/charge_transport/v2/run_v2.jl study | tee references/charge_transport/v2/output/study.log
uv run python references/charge_transport/v2/screen_study.py | tee references/charge_transport/v2/output/screen.log
JULIA_NUM_THREADS=1 julia --startup-file=no --project=references/charge_transport/v2 references/charge_transport/v2/run_v2.jl sweep | tee references/charge_transport/v2/output/sweep.log
uv run python references/charge_transport/v2/compare_v2.py | tee references/charge_transport/v2/output/comparison.log
```

ChargeTransport's nonlinear iteration table is deliberately quiet, but the
captured logs retain every mesh, continuation state, artifact write, and
validation gate. Structured solver policy, local conservation metrics, exact
inputs, versions, fields, per-position error profile, source audit, and hashes
are retained. Do not edit this directory; create a new content ID for new
evidence.
