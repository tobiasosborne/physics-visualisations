# Rejected ChargeTransport v0 reference run

Status: **rejected and immutable**. Frozen at 2026-07-16T06:43:34.255Z.

This bundle preserves the first genuinely independent ChargeTransport.jl 1.8.0 /
VoronoiFVM.jl 3.5.0 integration for `pn-junction-1d-v0`. It must not be used as
an accepted oracle. `reference-samples.json` retains both unpolished and
polished states; `comparison-report.json` retains every passing and failing
cross-solver gate.

Producing commands, from the repository root:

```sh
JULIA_NUM_THREADS=1 timeout 300s julia +1.12.5 \
  --project=references/charge_transport --startup-file=no \
  references/charge_transport/run_reference.jl
uv run python references/charge_transport/compare_reference.py
```

The comparison command exited 1 as required for a rejected report. Exact
sources, dependency locks, outputs, and hashes are stored together here. Do
not regenerate or edit this directory; create a new run ID for new evidence.
