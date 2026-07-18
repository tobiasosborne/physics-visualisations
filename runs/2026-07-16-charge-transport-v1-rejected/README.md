# ChargeTransport independent-reference evidence

Status: **rejected and immutable**.

Frozen at 2026-07-16T08:06:59.788Z.
This is an independent ChargeTransport.jl / VoronoiFVM.jl reference for the
accepted DEVSIM `pn-junction-1d-dc-sweep-v0` production bundle. It uses the
pinned environment and exact source snapshots in this directory. The
production bundle is referenced by byte hash in the comparison report and is
not duplicated here.

Failed gates:

- `cross:reverse-0p5V:electron_density`: 0.026725432280017003 <= 0.02 decades
- `cross:reverse-0p5V:hole_density`: 0.02174023525561708 <= 0.02 decades
- `cross:reverse-0p4V:electron_density`: 0.02364756234981158 <= 0.02 decades
- `cross:reverse-0p3V:electron_density`: 0.02391162338036068 <= 0.02 decades
- `cross:reverse-0p2V:electron_density`: 0.02148005858227897 <= 0.02 decades

Producing commands, from repository root:

```sh
JULIA_NUM_THREADS=1 julia --startup-file=no --project=references/charge_transport/v1 references/charge_transport/v1/run_v1.jl probe
JULIA_NUM_THREADS=1 julia --startup-file=no --project=references/charge_transport/v1 references/charge_transport/v1/run_v1.jl study
JULIA_NUM_THREADS=1 julia --startup-file=no --project=references/charge_transport/v1 references/charge_transport/v1/run_v1.jl sweep
uv run python references/charge_transport/v1/compare_v1.py
```

The solver was configured with quiet nonlinear logs; no textual iteration log
was captured for this diagnostic run. Structured solver policy, local
conservation metrics, exact inputs, versions, fields, comparison locations,
and hashes are retained. Do not edit this directory; create a new content ID
for new evidence.
