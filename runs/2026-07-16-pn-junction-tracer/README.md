# 1D p-n junction tracer run

Date: 2026-07-16  
Benchmark: `benchmarks/pn-junction-1d-v0.json`

## Question

Can the approved open-source path carry one frozen equilibrium and +0.1 V
silicon p-n junction calculation from DEVSIM through independent validation to
the exact field bundle consumed by the Three.js viewer?

## Reproduce

From the repository root, after `make bootstrap`:

```sh
make generate
make validate
```

The generator is deterministic and rewrites the generated files listed below.
It requires DEVSIM 2.10.0 with extended precision and uses the dependency locks
at repository root and under `viewer/`.

## Artifacts

- `raw-field-bundle.json`: direct adapter export with validation pending.
- `solver.log`: captured DEVSIM setup and nonlinear iteration log.
- `validation-report.json`: independently recomputed named gates.
- `field-bundle.json`: accepted immutable viewer input.
- `environment.json`: platform, Python, solver, and lockfile manifest.
- `SHA256SUMS`: byte hashes of the five generated artifacts above.

`viewer/public/data/pn-junction-1d-v0.field-bundle.json` is generated as a
byte-identical curated copy of `field-bundle.json`.

## Acceptance

The run passes only if every threshold frozen in the benchmark passes,
including equilibrium mass action, built-in potential, bulk neutrality,
absolute zero-current, solver convergence, and +0.1 V terminal/current
continuity. `make smoke` additionally checks schema contracts, deliberately
corrupted bundles, the viewer build, and a real headless browser probe.

This run proves the integration seam, not independent-solver agreement or
fabrication-specific accuracy. ChargeTransport.jl/VoronoiFVM.jl comparison is
the next validation milestone.
