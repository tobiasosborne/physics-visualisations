# Association-corrected DC study v1

Date: 2026-07-16  
Study: `benchmarks/pn-junction-1d-dc-study-v1.json`  
Status: accepted for its local DEVSIM sweep/refinement gates

## Question and result

Does the frozen -0.5 V through +0.5 V numerical-model envelope satisfy local
conservation, low-injection, mesh-refinement, and nonlinear-tolerance evidence
when DEVSIM edge fields are compared with their correct association?

Yes. All 440 named gates pass. Worst successive-refinement changes are 0.00458%
for terminal current, 0.0601 mV for potential probes, 0.000859 decades for
carrier probes, and 0.6578% for the exact overlap-weighted electric-field L2
metric. The maximum fixed-interval electric-field voltage-drop change is
2.87e-7 relative.

The tighter nonlinear solve produces identical stored observables at the
float64 export boundary. Three-level terminal-current differences decrease at
every accepted nonzero bias, but no expected order is claimed.

The -1.0 V, +0.6 V, and +0.7 V proposal edges remain explicitly excluded even
though DEVSIM converged. The +0.7 V diagnostic has a 3.83% injected-minority
ratio and exceeds the accepted 1% limit.

## Reproduce

```sh
uv run python -m physics_visualisations.dc_study generate \
  --study benchmarks/pn-junction-1d-dc-study-v1.json \
  --output-dir runs/2026-07-16-pn-junction-dc-study-v1

uv run python -m physics_visualisations.dc_study validate \
  --study benchmarks/pn-junction-1d-dc-study-v1.json \
  --input runs/2026-07-16-pn-junction-dc-study-v1/study-result.json
```

The full temporary DEVSIM field bundles are represented by content hashes;
the raw comparison observables, exact edge partitions, solver inputs, complete
logs, environment, independent validation report, and checksums are retained.

This result is not independent-solver agreement. ChargeTransport.jl/
VoronoiFVM.jl comparison remains required before the verified-1D milestone can
be called complete.
