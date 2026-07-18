# Rejected DC study candidate v0

Date: 2026-07-16  
Study: `benchmarks/pn-junction-1d-dc-study-v0.json`  
Status: rejected, retained as numerical evidence

## Question and result

Can the first three-level DEVSIM mesh study satisfy the predeclared DC,
conservation, mesh, and tolerance gates using owning-edge point samples for
electric field?

No. Every electric-field mesh comparison failed the 1% relative-RMS budget.
Coarse-to-medium changes were 6.47% to 9.12%, and medium-to-fine changes were
3.33% to 4.51%. Terminal-current changes were at most 0.0814% and 0.0195%,
respectively; potential and carrier probes also passed. The nonlinear
tolerance comparisons were unchanged at float64 export precision.

The failure was traced to a field-association error in the study observable:
point ownership changes when the piecewise-constant DEVSIM edge partition is
refined. This bundle is intentionally marked rejected. The threshold was not
relaxed. `pn-junction-1d-dc-study-v1` corrects the observable contract and uses
finer meshes under a new version.

## Reproduce

The canonical generation command exits nonzero after writing the complete
rejected evidence bundle:

```sh
uv run python -m physics_visualisations.dc_study generate \
  --study benchmarks/pn-junction-1d-dc-study-v0.json \
  --output-dir runs/2026-07-16-pn-junction-dc-study-v0-rejected
```

`validation-report.json` names every failed gate. `study-result.json` is marked
`rejected`; the solver inputs, logs, environment, raw-output hashes, and
`SHA256SUMS` are retained.

