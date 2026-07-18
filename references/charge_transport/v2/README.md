# ChargeTransport v2 reverse-bias refinement

V2 is a conditional refinement of the immutable rejected v1 evidence at
`runs/2026-07-16-charge-transport-v1-rejected/`. It changes no physical model,
unit, convention, solver package, precision policy, comparison grid, carrier
mask, or acceptance threshold.

The bounded study independently solves -0.5 V, equilibrium, +0.1 V, and
+0.5 V on 701- and 1,341-node mirrored geometric meshes. The worst v1 state,
-0.5 V, must show strictly decreasing electron and hole log-density errors and
both must pass 0.02 decades on the 1,341-node mesh. The predeclared screen also
requires zero exclusions at the `1e6 m^-3` carrier floor. Only an accepted
screen authorizes the full 11-state solve.

Run serially from the repository root, after coordinating with other heavy
solver lanes:

```sh
mkdir -p references/charge_transport/v2/output
set -o pipefail
JULIA_NUM_THREADS=1 julia --startup-file=no \
  --project=references/charge_transport/v2 \
  references/charge_transport/v2/run_v2.jl study \
  | tee references/charge_transport/v2/output/study.log
uv run python references/charge_transport/v2/screen_study.py \
  | tee references/charge_transport/v2/output/screen.log

# Run these only if reverse-screen.json says accepted:
JULIA_NUM_THREADS=1 julia --startup-file=no \
  --project=references/charge_transport/v2 \
  references/charge_transport/v2/run_v2.jl sweep \
  | tee references/charge_transport/v2/output/sweep.log
uv run python references/charge_transport/v2/compare_v2.py \
  | tee references/charge_transport/v2/output/comparison.log
uv run pytest -q references/charge_transport/v2/test_policy.py
```

`MODEL_AUDIT.md` records the pre-result contact, SRH, thermal-voltage,
material, statistics, sign, and unit audit. `screen_study.py` emits the
per-position reverse-error data as JSON/CSV and an SVG plot. Nonconvergence,
non-finite fields, a non-decreasing reverse error, a floor exclusion, or any
unchanged gate failure rejects the lane; it never triggers a tolerance change.

The environment is copied exactly from v1: Julia 1.12.5,
ChargeTransport.jl 1.8.0, VoronoiFVM.jl 3.5.0, and DoubleFloats.jl 1.9.4. See
`docs/DEPENDENCIES.md` and the lockfile for source, release, license, and
replacement-boundary details.
