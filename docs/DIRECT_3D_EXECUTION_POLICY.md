# Direct-3D execution-policy successor

Status: v0 rejected; v1 preflight-ready, no v1 solve performed, 2026-07-16.

The retained v0 run at
`runs/2026-07-16-pn-junction-3d-symmetry-study-v0/` ended deterministically at
its frozen `1800 s` per-process cap. `primary-coarse` and `primary-medium`
completed. `primary-fine` was still converging when it timed out, so the two
fine controls were skipped and the full sweep was forbidden. That package is
rejected execution evidence, not an accepted physics result.

`benchmarks/pn-junction-3d-symmetry-study-v1.json` is the active successor. A
load-time exact-successor check permits differences from v0 only in `$schema`,
study schema version, study id, and execution. All equations, material inputs,
mesh levels, state lists, continuation path, precision, solver tolerances,
acceptance thresholds, observables, and field-delivery policies remain equal.

The v1 execution contract is:

- `screen = 3600 s` for `primary-coarse`, `primary-medium`, `primary-fine`,
  `fine-extended-tight`, and `fine-double-control`;
- `full = 28800 s` for `primary-fine-full` only;
- one process and one numerical-library thread at a time.

The policy object and its canonical JSON SHA-256 are persisted in the mesh
manifest, screen decision, validation report, and environment record. Each
process record also carries its timeout class and exact timeout. Revalidation
checks those values independently rather than trusting a child-process exit
code or schema validation alone.

If the conditional full process times out or exits nonzero, the runner writes
a `full-process:primary-fine-full:completed` failed gate, a rejected full-phase
validation report, logs, README, and complete `SHA256SUMS`. Any canonical
`field-bundle/field-bundle-index.json` left by the failed child is removed and
its former hash is recorded, preventing viewer or current-transfer admission.

Commands:

```sh
make direct3d-preflight
make direct3d-screen
make direct3d-validate
make direct3d-conditional-full

# Reopen the immutable rejected predecessor only.
make direct3d-v0-rejected-validate
```

Only `direct3d-preflight` is a lightweight no-solve check. The screen and
conditional-full commands are heavy serial solver runs and are not part of
`make smoke`.
