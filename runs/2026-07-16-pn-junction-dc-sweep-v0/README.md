# Accepted fine-mesh DC sweep v0

## Question

Can the eleven accepted states from the local
`pn-junction-1d-dc-study-v1` envelope be reproduced on its declared fine mesh,
retained as full raw fields, independently checked against the immutable study
evidence, and consumed by the scientific viewer without admitting diagnostic
states?

## Result

Accepted locally. DEVSIM 2.10.0 reproduced the -0.5 V through +0.5 V states at
0.1 V spacing on the study's 2,147-node fine mesh. All 109 sweep gates passed,
including exact state membership, mesh identity, solver convergence, carrier
positivity, low injection, current balance and uniformity, equilibrium current,
and independent reproduction of the study's stored current, potential,
carrier, and electric-field probes. Float64-export comparison with the accepted
study was exact for the stored observables.

The excluded diagnostic -1.0 V, +0.6 V, and +0.7 V states are not present.
This result proves a deterministic DEVSIM reproduction of the accepted local
study; it does not replace the still-open independent-solver agreement gate.

## Reproduce

From the repository root after `make bootstrap`:

```sh
make dc-sweep-bundle
make dc-sweep-validate
sha256sum --check runs/2026-07-16-pn-junction-dc-sweep-v0/SHA256SUMS
```

`raw-field-bundle.json` is the validation-pending solver output.
`validation-report.json` recomputes the gates, and `field-bundle.json` is the
accepted immutable result copied byte-for-byte to the viewer fixture.
`solver-input.json`, `solver.log`, `environment.json`, and `SHA256SUMS` record
the effective input, complete solver transcript, pinned environment, and file
hashes. Generated files must not be hand-edited.
