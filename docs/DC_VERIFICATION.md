# One-dimensional DC verification studies

Status: the association-corrected DEVSIM study `pn-junction-1d-dc-study-v1`
passes its local gates. Independent-solver agreement is still open, so this is
not completion of the full verified-1D milestone.

## Accepted numerical envelope

The study evaluates the frozen `pn-junction-1d-v0` numerical model at anode
biases from -0.5 V through +0.5 V in 0.1 V steps, with the cathode held at
0 V. Every solver path starts at equilibrium and uses continuation steps no
larger than 0.1 V. This range is an evidence envelope for the deliberately
simple numerical model, not a fabrication-specific silicon claim.

The initially proposed -1.0 V, +0.6 V, and +0.7 V points are also solved for
diagnosis. Their disposition is frozen as `excluded`; convergence cannot
promote them into the accepted range. In particular, +0.7 V exceeds the
predeclared 1% low-injection limit at the bulk probes. Peak electric field is
reported at all points but is not compared with an uncited avalanche limit.

Low injection is defined before computation as

```text
max(
  max(n_bias(x_p) - n_equilibrium(x_p), 0) / N_A,
  max(p_bias(x_n) - p_equilibrium(x_n), 0) / N_D
)
```

where `x_p=0.25 um` and `x_n=3.75 um`. These positions, the complete common
probe grid, current denominators, numerical floors, interpolation rules, and
all thresholds live in the versioned study specification rather than in the
validator implementation.

## Why v0 is retained as rejected evidence

The first candidate used owning-edge piecewise-constant point samples for
electric-field mesh comparison. It failed the unchanged 1% field budget:

- coarse to medium relative RMS: 6.47% to 9.12%;
- medium to fine relative RMS: 3.33% to 4.51%.

Terminal current, potential, and carrier probes all passed. The failure was
localised to comparing edge-centred flux data at points that select different
cells after refinement. The rejected specification, raw observables, report,
solver inputs, logs, and hashes remain under
`runs/2026-07-16-pn-junction-dc-study-v0-rejected/`. Its tolerance was not
relaxed and its result was not relabelled successful.

## Association-corrected v1 comparison

The successor does not reinterpret DEVSIM edge values as node values. For two
meshes, it forms the union of their physical edge partitions and exactly
integrates the piecewise-constant fields on every overlap interval:

```text
sqrt(integral((E_a-E_b)^2 dx))
------------------------------------------------------------
max(sqrt(integral(E_a^2 dx)), sqrt(integral(E_b^2 dx)), floor)
```

It also exactly integrates `E_x dx` over the frozen off-contact device and
junction-window intervals, then compares those voltage drops with the frozen
symmetric relative denominator. The raw partitions and edge values are stored
in the scientific-data section; the validator recomputes both metrics and does
not trust stored comparisons or pass flags.

The v1 mesh levels use maximum contact spacings of 25, 12.5, and 6.25 nm and
junction spacings of 1, 0.5, and 0.25 nm. They contain 537, 1073, and 2147
nodes. This adds two 2x refinements beyond the original tracer mesh rather than
weakening the 1% field budget.

Worst observed successive-refinement changes over all nonzero accepted biases
are:

| Observable | Coarse to medium | Medium to fine | Limit |
| --- | ---: | ---: | ---: |
| terminal current | 0.00458% | 0.00138% | 0.5% |
| potential probes | 0.0601 mV | 0.0107 mV | 1 mV |
| carrier probes | 0.000859 decades | 0.000151 decades | 0.02 decades |
| electric-field overlap L2 | 0.6578% | 0.3241% | 1% |
| electric-field voltage drop | 0.0000287% | 0.00000874% | 1% |

The tighter nonlinear solve changes all stored comparison observables by zero
at the single float64 export boundary, below the one-tenth mesh-budget gates.
The pinned DEVSIM direct-solver API exposes no separate project-configurable
linear tolerance, and the report says so rather than implying it was refined.

Three-level terminal-current differences decrease at every accepted nonzero
bias in v1. The reported empirical indicator ranges from 0.417 to 1.93. No
expected convergence order is claimed or used as an acceptance threshold.

## Accepted viewer sweep artifact

`pn-junction-1d-dc-sweep-v0` is a separate immutable field artifact, not a
mutation of the study result. It reruns the study's exact accepted continuation
path and baseline nonlinear tolerance on the declared 2,147-node fine mesh,
then retains all ten raw fields for each accepted state:

- node-associated `n`, `p`, net doping, charge density, potential, and SRH
  recombination rate;
- edge-associated electric field, electron current, hole current, and total
  conventional current density.

The generator verifies the semantic hashes of the base benchmark and study
specification, the byte hashes of the accepted study report, and the semantic
hash of the accepted study result before solving. The validator independently
checks the schema, mesh partition and hash, exact ordered state set, units,
associations, extrema, finite values, solver histories, positivity, low
injection, current balance and uniformity, equilibrium current, and reproduction
of the accepted study's current and fixed-grid field probes. The accepted run
passes 109 gates. All stored study observables reproduce exactly at the single
float64 export boundary.

The browser consumes only the final accepted bundle. Its terminal plot joins
the eleven solved samples at 0.1 V spacing and says so; it does not claim that
intermediate bias values were solved. The study's excluded diagnostic -1.0 V,
+0.6 V, and +0.7 V states cannot enter either the accepted bundle or viewer.

Generate and revalidate it with:

```sh
make dc-sweep-bundle
make dc-sweep-validate
```

The complete provenance package is in
`runs/2026-07-16-pn-junction-dc-sweep-v0/`, and the byte-identical browser copy
is `viewer/public/data/pn-junction-1d-dc-sweep-v0.field-bundle.json`.

## Accepted independent solver comparison

ChargeTransport.jl 1.8.0 and VoronoiFVM.jl 3.5.0 provide a genuinely separate
discretisation and nonlinear solve. VoronoiFVM unknowns and algebra use its
supported `valuetype=Double64` seam: on an identical 33-node control, Float64
fails current uniformity at `2.493e-3`, while Double64 passes at `3.215e-16`.
Frozen physical parameters remain the declared Float64 constants.

The first 701-node full sweep is retained rejected at
`runs/2026-07-16-charge-transport-v1-rejected/`; five reverse-bias carrier
gates fail, worst `0.0267254` decades. V2 changes only the independent mesh.
Its predeclared -0.5 V screen has zero `1e6 m^-3` floor exclusions and reduces
electron/hole errors to `0.0123502`/`0.00625468` decades on 1,341 nodes. The
subsequent exact 11-state comparison passes 149/149 local, refinement,
precision-mutation, state-set, association, field, terminal, and current-profile
gates without changing the 1 mV, 0.02-decade, 1%, or `1e-6` budgets.

The accepted immutable evidence, including exact sources and lock, solver and
validation logs, structured fields, per-position CSV/SVG error profile, model
audit, report, and verified hashes, is
`runs/2026-07-16-charge-transport-v2-accepted/`.

## Reproduce and inspect

After `make bootstrap`, run:

```sh
uv run python -m physics_visualisations.dc_study generate \
  --study benchmarks/pn-junction-1d-dc-study-v1.json \
  --output-dir runs/2026-07-16-pn-junction-dc-study-v1

uv run python -m physics_visualisations.dc_study validate \
  --study benchmarks/pn-junction-1d-dc-study-v1.json \
  --input runs/2026-07-16-pn-junction-dc-study-v1/study-result.json
```

Each DEVSIM configuration runs serially in a fresh process with one numerical
thread and a 60-second timeout. Full temporary field bundles are reduced to the
frozen raw observables after their byte hashes are recorded. Effective solver
inputs and complete logs are retained. `SHA256SUMS` verifies every generated
artifact kept in each run bundle.
