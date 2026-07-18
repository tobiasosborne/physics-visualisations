# ChargeTransport.jl independent reference lane

## Full-sweep Double64 evidence

The original Float64 v0 record below remains rejected and immutable. A later
Double64 lane pins its independent environment under `v1/` and freezes its
first full 11-state result at
`runs/2026-07-16-charge-transport-v1-rejected/`. Double64 is passed through
ChargeTransport's keyword boundary to VoronoiFVM's supported `valuetype` seam;
the frozen benchmark's physical constants remain their declared Float64
values.

The paired 33-node precision control isolates why this is required: at +0.1 V,
Float64 current nonuniformity is `2.493e-3`, while Double64 is `3.215e-16`
against the unchanged `1e-6` gate. Terminal current differs by only `8.81e-6`
relative. The 701-node Double64 sweep passes positivity, equilibrium-current,
local-conservation, mesh-stability, terminal-current, current-profile, and
potential gates, but is still **rejected**: five reverse-bias carrier-profile
gates fail the `0.02`-decade limit, worst `0.0267254323` decades at -0.5 V.
No accepted independent oracle is claimed from that run.

The separate v2 refinement closes that gate without changing the model or any
threshold. Its 701-to-1,341-node study adds the worst reverse state, and the
1,341-node full sweep passes all 149 machine-readable gates. At -0.5 V the
electron/hole errors fall to `0.0123502`/`0.00625468` decades with zero carrier
floor exclusions; the worst potential error there is `0.213855 mV`. The
accepted, source-complete, hash-verified bundle is
`runs/2026-07-16-charge-transport-v2-accepted/`.

Status: integrated and reproducible, but **not accepted** for
`pn-junction-1d-v0`. The current artifact fails the frozen local conservation
floor and therefore cannot act as a golden oracle yet. See
`output/comparison-report.json` for the useful passing and failing cross-solver
metrics.

## Reproduce

Run from the repository root with one Julia thread:

```sh
julia +1.12.5 --project=references/charge_transport --startup-file=no \
  -e 'using Pkg; Pkg.instantiate()'
JULIA_NUM_THREADS=1 timeout 300s julia +1.12.5 \
  --project=references/charge_transport --startup-file=no \
  references/charge_transport/run_reference.jl
uv run python references/charge_transport/compare_reference.py
julia +1.12.5 --project=references/charge_transport --startup-file=no \
  references/charge_transport/test/runtests.jl
```

The comparison command exits nonzero while any gate fails, after atomically
writing its rejected report. Dependency acquisition requires the network once;
the committed `Manifest.toml` makes subsequent runs network-independent while
the Julia package cache is present.

## Frozen integration

- Julia `1.12.5`.
- ChargeTransport.jl `1.8.0`, release 2026-05-21, commit
  `e2148fe06dd40cee3625607ee24379c53b00d464`, AGPL-3.0.
- VoronoiFVM.jl `3.5.0`, release 2026-07-07, commit
  `3a6a837552919b06b3ab113de82dd4cef36bf1a4`, MIT.
- ExtendableGrids.jl `1.14.2` and JSON3.jl `1.14.3`; exact dependency trees
  and source tree hashes are in `Manifest.toml`.

Primary upstream sources are the
[ChargeTransport repository](https://github.com/WIAS-PDELib/ChargeTransport.jl),
its [v1.8.0 release](https://github.com/WIAS-PDELib/ChargeTransport.jl/releases/tag/v1.8.0),
and the
[VoronoiFVM v3.5.0 release](https://github.com/WIAS-PDELib/VoronoiFVM.jl/releases/tag/v3.5.0).
The adapter was ported from the official `Ex101_PIN.jl` and
`Ex102_PIN_nodal_doping.jl` examples at the pinned ChargeTransport tag; it does
not copy or share DEVSIM discretisation code.

ChargeTransport owns the semiconductor model assembly and delegates the
Voronoi finite-volume discretisation, Scharfetter-Gummel flux, sparse algebra,
and nonlinear solve to VoronoiFVM. Upstream advertises stationary/transient
1D, 2D, and 3D simulations. This lane has only exercised stationary 1D,
Float64 unknowns, Int32 mesh indices, sparse direct algebra, serial execution,
and Linux x86-64. No parallel or cross-platform claim is made.

ChargeTransport's AGPL-3.0 terms are materially different from the primary
Apache-2.0 DEVSIM lane. This reference is deliberately a separate local
process and is not linked into or shipped with the browser. Distribution or
network deployment requires a specific license review; this record is not
legal advice. VoronoiFVM itself is MIT licensed.

## Model and unit seam

Project input, solver parameters, and output remain SI. ChargeTransport's
`Constants` object is populated with the benchmark's exact `q`, `k_B`, and
vacuum permittivity, avoiding its newer default constants. No centimetre
conversion exists in this lane.

The frozen benchmark prescribes intrinsic density but deliberately does not
prescribe a band gap or effective density-of-states pair. The independent
Boltzmann representation therefore uses `Nc = Nv = ni` and `Ec = Ev = 0`.
This gives exactly the same `np = ni^2` closure without inventing unfrozen
silicon parameters. SRH uses `n1 = p1 = ni` and the two frozen lifetimes.
Mobilities, permittivity, abrupt fully ionised doping, temperature, contact
biases, and ideal-ohmic boundaries come directly from the benchmark.

The reference uses its own 141-node mirrored geometric mesh, junction aligned,
with spacing from 2 nm to 50 nm. Nodal fields are comparison-sampled with
piecewise-linear interpolation. Edge currents are obtained through
VoronoiFVM's `integrate_∇TxFlux` on one cut per edge, not by reimplementing the
flux formula. Its left-zero/right-one test-function orientation is negated
once to match the repository's conventional-current `+x` convention.
VoronoiFVM's `nodeflux` reconstruction is intentionally not used as a
conservation oracle because upstream documents possible boundary artifacts.

## Failure semantics and present evidence

Homotopy or non-finite failures abort before output is replaced. A tighter
post-homotopy polish failure is retained as invalid diagnostic output, and all
local gates determine the top-level status. Raw unpolished and polished states
are both preserved. Outputs are written through `.pending` files and renamed
only after construction.

Observed in the current run:

- equilibrium mass-action error: `3.77e-15` (pass);
- built-in-potential analytic error: `5.17e-14 V` (pass);
- equilibrium terminal-current magnitude: `2.576e-10 A/m²` (fail against
  `1e-10 A/m²`);
- forward direct-edge total-current spread: `5.092e-3` relative (fail against
  `1e-6`);
- DEVSIM/ChargeTransport forward terminal-current difference: `4.695e-4`
  relative (pass against 1%);
- forward total-current profile maximum difference: `3.333e-3` relative
  (pass against 1%).

The remaining profile outliers are localised and persisted after stricter
Float64 polishing. They must not be called harmless roundoff without a higher
precision route or upstream diagnosis. The current cross-solver report also
narrowly fails equilibrium potential and electron-density targets. The next
accepted reference milestone must resolve those failures, add independent
mesh/tolerance evidence, and extend this two-state v0 route to the accepted v1
DC sweep. Replacing ChargeTransport requires only reproducing this SI mapping
and machine-readable sample/report boundary; no viewer change is needed.
