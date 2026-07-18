# Manufactured semiconductor operator verification

Status: production DEVSIM adapter, exact assembly audit, and no-solve probes
implemented, 2026-07-16. The v0 production attempt is retained as rejected
nonconvergence evidence. V1 converged on all three levels but is retained as a
rejected scientific result. Its hash-distinct v2 successor freezes the
correct DEVSIM contact-current orientation and a refinement selected from the
v1 measured orders. Its fresh production run is accepted.

This verification slice closes the specification and audit seams requested by
Gate A and Gate B in `PN_JUNCTION_SCOPE.md`. It does not add a project-owned
PDE discretisation. DEVSIM remains responsible for the Scharfetter--Gummel
flux, finite-volume assembly, nonlinear solve, and native 1D mesh.

The active frozen input is
`benchmarks/semiconductor-manufactured-operators-v2.json`. Its frozen
`evidence_status` records the preregistration state and is not edited after the
solve. The authoritative accepted outcome is the immutable run at
`runs/2026-07-16-semiconductor-manufactured-operators-v2/`. A successful
preflight, Bernoulli expression probe, or RHS assembly audit alone still
cannot be relabelled as an accepted manufactured PDE solve.

The original
`benchmarks/semiconductor-manufactured-operators-v0.json` and its rejected run
at `runs/2026-07-16-semiconductor-manufactured-operators-v0/` remain immutable.
The v0 specification's status strings describe its state when frozen; the
later `execution-failure.json` and captured logs are the authoritative
execution outcome. The v0 semantic JSON digest is
`53361508258886423bccc754c76cda1127135b61e817c3befabc74269faa778c`.
That retained v0 directory also predates the complete run-inventory contract:
its failure record lists `coarse.log` but not the retained child solver input
and log, and it has no `SHA256SUMS`. Those omissions are preserved as rejected
historical evidence, not repaired in place, and the new run validator will not
certify that directory as a complete package.

The v0 coarse solve reached relative error `1.10672e-33` and absolute error
`1.01954e-18` at iteration 3, then relative error `6.41982e-34` and absolute
error `5.42503e-19` at iteration 4. DEVSIM's stopping contract applies the
relative and absolute criteria together. The frozen `1e-20` absolute target
therefore remained below the observed precision floor, and the child reached
50 iterations before returning nonconvergence. V1 changes only that absolute
stopping policy to `1e-18`, for which iteration 4 of the retained trajectory
would first satisfy both stopping criteria. It does not change the `1e-12`
scientific final-relative-error gate or any mesh, field, conservation,
refinement, or adapter acceptance threshold.

The v1 semantic JSON digest is
`7b6046905eec5e90a9b3e2def9354c29d323eb98a4e61b5fd70f082547af7901`.
Its immutable run at
`runs/2026-07-16-semiconductor-manufactured-operators-v1/` converged in 4--5
DEVSIM iterations per level and passed every pairwise-order, assembly, contact
Dirichlet, and local/global continuity-residual gate. It was nevertheless
rejected because the fine electron/hole density errors were
`1.2196314558793212e-4` and `1.1855193141201994e-4` against `1e-4`, the fine
electron/hole current errors were `2.3203075741229824e-2` and
`2.2737397183169597e-2` against `5e-3`, and the adapter's contact mapping
comparison reported `2.0` at all levels. Its complete package reopens as a
verified `rejected` outcome.

V2 changes no equation, material, source, solver stopping policy, field
contract, scientific threshold, or residual definition. Its semantic JSON
digest is
`1b16b8a9086880098f9c11ed7cc07850beee2b793a9f7ad04f703e9d2b725066`;
its file-byte digest is
`f52300cbaf79ff198504c013a675eee7cdf7b9ff8e5713cf99c550ed06231aa9`.
Schemas bind every admitted v0/v1/v2 artifact to its exact benchmark
ID/digest pair; cross-version identities are rejected.

The v2 run completed all three fresh levels and passed 54/54 recomputed gates.
The run inventory, solver-evidence, and validation-report byte digests are,
respectively,
`40f3b8470676fbc885cf9b33813e15aa2b053057e85c8f62639caa22ec1fbde5`,
`4d917df304bd0d699daaf43da8574cdcfca701e3ba511a98cb60fcfa7b4238f6`,
and `3c325707073a353a1b2049c125f390bac6beaa7c2c28d149c3c0259c3dabc805`.

## Analytic case and signs

On `0 <= x <= L`, where `L = 2e-6 m` and `k = 2*pi/L`, the exact fields are

```text
psi = psi_0 + A_psi sin(k x)
n   = n_0 (1 + a_n sin(k x))
p   = p_0 (1 + a_p cos(k x))
E   = -d psi/dx
Jn  = q mu_n (n E + V_T dn/dx)
Jp  = q mu_p (p E - V_T dp/dx)
```

The manufactured Poisson source is `rho = -epsilon d2(psi)/dx2`. The two
continuity charge sources are independently manufactured as

```text
Gn_charge = -d Jn/dx
Gp_charge = -d Jp/dx
```

so the tested stationary operators are `div(Jn) + Gn_charge = 0` and
`div(Jp) + Gp_charge = 0`. These two sources are mathematical forcing terms;
they are not a shared physical generation/recombination law and must never be
presented as one. Exact Dirichlet values for `psi`, `n`, and `p` are frozen at
both contacts. The amplitudes keep both carrier densities strictly positive.

The analytic current-density orientation is positive in `+x`, matching the
edge model's node-0-at-`x_min` to node-1-at-`x_max` orientation. DEVSIM's
contact-current API uses a different normal: positive is from the contact into
the region. Its upstream contact integration calls
`integrateEdgeModelOverNodes(..., 1.0, -1.0)` and assigns the first sign to the
edge head/node 0 and the second to the tail/node 1. Therefore this 1D mesh has

```text
get_contact_current(x_min) = +J_edge[0]  * EdgeCouple[0]
get_contact_current(x_max) = -J_edge[-1] * EdgeCouple[-1]
region-outward boundary current = -get_contact_current
```

V1 incorrectly compared the API values to the last line and necessarily
obtained relative error `2.0`. A direct installed-DEVSIM-2.10 replay recovered
the API relation exactly for both carrier equations. V2 records all four raw
edge/API comparisons, the corresponding analytic boundary current, the
region-outward conversion, and the recomputed mapping error in every level
result. This selection is tied to immutable upstream revision
`9babeb345111560498594b83350bdd4a87c5bf52`; the benchmark records the exact
two source paths and integration rule. The residual map continues to use the
region-outward boundary sign and was already correct; its convention was not
changed to make the API gate pass.

All project-owned validation values and report fields are SI. The specification freezes
the one permitted DEVSIM-native conversion boundary: metres to centimetres,
`m^-3` to `cm^-3`, `m^2/(V*s)` to `cm^2/(V*s)`, `F/m` to `F/cm`, `V/m` to
`V/cm`, `A/m^2` to `A/cm^2`, and `A/m^3` to `A/cm^3`. A future adapter must
use those factors explicitly and export back to SI once. No native-unit field
may enter the validation report. The solver input artifact retains the native
arrays as well as the declared conversion factors so the boundary can be
independently reopened.

## Production adapter and exact assembly audit

`physics_visualisations.manufactured_devsim_adapter` creates a fresh native
DEVSIM line mesh for each of the three levels, samples the frozen analytic
initial fields and forcing terms at DEVSIM-owned nodes, and converts those
arrays exactly once:

```text
PoissonNodeSource = -rho_SI * 1e-6       [C/cm^3]
ElectronNodeSource = Gn_charge_SI * 1e-6 [A/cm^3]
HoleNodeSource = Gp_charge_SI * 1e-6     [A/cm^3]
```

The minus sign on `PoissonNodeSource` is required because DEVSIM assembles
`PotentialEdgeFlux + node_model = 0`, while `PotentialEdgeFlux` is
`epsilon * E = -epsilon grad(psi)`. Electron and hole sources preserve the
frozen `div(J) + G_charge = 0` signs. DEVSIM's supported `simple_dd` package
owns `B(vdiff)` and both Scharfetter--Gummel current models.

The no-solve assembly probe calls `get_matrix_and_rhs(format="csr")` and then
uses the documented equation-number map. It independently reconstructs every
row from exported model data:

```text
bulk edge term   = edge_model * EdgeCouple
bulk source term = node_model * NodeVolume
contact row      = contact_node_model * NodeVolume
assembled RHS    = -equation residual
```

In the pinned 1D API, the probe observes `EdgeCouple=1`; `NodeVolume` is the
half-cell length at each end and the full dual-cell length in the interior,
all in centimetres. Both contact equations replace, rather than augment, the
bulk PDE rows. The input therefore records those rows as Dirichlet constraint
rows. It never reports their zero constraint residual as a local continuity
PDE residual.

Run the bounded coarse assembly probe with no solve:

```sh
uv run --frozen python -m physics_visualisations.manufactured_devsim_adapter \
  assembly-probe \
  --spec benchmarks/semiconductor-manufactured-operators-v2.json \
  --level-id coarse
```

The emitted `manufactured-devsim-input/v0` artifact contains the exact node
coordinates, edges, `EdgeCouple`, `NodeVolume`, native parameters, tabulated
initial/source arrays, model expressions, bulk equation commands, contact
commands, solver options, child command, equation-number maps, reconstructed
residuals, and assembled RHS. Semantic validation recomputes the unit, sign,
source, equation, contact, and solve-status mapping instead of trusting the
JSON shape alone.

The API and integration semantics are pinned to the official
[DEVSIM 2.10 equation/model manual](https://devsim.net/models.html) and
[DEVSIM 2.10 command reference](https://devsim.net/CommandReference.html),
alongside the Apache-2.0 `simple_dd` implementation installed by the exact
Python lock.

Every child result is then reopened before study composition. The validator
checks mesh/field cardinality and orientation, finiteness, exact benchmark and
level identity, the content hash and semantics of `solver-input.json`, and the
path, hash, schema, and reported metrics of both residual maps. An unlisted or
tampered child artifact therefore cannot become study evidence merely because
the child exited zero.

The case uses DEVSIM's native 1D mesh. Gmsh is intentionally absent because
this test asks an operator and dual-volume question on a line, not a physical
group, element orientation, or external-mesh question. The accepted Gmsh seam
is tested separately by the 2D/3D symmetry studies.

V1 and later close the retained-file seam exposed by the v0 rejection. Every new
attempt starts by copying the admitted benchmark bytes to `benchmark.json`.
DEVSIM stdout/stderr is streamed to each child's `solver.log`; the parent
subprocess output remains in `<level-id>.log`; and `solver-input.json` is
retained beside any child result. At either terminal success or terminal
failure, a recursively complete, lexically sorted `SHA256SUMS` inventories
every regular file except itself. A failure record independently hashes every
file that existed before that terminal record was written, including the
benchmark snapshot and any parent/child logs and solver inputs.

The read-only `validate-run` command verifies safe relative paths, ordering,
absence of symbolic links, exact file-set equality, and every hash. It then
reopens the exact benchmark snapshot and all completed child inputs, results,
and residual maps. On success it recomputes the full scientific validation
report. On rejection it verifies the failure schema and complete pre-terminal
artifact map; if solver evidence exists, its recomputed report must remain
rejected. A rejected run containing an accepted report is itself rejected by
the validator. Integrity of a rejected package returns a verified `rejected`
outcome, never an accepted scientific result.

## Bernoulli extremes

The analytic oracle evaluates `B(x) = x/expm1(x)` with 80 decimal digits and
rounds only the result to float64. The no-solve DEVSIM probe constructs one
edge, evaluates the supported expression `B(Argument@n0)`, and deletes the
temporary device. It covers arguments from `-1000` to `+1000`, the
near-zero cancellation regime, an ordinary positive/negative pair, a normal
large-positive result at `700`, and the declared float64 underflow result at
`1000`.

This is an external-library expression check, not a drift-diffusion solve:

```sh
uv run --frozen python -m physics_visualisations.manufactured_verification \
  bernoulli-probe \
  --spec benchmarks/semiconductor-manufactured-operators-v2.json
```

## Local continuity residual map

`dual_cell_continuity_residual_map` consumes solver-owned data only:

- an edge list oriented from node 0 to node 1;
- conventional edge current density in `A/m^2`;
- solver-owned edge-interface measure in `m^2`;
- solver-owned dual-cell volume in `m^3`;
- the already integrated equation node source in `A`; and
- physical outward boundary current in `A`, including contact faces.

For edge flux `F_e = J_e A_e`, the contribution is `+F_e` at edge node 0 and
`-F_e` at edge node 1. The integrated residual and its density are

```text
r_i [A]     = sum(oriented incident F_e) + boundary_i + source_i
r_i/V_i     = node-dual-cell residual density [A/m^3]
```

The map is `node-dual-cell` associated, piecewise constant (`basis_order=0`),
and float64. It is not relabelled as a nodal linear field or an element field.
The helper does no quadrature, source interpolation, current reconstruction,
or mesh discretisation. Those remain solver responsibilities.

The production adapter applies this map to the rows DEVSIM actually assembles.
Interior nodes carry `node_model * NodeVolume`; contact-node sources are zero
in this discrete map because the Dirichlet contact equation replaced the bulk
row. Boundary outward flux is the oriented adjacent DEVSIM edge flux. This
makes the map an audit of the assembled discrete system, not a claim that a
Dirichlet constraint is a physical boundary control-volume equation.

The local relative denominator is the sum of absolute incident flux, source,
and boundary contributions at that node, with the frozen `1e-30 A` floor. The
global denominator is the larger of total absolute boundary current, total
absolute source integrated on bulk PDE rows, and the same floor. Raw
integrated and density maps remain present even when a relative denominator is
small. Contact potential/carrier constraints and DEVSIM terminal-current
orientation are separate mandatory gates.

## Refinement and rejection contract

The active v2 production study has three fresh levels with maximum spacings
`1.25e-8`, `6.25e-9`, and `3.12501e-9 m`. Relative L2 errors use the solver field basis
and physical SI measure:

```text
sqrt(integral((numeric - exact)^2) / integral(exact^2))
```

Every adjacent-pair order is recomputed as
`log(e_coarse/e_fine)/log(h_coarse/h_fine)`. The frozen initial targets are
order `>= 1.8` for potential and densities, order `>= 0.8` for edge currents,
fine relative L2 error `<= 1e-4` for potential/densities and `<= 5e-3` for
currents, maximum local continuity residual `<= 1e-8` relative, and global
continuity residual `<= 1e-10` relative. These thresholds are unchanged.

The v2 levels were fixed before a v2 PDE solve. V1 measured adjacent orders of
`2.006--2.024` for electron density, essentially `2.000` for hole density,
and `1.001--1.003` for both edge currents. Ending near one eighth of the v1
fine spacing predicts the worst current error below `5e-3` with more than a
`1.7` factor under conservative first-order extrapolation. A no-solve DEVSIM
mesh probe showed that the exact `3.125e-9 m` request was exceeded by
`2.89e-18 m` in emitted float coordinates, so the declared fine request uses
a `1e-14 m` guard. It still emits 641 nodes and was selected before any v2
solve; this mesh-API correction is not a scientific threshold relaxation.

`assess_solver_evidence` independently checks the benchmark hash, exact solver
version, convergence/freshness, mesh identities, field units/sign/orientation/
association, finite values, fine errors, every pairwise order, and every local
and global residual. It returns a schema-valid `accepted` or `rejected` report;
malformed and non-finite input produces a deterministic rejected report rather
than a partial success. Tests deliberately mutate units, current orientation,
residual association, basis order, Poisson sign, convergence, refinement
order, cardinality, and finiteness.

To revalidate future solver evidence while retaining a rejected report:

```sh
set +e
uv run --frozen python -m physics_visualisations.manufactured_verification \
  validate \
  --spec benchmarks/semiconductor-manufactured-operators-v2.json \
  --evidence runs/<dated-manufactured-run>/solver-evidence.json \
  > runs/<dated-manufactured-run>/validation-report.json
status=$?
set -e
exit "$status"
```

## Accepted evidence and bounded reproduction

Run the pure-function/schema preflight with:

```sh
uv run --frozen python -m physics_visualisations.manufactured_verification \
  preflight \
  --spec benchmarks/semiconductor-manufactured-operators-v2.json
```

The accepted v2 production command requires the exact current specification
digest as a separate admission argument, launches each
mesh level in a fresh bounded child process, and stops on the first timeout,
nonzero exit, malformed result, failed adapter gate, or failed scientific
gate. A rejected execution writes a schema-valid failure record and cannot
emit accepted study evidence.

```sh
uv run --frozen python -m physics_visualisations.manufactured_devsim_adapter \
  run \
  --spec benchmarks/semiconductor-manufactured-operators-v2.json \
  --output-dir runs/2026-07-16-semiconductor-manufactured-operators-v2 \
  --admit-benchmark-sha256 1b16b8a9086880098f9c11ed7cc07850beee2b793a9f7ad04f703e9d2b725066
```

The exact current digest should be substituted literally in a recorded run
command. The adapter freezes a `90 s` timeout per fresh level and `300 s` for
the declared study envelope; it does not overwrite a non-empty output
directory.

The recorded production invocation completed in `6.96 s` wall time with
`43,688 KiB` maximum resident set size. The independent reopening command
completed in `1.36 s` with `32,384 KiB` maximum resident set size. The three
levels contain 161, 321, and 641 nodes. Fine relative L2 errors are
`6.252942173590836e-7` for potential,
`1.9031053062237402e-6`/`1.8522089111944314e-6` for electron/hole density,
and `2.899873234289302e-3`/`2.8417240527707998e-3` for electron/hole current.
Observed adjacent orders are `2.00005--2.00037` for node fields and
`1.00001--1.00005` for edge currents. All four terminal-current replay errors
are exactly zero at every level. The worst assembled-RHS relative difference
is `1.1062880682579341e-16`; the worst local and global continuity residuals
are `2.1053810468431062e-16` and `2.255273984566659e-16`, respectively.

Independently reopen either terminal outcome without modifying it:

```sh
uv run --frozen python -m physics_visualisations.manufactured_devsim_adapter \
  validate-run \
  --spec benchmarks/semiconductor-manufactured-operators-v2.json \
  --run-dir runs/2026-07-16-semiconductor-manufactured-operators-v2
```

The command exits zero for a structurally and numerically verified package;
its JSON `outcome` remains `rejected` for a valid failure package and is
`accepted` only when there is no failure record and the independently
recomputed scientific report passes every frozen gate.

The bounded v2 API and numerical risks are now resolved by that accepted run:
all levels converged, every post-solve four-record `get_contact_current`
replay passed, the assembled RHS was independently reconstructed, and all
L2/order/conservation gates passed without threshold changes. This remains an
artificial manufactured-source operator verification, not evidence that a
physical diode model, 3D discretisation, or self-field is accepted.

One API-lifetime caveat remains explicit: DEVSIM documents equation numbers as
valid during equation assembly/solve. The pinned 2.10 no-solve probe first
forces assembly with `get_matrix_and_rhs` and only then obtains the exact row
map; calling `get_equation_numbers` before that assembly was deliberately not
admitted. The production child repeats the row-map audit after the solve. If a
future DEVSIM build changes that lifetime or mapping, the adapter stops at the
RHS audit rather than assuming variable-major row order.
