# Closed-circuit diode-current transfer

Status: frozen pre-solve contract; production activation blocked, 2026-07-16.

The governing specification is
`benchmarks/pn-junction-closed-circuit-transfer-v0.json`. It closes the cropped
two-terminal diode with explicit full-face contacts, straight leads, four elbow
volumes, two risers, and one return conductor. All project coordinates and
current quantities are SI. This increment defines and tests the evidence seam;
it does not generate a current field or a magnetic result.

## Geometry and orientation

The semiconductor retains the direct-3D symmetry-study geometry:
`x=[0,4] um`, `y,z=[-0.5,0.5] um`, with the p-side anode at `x=0`, the
n-side cathode at `x=4 um`, and the junction at `x=2 um`. Idealized
nonmagnetic conductor volumes make a single oriented cycle:

```text
semiconductor -> cathode contact -> right lead -> right riser
       -> return (-x) -> left riser -> left lead -> anode contact
       -> semiconductor
```

The actual contract names the four elbow volumes separately because a field
cannot change from `+x` to `-y`, from `-y` to `-x`, and back by a discontinuous
project-owned tangent formula. Each straight cross-section and each named
interface has area `1e-12 m^2`. The twelve interface normals follow the cycle;
the required signed flux is

```text
integral(interface, J dot n_forward dA) = I_cycle.
```

The semantic validator proves that all twelve cuboids meet on the declared full
face, that the interface graph is one closed cycle with no missing or duplicate
region, and that both surrounding-air boxes contain the complete conductor.
The two air boxes are later domain-refinement inputs, not current magnetic
evidence.

## Only admissible semiconductor source

Production activation has no 1D, 2D, pending, rejected, or synthetic fallback.
The caller must provide the path and SHA-256 of a complete
`field-bundle-index/v0` from `pn-junction-3d-symmetry-study-v1`. This successor
changes only the direct-3D execution-timeout policy; the transfer source policy
explicitly rejects the retained v0 benchmark identity. Admission
requires all of the following:

- validation status `accepted`, claim level `mesh-refined-3d-symmetry`, and an
  all-passing gate list;
- an existing validation report whose bytes match the report SHA-256 and whose
  status and claim agree with the index;
- a direct 3D mesh in metres and authoritative float64 analysis chunks whose
  lengths, ranges, hashes, field cardinalities, and finite values pass the full
  scalable-bundle validator;
- a non-equilibrium state from the frozen `-0.5 V` through `+0.5 V` set;
- `total_current_density = Jn + Jp`, in `A/m^2`, with Cartesian `x,y,z`
  components, DEVSIM `element-edge` association, basis order zero, and
  `float64-le` analysis values;
- signed anode/cathode terminal totals that separately equal their electron and
  hole components, and accepted terminal-balance, current-uniformity, and
  transverse-component diagnostics.

The DEVSIM contact totals have opposite signs. For this bounded full-face
symmetry case, the admitted oriented scalar is

```text
J_axis  = (J_anode_contact - J_cathode_contact) / 2       [A/m^2]
I_cycle = J_axis * 1e-12                                  [A].
```

The accepted symmetry and current-uniformity gates are load-bearing: they
permit `J_semiconductor=(I_cycle/1e-12)*(1,0,0) A/m^2` for this case only.
This reduction is forbidden for partial contacts or a spatially nonuniform
accepted field. It does not relabel the DEVSIM element-edge samples as an
H(div) field.

## Integration boundary

Gmsh 4.15.2 owns the conformal fragmented tetrahedral geometry and physical
groups. MFEM 4.9 owns a Raviart--Thomas H(div) current field and the mixed
divergence-constrained extension through the contacts, leads, elbows, and
return. MFEM/Hypre owns the finite-element algebra and linear solve. The
project adapter will only map inputs, invoke those supported integrations, and
validate their outputs; it will not implement a current PDE, finite-element
basis, mesh generator, or sparse solver.

The future transfer report must preserve the content hashes of the direct-3D
index, selected state analysis chunk, and conformal Gmsh mesh. It must record
the MFEM version, Raviart--Thomas order, physical tags, solver/residual
definition, signed terminal values, and signed `I_cycle`. Acceptance requires,
independently at every interface:

- current relative error at most `1e-6`;
- exterior normal-flux relative error at most `1e-10`;
- weak current-divergence relative error at most `1e-10`;
- mixed linear relative residual at most `1e-12`.

No interface average may hide a local failure, and the transferred field may
not be normalized or rescaled after the MFEM solve. Coupling an accepted
H(div) current into magnetostatics remains a separate MFEM-supported projection
and validation gate.

The physical result contract is
`schemas/current-transfer-report.schema.json`. Its only accepted identity is
`current-transfer-report/v0`, status `accepted`, claim level
`closed-circuit-current-transfer`, benchmark
`pn-junction-closed-circuit-transfer-v0`, and source kind
`accepted-direct-3d-semiconductor`. Accepted reports require a converged MFEM
solve and an all-passing gate list. The validator independently recomputes the
terminal-to-cycle-current formula, every interface error, the compatibility
metrics, physical-tag identity, required gate observations and thresholds, and
the equality of the report's MFEM and current-field basis orders. At downstream
composition, those report values are also compared with a fresh admission derived
from the exact selected direct-3D state: both terminal currents, all three source
diagnostics, the analysis-chunk hash, axis current density, and cycle current must
match. Internal report arithmetic alone is not source evidence.

The H(div) GridFunction is inseparable from its finite-element topology. Its report
therefore records `topology_reference=mesh.artifact` and the exact owning mesh
SHA-256. A downstream MFEM magnetics index must name that same current field and
mesh as its source, and its solve mesh must have the same path and hash. Any
reassociation to another mesh requires a new, separately accepted conservative
transfer; it cannot be hidden inside bundle composition.

## Synthetic control and activation blocker

`tests/fixtures/closed-circuit-synthetic-1a.json` is content-addressed by the
benchmark. It assigns exactly `1 A` to all twelve oriented interfaces and zero
exterior flux, integrated divergence, and compatibility residual. Its schema
requires `discrete_hdiv_field_generated=false`,
`magnetic_solve_performed=false`, and false values for every diode, magnetic,
and accepted-physics claim. It proves contract wiring and mutation detection
only.

The deterministic geometry prerequisite is now recorded separately at
`runs/2026-07-16-closed-circuit-mesh-seam-v1/` and documented in
`docs/CLOSED_CIRCUIT_MESH.md`. Its Gmsh MSH 2.2 mesh proves stable volume and
surface tags, positive tetrahedra, full interface area, and shared face
ownership for all twelve interfaces. It contains no current values or
finite-element current space and therefore does not change the transfer
activation status.

The remaining activation blocker is an accepted direct-3D full-face symmetry
field-bundle index and validation report. Until that artifact exists and is
supplied with its runtime SHA-256, no production transfer manifest, diode
current-extension field, magnetic solve, combined bundle, or magnetic viewer
layer may be produced.

The canonical production admission commands require the runtime digest and do
not infer a source from `runs/`:

```sh
make current-transfer-admit \
  DIRECT_3D_INDEX=/path/to/direct-3d/index.json \
  DIRECT_3D_INDEX_SHA256=<64-hex-sha256> \
  DIRECT_3D_STATE=forward-0p1V

make current-transfer-validate \
  CURRENT_TRANSFER_REPORT=/path/to/current-transfer-report.json \
  DIRECT_3D_INDEX=/path/to/direct-3d/index.json \
  DIRECT_3D_INDEX_SHA256=<64-hex-sha256> \
  DIRECT_3D_STATE=forward-0p1V
```

The second command freshly admits the exact direct-3D state and passes that
admission into report validation. It therefore checks source-bound terminal
values, diagnostics, state chunk, axis current, and cycle current rather than
performing only internal report arithmetic. These commands do not generate the
MFEM H(div) field; activation still depends on the missing accepted source and
transfer solve.

Focused checks:

```sh
uv run --frozen pytest -q tests/test_current_transfer.py
uv run --frozen ruff check src/physics_visualisations/current_transfer.py tests/test_current_transfer.py
```
