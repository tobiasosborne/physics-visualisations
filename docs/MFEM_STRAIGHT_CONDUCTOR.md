# MFEM periodic straight-conductor analytic seam

Status: v0 retained as immutable diagnostic-only/rejected-contract evidence;
hash-distinct compatible-observable v1 contract and inexact read-only observer
remain frozen and unsolved. A separate one-configuration conformal mesh/API D0
is accepted without creating a field or solve; it makes an exact observer
successor eligible but does not implement or execute one, 2026-07-16.

The mesh-only evidence and exact boundary of that claim are documented in
`docs/MFEM_STRAIGHT_CONDUCTOR_MESH_D0.md`.

## Why v0 cannot be an acceptance artifact

The v0 files remain byte-for-byte governed by
`benchmarks/mfem-straight-conductor-v0.json` and the already pinned adapter
image. They are useful API-integration and future root-cause evidence, but two
of their declared observations have invalid finite-element associations:

- `FieldCrossSectionCurrent` point-samples the normal component of `J` from a
  Nedelec `H(curl)` GridFunction. Normal trace is not the conforming degree of
  freedom of that space, so the resulting midpoint sum is diagnostic only.
- `AmpereCurrent` evaluates recovered `H` at off-mesh circle points and applies
  a project-owned line quadrature. Element selection and trace ambiguity can
  dominate that value; quadrature refinement does not repair the association.

No v0 solve has been run, and no v0 result may satisfy the straight-conductor
analytic gate. The v0 benchmark, schema, Python module, C++ source, Dockerfile,
image pin, and tests were not weakened or rewritten. The v1 contract records
their exact benchmark and source hashes before replacing only the inadmissible
acceptance path.

## V1 compatible-observable successor

The successor is `benchmarks/mfem-straight-conductor-v1.json`. It retains the
same finite periodic coaxial source, MFEM 4.9 revision, finite-radius analytic
field, `2%` current error, `1%` magnetic error and refinement budgets, and
`1e-10` algebraic residual budgets. It changes the mesh and observation
contract rather than relaxing a threshold.

Gmsh OCC must fragment the radial source regions, the two analytic-shell
cylinders, and eight internal observation surfaces before tetrahedral meshing.
The translated axial faces must be node matched and then topologically
identified by MFEM before Tesla assembly. Every selected observation face has
exactly two owners in the same radial region, is absent from the MFEM boundary,
has a declared positive normal, and is used once.

Four current disks are placed at distinct axial positions so their CAD faces
cannot overlap. The accepted current functional is

```text
flux through conformal disk of MFEM discrete curl(H)
H: Nedelec H(curl) -> curl(H): Raviart-Thomas H(div))
```

The expected flux is the exact finite-radius enclosed current at disk radii
`0.075`, `0.15`, `0.25`, and `0.35 m`. In particular, the exterior disk has
zero expected current and uses the declared `1 A` source scale as its error
denominator; no near-zero relative denominator is inferred.

Four disjoint meridional rectangles at `y=0` observe `B` through its conformal
Raviart--Thomas face flux. They lie strictly inside the inner profile,
source-free gap, return profile, and exterior. Their independent oracle is

```text
Phi_B = Delta-z * integral[r0,r1] mu0 I_enclosed(r)/(2 pi r) dr
```

evaluated by mpmath at 80 decimal digits with explicit breakpoints at the
finite conductor radii. The source-free patch is also checked against its
closed logarithmic form, and the exterior zero-flux patch uses the explicit
characteristic scale `mu0 I Delta-z/(2 pi)`. Complete-cell and conformal-gap-
shell `B` L2 errors provide element-volume observations independent of the
face fluxes. No singular line-current approximation or pointwise `A` oracle is
used.

The retained `H` must reproduce the MFEM mass-recovery system
`M_H H = F_H(mu^-1 B)` within `1e-10`, with iterations, exhaustion and solver
status recorded. Current flux uses discrete `curl(H)` in `H(div)`; it never
samples normal `J` from `H(curl)`. Both current and B face fluxes are repeated
at the frozen higher quadrature order without rescaling.

As in the annular v7 discriminator, an RHS comparison is conditional rather
than silently folded into the baseline. It activates only if conformal
`curl(H)` current fails `2%` while topology, H recovery, primary residual,
`div(B)`, B flux, and B volume gates pass. On the identical mesh it compares
the retained callback/Riesz/projector/mass-dual path with an analytic H(curl)
source potential passed through MFEM discrete curl to H(div) and an MFEM mixed
mass-dual RHS. It permits no rescaling or threshold relaxation and is not part
of the current no-solve implementation.

The future convergence package contains seven unique solves. A three-level
whole-mesh study refines source, air, and observations together; a separate
three-level air-mesh study holds source and observation resolution fixed; and
only then does a three-level air-domain study enlarge the transverse box at
fixed physical mesh sizes. The `mesh-fine` artifact is the content-addressed
fine/large endpoint shared by all three studies, not a silently repeated run.

The new C++ file
`magnetics/straight_conductor_v1_observer.cpp` is deliberately read-only. It
loads a future mesh plus `H` and `B`, replays the `H` mass recovery, constructs
MFEM discrete `curl(H)`, audits face ownership/orientation, and computes only
face-flux and element-volume functionals. It contains no Tesla solve, mesh
generation, `FindPoints`, field repair, or release-acceptance operation.

Run the no-build/no-mesh/no-solve contract check with:

```sh
uv run --frozen python -m physics_visualisations.mfem_straight_conductor_v1 \
  preflight \
  --benchmark benchmarks/mfem-straight-conductor-v1.json
```

A passing preflight means only that the schema, hashes, study isolation,
read-only source tokens, and analytic oracle are internally consistent. It
reports `release_acceptance=false`. There is intentionally no v1 `generate`
command.

The observer build is not acceptance-eligible. Root-cause work on the annular
v7 D0 audit showed that Tesla forms its H-recovery right-hand side with an
`H(div)`-to-`H(curl)` mixed mass form using an explicit integration rule. This
v1 observer instead re-evaluates B through a grid-function coefficient in a
linear form with default quadrature. Those expressions are continuum-equivalent
but are not an exact replay of Tesla's stored discrete system. A hash-distinct
observer successor must use Tesla's exact mixed form before any straight-wire
field is admitted; the current image proves only the read-only build/API seam.

The v1 observer is frozen as image
`sha256:b8be2efac6d8f9349266082f3e0346128542021e12a3c1e8f927de0d016fddc8`.
The in-image executable SHA-256 is
`4a42dd957591238684c15156c990bd3cdf9074d4112544d693e42560250a0a2f`.
Its container-native describe probe reports MFEM 4.9.0, float64, and no solve,
mesh-generation, or rescaling capability. This advances only the read-only
observation boundary. The separate D0 now admits one coarse conformal
mesh/topology configuration; the exact observer and seven governed Tesla
solves remain future admissions.
BuildKit provenance attestations are disabled for this local image target;
otherwise the attestation manifest changes the inspected image ID on an
unchanged cached rebuild. The source, config, and layer content were identical,
but the manifest-list identity was not. Two consecutive
`--provenance=false` rebuilds reproduced the frozen image ID above.
The checksummed, schema-validated build record is retained at
`runs/2026-07-16-mfem-straight-conductor-v1-observer/`.

The successor mesh prerequisite is now independently admitted by the D0 run
at `runs/2026-07-16-mfem-straight-conductor-v1-mesh-d0/`. That run proves the
eight internal face-owner sets and MFEM periodic boundary semantics only. It
does not run this observer or Tesla, and preserves every predecessor byte.

The first extending-image build correctly failed before producing an image
because the MFEM miniapp-common header directory was absent from the compile
include path. The Dockerfile now declares that exact installed include path;
the failed build is API-integration evidence and made no solver artifact.
That exposed a second packaging boundary: the base image retained Tesla source
but not `electromagnetics.hpp`. The extension now retrieves the same pinned MFEM
archive, verifies its already-frozen SHA-256, and extracts only that upstream
header before compiling. It does not fetch a different revision.
The corrected extension compiled successfully and is frozen as image
`sha256:478beb5a4a5661c9cf5c9226b19908666f94d167829e93ce438f693cbc3554a0`;
its runtime `--help` probe passed without creating a mesh or field.

This seam is the straight-conductor half of the analytic magnetics gate. It is
deliberately separate from `mfem-annular-loop-v6` and from the closed diode
circuit. No result from this seam may be labelled a diode self-field.

## Immutable v0 finite analytic construction

The benchmark is `benchmarks/mfem-straight-conductor-v0.json`. Its finite
computational domain is a square transverse box and a length-`0.4 m` axial
cell. MFEM identifies the `z-min` and `z-max` mesh vertices with
`Mesh::CreatePeriodicVertexMapping` and `Mesh::MakePeriodic`; after that
identification, duplicate axial boundary elements are removed. The only
physical computational boundary is the four-face transverse box, where the
tangential vector potential is zero.

The source has a regular solid inner conductor carrying `+1 A` and a coaxial
annular return carrying `-1 A`. Both smooth radial profiles are independent of
`z`. Their exact cross-section integrals cancel, so the periodic cell contains
no source endpoint and no net through-current. This is a topologically closed
analytic source, not an assertion that a finite open wire is magnetostatically
admissible.

For radius `r`, the exact enclosed current is

```text
0 <= r < a:  I [1 - (1-r^2/a^2)^3]
a <= r <= b: I
b < r < c:   I [1 - 3u^2 + 2u^3], u=(r^2-b^2)/(c^2-b^2)
r >= c:      0
```

and `B_phi = mu0 I_enclosed/(2 pi r)`, with the regular limiting value
`B(0)=0`. The primary analytic field comparison is an integral `L2` functional
over `0.12 m <= r <= 0.18 m`, strictly away from the axis and both source
interfaces. Ampere circles separately sample the inner profile, source-free
gap, return profile, and exterior. Periodicity removes axial end effects by
definition; the benchmark does not fit or estimate a finite-wire correction.

## Historical v0 MFEM ownership and declared gates

MFEM 4.9 at commit
`d9d6526cc1749980a2ba1da16e2c1ca1e07d82ec` owns the Cartesian hexahedral
mesh, periodic topology, Nedelec `H(curl)` vector potential, Raviart--Thomas
`H(div)` flux density, callback mass-Riesz source representation, upstream
`DivergenceFreeProjector`, curl-curl operator, Hypre AMS preconditioner, PCG
solve, and field recovery. Project code owns only the frozen input, adapter
calls, analytic callbacks, artifact format, and independently recomputed
diagnostics.

The v0 contract originally declared six configurations: three fixed-domain
mesh levels and three fixed-cell-width transverse-domain levels. Per-run gates
cover
callback and projected `+I/-I` currents, net current, mass-Riesz and primary
residuals, source compatibility, weak source divergence, `div(B)`, analytic
shell error, natural Ampere circulations, quadrature refinement, and the
gradient-nullspace orthogonality of the solver-selected `A` representative.
Successive mesh and domain observable changes were required to be at most
`1%`. Those declarations are preserved for diagnosis but cannot accept v0
because its current and Ampere observations have the wrong association.

The gauge diagnostic does not turn `A` into a physical observable. It verifies
that the zero-start PCG representative is algebraically orthogonal to the
discrete H1-gradient nullspace after essential transverse-boundary degrees of
freedom are removed. No pointwise analytic `A` comparison is permitted.

## Historical v0 build sequence (diagnostic reproduction only)

The existing pinned MFEM image is a build input. The extending Dockerfile is
new because the active base image does not contain the new adapter binary. The
derived image ID is now frozen in the benchmark; preflight must verify that
exact local image before any solve.

The following records how the immutable v0 image was produced. Do not use it as
the production analytic gate. If diagnostic reproduction is later authorized,
it remains serial and must wait until resource-heavy direct-3D work releases
the compute lane:

```sh
uv run --frozen python -m physics_visualisations.mfem_straight_conductor \
  preflight \
  --benchmark benchmarks/mfem-straight-conductor-v0.json

docker build \
  --file magnetics/Dockerfile.mfem-straight-conductor \
  --build-arg MFEM_BASE_IMAGE=physics-visualisations-mfem:4.9 \
  --build-arg MFEM_BASE_IMAGE_ID=sha256:2255cb24d160aa61ade1e305a3ba1cba965a86c3ae044169e154c09d4130c5f5 \
  --build-arg ADAPTER_SOURCE_SHA256=957612fe4c714d9a33163a3339ab89c42b176f365c54e7aaea98a2c30d3070d7 \
  --tag physics-visualisations-mfem-straight-conductor:4.9-v0 \
  .

docker image inspect \
  physics-visualisations-mfem-straight-conductor:4.9-v0
```

The resulting exact `Id` is frozen in `dependency.adapter.image_id`. That
intentional edit changes the benchmark hash but does not require rebuilding:
the image label binds the adapter source and exact base-image ID, while the
final benchmark binds the resulting adapter-image ID. Then run:

```sh
uv run --frozen python -m physics_visualisations.mfem_straight_conductor \
  preflight \
  --benchmark benchmarks/mfem-straight-conductor-v0.json

uv run --frozen python -m physics_visualisations.mfem_straight_conductor \
  generate \
  --benchmark benchmarks/mfem-straight-conductor-v0.json \
  --output-dir runs/2026-07-16-mfem-straight-conductor-v0

uv run --frozen python -m physics_visualisations.mfem_straight_conductor \
  validate \
  --benchmark benchmarks/mfem-straight-conductor-v0.json \
  --input runs/2026-07-16-mfem-straight-conductor-v0/study-result.json
```

Generation is serial, uses one MPI rank and one thread, and enforces a
`600 s` timeout per configuration. Timeout, nonzero exit, or missing output
produces deterministic checksummed rejected evidence and stops the study.

## V1 stop conditions and unrun risks

The following are execution risks, not accepted findings. They block creation
of a v1 solve command:

- the frozen read-only observer has a reproducible pinned image and passing
  `--describe` probe, but its H-recovery replay is inexact and no native
  observation artifact exists;
- mesh D0 proves the eight internal surfaces, three radial material
  attributes, and periodic face pairing on one coarse configuration. It does
  not yet add the complete analytic-shell/full-study mesh policy required by
  the seven-level solve package;
- no producer image binds the conformal mesh recipe, unchanged Tesla source
  path, observer executable, and exact H/B artifacts;
- no per-configuration compatible observation, whole-mesh refinement,
  air-mesh refinement, or air-domain refinement has run;

The following older v0 risks are retained only for its diagnostic record:

- `RemoveInternalBoundaries` must leave only the four transverse faces after
  periodic identification, and the emitted metrics make that topology
  observable;
- Tesla's upstream source projector represents the smooth callback in
  `H(curl)` even though physical current closure is naturally diagnosed by
  flux and weak-divergence functionals; the frozen current and compatibility
  gates decide whether that seam is adequate;
- gauge orthogonality is expected from the compatible, zero-start singular
  solve but has not been measured on this periodic topology;
- no analytic, mesh, domain, Ampere, current, `div(B)`, or gauge gate has run.

The periodic API and compatible finite-element choices follow the pinned MFEM
4.9 documentation: [periodic mesh API](https://docs.mfem.org/4.9/classmfem_1_1Mesh.html),
[Tesla source](https://docs.mfem.org/4.9/tesla_8cpp_source.html), and
[MFEM coefficient/error integration](https://docs.mfem.org/4.9/coefficient_8hpp.html).
