# MFEM annular-loop v7 D0/D1 discriminator

Status: contract and read-only adapter source complete; the adapter image was
built successfully as
`sha256:2a903046af621bcbd41535e38119271d24869151f5f374223eaabf9f56453a82`;
D0 and D1 have not been executed, 2026-07-16.

## Why v7 exists

The immutable v6 study is rejected. Its compatible source chain and algebraic
gates passed, but all six old Ampere-contour gates failed and the fine
axis-segment magnetic observables failed their analytic and convergence gates.
The failure is not monotone with source refinement:

- source Riesz callback relative L2 error decreases from `42.18%` through
  `24.29%` to `12.27%`;
- projector change decreases from `2.22e-4` through `4.39e-5` to `5.13e-6`;
- Ampere error changes from `8.11%` through `4.77%` to `14.08%`;
- the fine and air-large `mesh.mesh`, `H.gf`, `B.gf`, and `metrics.json` files
  are byte-identical;
- their old `z=0` and `z=0.1` axis values are both
  `2.418293442365321e-6 T`, while the independent point oracles are
  `2.502275859939963e-6 T` and `2.006965810887658e-6 T`.

The source refinement changed the annular source mesh while holding the air
target at `0.10 m`. Every failed observable is sampled in that air region.
V7 therefore discriminates association/path sampling from field recovery and
source/RHS error before another convergence study is allowed. It does not
relabel v6 or weaken a gate.

The frozen contract is
`benchmarks/mfem-annular-loop-v7-discriminator.json`. All twenty-one v6
acceptance entries are copied byte-for-byte by semantic value. The only new
numeric threshold is the H-recovery algebraic relative residual, `1e-10`.

## D0 — reopen existing evidence

D0 is diagnostic-only. The dedicated C++ program reopens only the existing v6
fine and air-large MFEM mesh/H/B files. It performs no Gmsh operation, no
Tesla/curl-curl solve, no field projection, no rescaling, and no acceptance.
For the three old axis paths and the old rectangular Ampere contour it records:

- the containing MFEM element ID and element diameter for every sample;
- the unique element count for each complete path;
- the functional's sensitivity to symmetric `1e-8`, `1e-6`, and `1e-4 m`
  transverse offsets;
- an independently assembled residual and deterministic PCG replay for the
  H recovery relation `M_H H = F_H(mu^-1 B)`;
- exact fine/air-large byte identity.

The report schema has only `diagnostic-only-no-acceptance`. It cannot express
`accepted`. Old raw point vectors and the v6 `axial_segment_average_Bz_t`
field are not admitted by any v7 report schema.

## D1 — one conformal compatible-flux case

D1 is frozen but not generated or solved. It uses exactly the v6 fine source
case: source target `0.01 m`, air target `0.10 m`, air radius `1.6 m`, first
order Nedelec/Raviart--Thomas spaces, and the unchanged v6 source and Tesla
solver path. The only mesh addition is local `0.0025 m` refinement around the
following conformal internal surfaces:

- `SourceCrossSection`: `y=0`, `x in [0.2,0.3] m`,
  `z in [-0.05,0.05] m`, positive normal `+y`;
- three radius-`0.01 m` disks normal to `+z`, centred at
  `(0,0,0)`, `(0,0,0.1)`, and `(0,0,0.2) m`.

Gmsh OCC fragmentation must create those surfaces before tetrahedral meshing.
Every selected surface face must have exactly two volume owners. The source
section must have source on both sides; each observation disk must have air on
both sides. None may appear in MFEM's boundary-element list. Faces are used
once and oriented by the dot product of their geometric normal with the
declared positive normal. Zero, duplicate, singly-owned, misoriented, or
wrong-region faces are fatal.

D1 replaces the old functionals:

- Ampere current is the compatible internal-face flux of MFEM's discrete
  `curl(H)` Raviart--Thomas H(div) field through `SourceCrossSection`;
- each magnetic observable is Tesla's discrete-curl H(div) `B` flux through a
  conformal disk, divided by the disk's exact CAD area;
- the independent oracle is the same compact annular volume current integrated
  with 80-decimal-digit `mpmath` complete elliptic integrals and then
  area-averaged over the identical disk. Its zero-radius branch is exactly the
  v6 on-axis Biot--Savart oracle.

No value is normalized or rescaled. A D1 pass means only that the unchanged
`2%` Ampere and `1%` analytic-B budgets, the inherited single-case gates, mesh
ownership/orientation, and H-recovery evidence passed. It permits a later,
separate source/near-field/air-domain convergence study; it is not a release
acceptance artifact.

## Conditional D2

D2 is contract-only and has no producer. It may activate only if D1's
conformal Ampere error exceeds `2%` while H recovery, topology, source, linear,
divergence, and disk-oracle gates pass. On the exact same mesh and without
rescaling, it would compare:

1. the v6 callback-Riesz/projector/mass-dual source RHS; and
2. an analytic H(curl) source potential, MFEM discrete curl to H(div), then a
   mixed-mass-dual RHS.

Source, near-field, and air-domain refinement remain separate later studies.
D2 is not authorized or executed by the present work.

## Commands and current stop boundary

The command completed for this contract is network-, container-, mesh-, and
solver-free:

```sh
uv run --frozen python -m physics_visualisations.mfem_annular_v7_discriminator \
  preflight \
  --benchmark benchmarks/mfem-annular-loop-v7-discriminator.json
```

The exact next command is a build only. It must be run after independently
checking that `physics-visualisations-mfem:4.9` still resolves to image ID
`sha256:2255cb24d160aa61ade1e305a3ba1cba965a86c3ae044169e154c09d4130c5f5`:

```sh
docker build --network=none \
  --file magnetics/Dockerfile.mfem-v7-discriminator \
  --build-arg MFEM_BASE_IMAGE=physics-visualisations-mfem:4.9 \
  --build-arg MFEM_BASE_IMAGE_ID=sha256:2255cb24d160aa61ade1e305a3ba1cba965a86c3ae044169e154c09d4130c5f5 \
  --build-arg ADAPTER_SOURCE_SHA256=8e9c2ccb6858c4ec297fc0088fc4f5e39a61dd9fe6a2fbdb4f59b09d9a9150a7 \
  --tag physics-visualisations-mfem-annular-v7-discriminator:contract-v0 \
  .
```

Do not run D1 after that build. First run and review D0 with the container-native
command frozen in the benchmark:

```sh
uv run --frozen python -m physics_visualisations.mfem_annular_v7_discriminator \
  run-d0-container \
  --benchmark benchmarks/mfem-annular-loop-v7-discriminator.json \
  --image-tag physics-visualisations-mfem-annular-v7-discriminator:contract-v0 \
  --expected-image-id sha256:2a903046af621bcbd41535e38119271d24869151f5f374223eaabf9f56453a82 \
  --container-executable /opt/mfem-v4.9/bin/mfem-annular-v7-discriminator \
  --output-dir runs/<date>-mfem-annular-loop-v7-d0
```

This command first resolves the exact tag and rejects any image-ID mismatch.
It then streams the actual in-image executable bytes through the host SHA-256
implementation, runs capability description and both D0 artifact audits by
immutable image ID, disables networking, mounts the repository read-only, and
mounts only a fresh output directory writable. The report records the tag,
image ID, in-container executable path, and executable-byte SHA-256.

`run-d0 --executable /absolute/host/path` remains available for a deliberately
host-native run. Its report is explicitly labelled `host-executable`, records
the resolved file path and the SHA-256 of the exact invoked file before and
after execution, and leaves both image fields null. It makes no claim about a
container image or about a binary hidden behind a wrapper.

## Remaining build/API/oracle risks

- The new C++ source compiled successfully against the pinned MFEM 4.9 image,
  but serial `GridFunction` loading, `FindPoints`, internal face
  transformations, discrete-curl assembly, and the H-recovery mass-form path
  remain runtime-unproved until the bounded D0 command is executed and reviewed.
- The reassembled H-recovery functional must be compared directly with the
  pinned Tesla implementation during build review. A mismatch is a failed
  diagnostic contract, not permission to change the `1e-10` threshold.
- Gmsh preservation of four embedded physical surfaces through OCC fragments,
  MSH import, and MFEM's internal-face ownership/orientation APIs is unproved.
  A topology-only D1 mesh audit must precede the one Tesla solve.
- The elliptic-integral disk oracle has an exact zero-radius regression and
  strict source-exclusion guard. Its finite-radius 80-digit values still need
  an independent direct Biot--Savart volume-quadrature cross-check before D1
  execution.
- The D1 local refinement `0.0025 m` and disk radius `0.01 m` are frozen
  discriminator geometry, not a convergence claim. Passing D1 cannot replace
  the deferred refinement studies.
