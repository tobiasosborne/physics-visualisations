# MFEM authoritative-field browser sampling

Status: governed adapter, runner, schemas, independent binary validator, and
fail-closed viewer consumer are implemented; no adapter image was built, no MFEM
field was loaded, and no production sampling bundle exists, 2026-07-16.

This seam makes an accepted MFEM magnetics result loadable by a browser without
pretending that Nedelec H(curl) or Raviart--Thomas H(div) degrees of freedom are
nodal vectors. The native MFEM mesh, `A` GridFunction, and `B` GridFunction stay
authoritative and content-addressed. The browser derivative samples each vector
inside each tetrahedron at the reference-element barycentre with MFEM's own
`GridFunction::GetVectorValue` API.

The frozen contract is
`benchmarks/mfem-viewer-sampling-v0.json`. It deliberately says
`contract-only-no-producer-output`. The compiled adapter source is
`magnetics/viewer_sampling_adapter.cpp`; orchestration and independent binary
checks are in `src/physics_visualisations/mfem_viewer_sampling.py`.

## Data meaning

The seam emits separate mesh and field payloads:

| Artifact | Type and shape | Association | Meaning |
| --- | --- | --- | --- |
| `mesh.positions.f64le` | float64 `[nodes,3]` | node | SI mesh coordinates used to reconstruct analysis probe positions |
| `mesh.positions.f32le` | float32 `[nodes,3]` | node | exact float32 render copy of those SI coordinates |
| `mesh.tetrahedra.u32le` | uint32 `[cells,4]` | cell | original serial-MFEM tetrahedron connectivity |
| `mesh.attributes.u32le` | uint32 `[cells]` | cell | original positive MFEM volume attribute |
| `mesh.cell-centers.f64le` | float64 `[cells,3]` | cell | SI position of each element-interior analysis probe |
| `A.cells.f64le`, `B.cells.f64le` | float64 `[cells,3]` | cell | MFEM-evaluated analysis/probe values |
| `A.cells.f32le`, `B.cells.f32le` | float32 `[cells,3]` | cell | exact render-only casts of the float64 values |

Every binary is tightly packed, row-major, little-endian, and separately
SHA-256 addressed. The final index binds the combined index, accepted magnetics
index, magnetics validation report, transferred-current report and field,
selected state and bias, native mesh topology, native A/B bytes, MFEM build,
analysis values, and render values.

The coordinate frame remains right-handed Cartesian SI with `x,y,z` axes and
origin `[0,0,0] m`. The Python validator recomputes array byte cardinality,
tetrahedron node bounds and uniqueness, positive cell attributes, arithmetic
cell centres, every float32 cast, and the measured error metrics. Position
conversion is limited to `1e-7 m` max absolute error. Field conversion is
limited to `1e-6` times the global maximum absolute float64 component, with the
frozen zero-field denominator floor.

Cell samples are a piecewise-constant presentation/probe derivative. They do
not replace the native finite-element function and do not claim continuity that
the source FE space does not own. In particular, the adapter performs no
projection, vertex averaging, interpolation between cell centres, smoothing,
renormalisation, or solve.

## Admission and failure semantics

Production preparation first calls the existing full combined-bundle
revalidator. This proves that the magnetics index is accepted as a
`closed-circuit-diode-self-field` and is bound through the physical H(div)
current transfer to the exact selected direct-3D semiconductor state. A caller
cannot activate sampling from an analytic loop, rejected study, synthetic 1 A
control, detached GridFunction, or arbitrary hash-consistent JSON file.

The adapter runs once, serially, with one thread, no network, a read-only source
mount, and a 600-second process timeout. Timeout, nonzero exit, missing output,
non-finite data, malformed topology, metadata mismatch, or a failed conversion
gate writes `failure.json` and a sorted `SHA256SUMS`. The accepted sampling
index is removed and `accepted_bundle_emitted=false` is load-bearing.

The output index has claim level
`sampling-and-float-conversion-integrity-only`. It cannot upgrade or replace the
upstream physics validation report.

Focused tests may bypass external source admission only to exercise binary
mutations in a temporary directory. Those indexes are forced to
`synthetic-control-only` with claim
`no-physics-synthetic-sampling-control`; the production validator rejects that
status.

## Field-line boundary

No field-line or streamline artifact exists in this contract. Both the contract
and bundle schemas require `field_lines_available=false`, forbid renderer
repair, and state `streamline_generation=forbidden-no-validated-integrator`.
Adding streamlines later requires a separately governed compatible integration
path with element-location, cross-element trace, termination, and numeric
oracle tests. Connecting cell-centre arrows into plausible curves is forbidden.

## Activation steps

Do not run these steps until an accepted production combined index exists. All
upstream indexes and payloads must already be below one relocatable artifact
root, and the sampling request/index must be written at that root.

1. Confirm the installed MFEM parent tag has the exact frozen ID:

   ```sh
   docker image inspect physics-visualisations-mfem:4.9 \
     --format '{{.Id}}'
   # required:
   # sha256:2255cb24d160aa61ade1e305a3ba1cba965a86c3ae044169e154c09d4130c5f5
   ```

2. Build the sampler image from the pinned source hash. This is an explicit
   activation action and was not performed while implementing the seam:

   ```sh
   ADAPTER_SHA256=$(sha256sum magnetics/viewer_sampling_adapter.cpp | cut -d' ' -f1)
   test "$ADAPTER_SHA256" = \
     61ffeae0a469d0602bb883e62ed6e341575a8db3f82e32cfb2a6612f44253e67

   docker build \
     --file magnetics/Dockerfile.mfem-viewer-sampler \
     --build-arg MFEM_BASE_IMAGE=physics-visualisations-mfem:4.9 \
     --build-arg MFEM_BASE_IMAGE_ID=sha256:2255cb24d160aa61ade1e305a3ba1cba965a86c3ae044169e154c09d4130c5f5 \
     --build-arg ADAPTER_SOURCE_SHA256="$ADAPTER_SHA256" \
     --tag physics-visualisations-mfem-viewer-sampler:4.9-v0 \
     .
   ```

3. Inspect the resulting immutable image, labels, compiled adapter description,
   and executable hash without loading field data:

   ```sh
   uv run --frozen python -m physics_visualisations.mfem_viewer_sampling \
     preflight-image \
     --image-tag physics-visualisations-mfem-viewer-sampler:4.9-v0
   ```

4. Prepare and run through the Python API. The caller must provide the exact
   combined-index digest rather than allowing it to be inferred:

   ```python
   from pathlib import Path
   from physics_visualisations.mfem_viewer_sampling import (
       inspect_sampler_image,
       prepare_sampling_request,
       run_sampling_container,
   )

   root = Path("/absolute/path/to/relocatable-combined-artifact-root")
   combined = root / "combined-field-bundle-index.json"
   image_tag = "physics-visualisations-mfem-viewer-sampler:4.9-v0"
   image = inspect_sampler_image(image_tag)

   request = prepare_sampling_request(
       root / "mfem-viewer-sampling-request.json",
       artifact_root=root,
       combined_index_path=combined,
       combined_index_sha256="<caller-computed-64-hex-sha256>",
       state_id="forward-0p1V",
       sampler_executable=None,
       sampler_image_id=image["image_id"],
       sampler_image_record=image,
   )
   assert request["claims"]["accepted_browser_artifact_exists"] is False

   run_sampling_container(
       root / "mfem-viewer-sampling-request.json",
       image_tag=image_tag,
       output_dir=root / "browser-magnetics",
       index_path=root / "mfem-viewer-sampling-index.json",
   )
   ```

5. Independently reopen all hashes and numeric arrays:

   ```sh
   uv run --frozen python -m physics_visualisations.mfem_viewer_sampling \
     validate --index /absolute/path/to/mfem-viewer-sampling-index.json
   ```

Only after step 5 passes may the viewer consume the new index. Production use is
explicit and opt-in:

```text
http://127.0.0.1:5173/
  ?combined3d=/artifact/combined-field-bundle-index.json
  &mfemSampling=/artifact/mfem-viewer-sampling-index.json
```

The browser rechecks the sampling index's exact combined/source hash chain before
loading binary data. It then verifies binary hashes, shapes, topology,
tetrahedron barycentres, exact float32 casts, and declared conversion errors.
`A` and `B` components and magnitudes use float32 only for marker colours and
float64 for numeric probes. A missing, unaccepted, detached, or hash-invalid
sampling index cannot activate production magnetic rendering. No generated
bundle was installed in `viewer/public`.

## API risks that remain unexecuted

The C++ source is written against documented MFEM 4.9 APIs, including the
`GridFunction(Mesh*, std::istream&)` loader and element-interior
`GetVectorValue` evaluation. It has not yet been compiled against the pinned
image. Activation must therefore stop on any compile mismatch rather than edit
the source and retain the v0 contract hash.

The first production run must also prove these assumptions:

- the magnetics producer's `PrintAsOne`/`SaveAsOne` mesh and GridFunctions load
  together through the serial MFEM reader;
- their collections dynamically identify as `ND_FECollection` and
  `RT_FECollection`, with names beginning `ND_` and `RT_`;
- the accepted closed-circuit mesh is first-order tetrahedral geometry with no
  separate nodal geometry GridFunction;
- MFEM was built with double `real_t`, and the target is little-endian;
- one serial process is adequate for this bounded mesh and 600-second policy.

Mixed elements, high-order geometry, partitioned-only output, parallel
sampling, surface extraction, nodal reassociation, isosurfaces, volume
resampling, glyph interpolation, and streamlines are rejected rather than
silently approximated in v0.

Primary MFEM API references:

- [MFEM 4.9 GridFunction documentation](https://docs.mfem.org/4.9/classmfem_1_1GridFunction.html)
- [MFEM 4.9 Mesh documentation](https://docs.mfem.org/4.9/classmfem_1_1Mesh.html)
- [MFEM 4.9 tagged GridFunction header](https://github.com/mfem/mfem/blob/v4.9/fem/gridfunc.hpp)

## Focused checks

These checks are network-, Docker-, MFEM-, and browser-independent:

```sh
uv run --frozen ruff check \
  src/physics_visualisations/mfem_viewer_sampling.py \
  tests/test_mfem_viewer_sampling.py
uv run --frozen ruff format --check \
  src/physics_visualisations/mfem_viewer_sampling.py \
  tests/test_mfem_viewer_sampling.py
uv run --frozen pytest -q tests/test_mfem_viewer_sampling.py
```
