# Gmsh-to-DEVSIM 2D mesh seam

Date: 2026-07-16  
Specification: `benchmarks/pn-junction-2d-symmetry-mesh-v0.json`

## Question

Can pinned Gmsh 4.15.2 reproducibly generate the conformal triangular geometry
for the future full-face-contact 2D symmetry benchmark, preserve every named
physical group in ASCII MSH 2.2, and pass DEVSIM 2.10.0's mesh import boundary?

This run asks only that geometry/import question. It contains no semiconductor
model, equation, field, nonlinear iteration, or accepted 2D solve.

## Reproduce

From the repository root:

```sh
uv sync --group geometry --frozen
uv run --group geometry --frozen python -m physics_visualisations.gmsh_mesh build \
  --spec benchmarks/pn-junction-2d-symmetry-mesh-v0.json \
  --output-dir runs/2026-07-16-pn-junction-2d-mesh-seam
uv run --group geometry --frozen python -m physics_visualisations.gmsh_mesh audit \
  --spec benchmarks/pn-junction-2d-symmetry-mesh-v0.json \
  --mesh runs/2026-07-16-pn-junction-2d-mesh-seam/pn-junction-2d-symmetry.msh
```

After the geometry dependency group has been installed, generation and audit
require no network access.

## Result

- ASCII MSH 2.2 with an 8-byte floating-point/data size, written explicitly
  instead of Gmsh's incompatible default MSH 4.1;
- 2,959 nodes and 5,360 first-order counterclockwise triangles;
- 269 nominal x coordinates and 11 nominal y coordinates, counted with the
  frozen `1e-17 m` coordinate clustering tolerance while preserving raw mesh
  coordinates;
- approximately `1.9731 nm` spacing on each side of the conformal junction;
- exact physical groups `Bulk`, `Anode`, `Cathode`, `Junction`, and
  `Sidewalls` with frozen tags and element counts;
- successful DEVSIM 2.10.0 import as one 2,959-node `bulk` region with
  `anode` and `cathode` contacts;
- no PDE solve performed.

Tests regenerate the mesh twice and require byte-identical MSH, manifest, log,
environment, and checksum artifacts. Mutations to MSH 4.1, missing or renamed
physical groups, and triangle orientation must fail before normal consumption.

## Artifacts

- `mesh-spec.json`: frozen input copied byte-for-byte into the run.
- `pn-junction-2d-symmetry.msh`: generated ASCII MSH 2.2 geometry.
- `mesh-manifest.json`: audited groups, metrics, versions, import evidence,
  limitations, and content hashes.
- `mesh-import.log`: stable Gmsh messages and captured DEVSIM import output.
- `environment.json`: Python/platform/dependency manifest.
- `SHA256SUMS`: byte hashes for every generated artifact above.

## Limitations

This structured mesh is only the geometry seam for the ideal full-face-contact
symmetry case. `Junction` identifies a conformal internal curve inside the
single `Bulk` material region; later solver code must still assign the frozen
doping model. `Sidewalls` are physical geometry identities, not contacts. The
run supplies no conservation, convergence, 1D/2D agreement, or independent
solver evidence, so it must not be described as an accepted 2D semiconductor
result.
