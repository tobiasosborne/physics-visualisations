# 2D p-n junction full-face symmetry tracer

Status: **rejected tracer-only**. This is not a mesh-refined Milestone 3 acceptance artifact.

Question: can DEVSIM 2.10.0 solve the exact frozen 1D numerical model on the accepted Gmsh 4.15.2 full-face 2D mesh while preserving conservation, transverse symmetry, units, topology, and agreement with the accepted fine 1D sweep?

Result: 162/183 frozen gates passed over all eleven states from -0.5 V through +0.5 V. Worst centreline potential difference was 0.0005527447927670126 V, worst carrier difference was 0.008958378738071815 decades, and worst nonzero terminal-current difference was 0.0002552875723915469 relative.

Reproduce from the repository root:

```sh
uv run --group geometry --frozen python -m physics_visualisations.symmetry_2d generate --benchmark benchmarks/pn-junction-2d-symmetry-v1.json --output-dir runs/2026-07-16-pn-junction-2d-symmetry-v1
```

The source mesh remains in metres. `solver-mesh-native-cm.msh` is a derived Gmsh affine transform used only at the explicit DEVSIM centimetre boundary. The field bundle is SI float64 and is not consumed by the current 1D symmetry-extrusion viewer.

Limitations:

- A single 2D mesh cannot establish mesh convergence; this run remains tracer-only even when every declared gate passes.
- The 1D cross-dimensional reference also uses DEVSIM, so this is an adapter/dimension check, not independent-solver evidence.
- DEVSIM element_from_edge_model vectors are visualization/post-processing reconstructions on element edges, not a new conservative project-owned vector discretisation.
- Only full-face contacts and insulating sidewalls are in scope; no finite-contact edge effect is claimed.
- No magnetic result is permitted because this cropped diode does not include a closed current return path.
