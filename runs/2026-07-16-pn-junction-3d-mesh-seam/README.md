# 3D Gmsh-to-DEVSIM mesh seam

Question: can the pinned Gmsh API produce a deterministic, conformal tetrahedral full-face-contact geometry whose physical groups survive the DEVSIM 2.10 MSH 2.2 import boundary?

Result: yes for topology and import only. The audited mesh contains 3,225 nodes and 12,288 positively oriented tetrahedra. `Bulk`, `Anode`, `Cathode`, `Junction`, and `Sidewalls` retain their frozen identities, and DEVSIM imports one region and both contacts. No PDE model or solve was created, so this run is not 3D semiconductor validation.

Reproduce with `uv run --group geometry --frozen python -m physics_visualisations.gmsh_mesh_3d build --spec benchmarks/pn-junction-3d-symmetry-mesh-v0.json --output-dir runs/2026-07-16-pn-junction-3d-mesh-seam`.
