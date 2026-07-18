# Closed-circuit Gmsh mesh seam

Status: **topology-compatible; no physics**.

This bundle asks only whether Gmsh 4.15.2 can fragment the frozen twelve-region diode/contact/lead/return conductor and surrounding air into one conformal, positively oriented tetrahedral mesh with stable volume, interface, conductor-exterior, and outer-air physical tags. The nominal mesh has 4,462 nodes and 25,086 tetrahedra. Every named internal interface is a shared tetrahedron face with the two declared region owners.

The file is MSH 2.2 ASCII for the frozen MFEM 4.9 reader boundary. MFEM was not invoked. No semiconductor model, current, H(div) field, vector potential, magnetic flux, or diode magnetic result exists here.

Reproduce with `uv run --group geometry --frozen python -m physics_visualisations.current_transfer_mesh build --spec benchmarks/pn-junction-closed-circuit-mesh-v0.json --output-dir runs/2026-07-16-closed-circuit-mesh-seam-v1 --domain nominal`.
