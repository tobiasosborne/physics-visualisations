# Rejected FGMRES control

This was a non-canonical diagnostic between rejected benchmark v0 and the
Update-before-Assemble successor. It is retained to prevent the same confounded
solver experiment from being mistaken for accepted progress.

The diagnostic replaced only TeslaSolver's primary `HyprePCG` block with MFEM
`HypreFGMRES`, retained singular `HypreAMS`, used relative tolerance `1e-12`,
1,000 iterations, Krylov dimension 200, and did **not** call
`TeslaSolver::Update()` before assembly. `tesla-linear-solver.patch` is the
exact source change. It is not applied by `Dockerfile.mfem`.

On an exploratory conforming Gmsh mesh with 2,418 H1, 15,070 H(curl), and
24,255 H(div) unknowns, FGMRES exhausted 1,000 iterations at a reported
relative residual of `4.78837e-3`. The raw/clean cross-section currents were
`0.9065075131 A` and `0.8801970430 A`; center `Bz` was
`4.5915449615e-6 T` versus the exact free-space `2.4948474591e-6 T`.

These observations are rejected and are not a benchmark artifact: the missing
Tesla lifecycle call confounds any conclusion about Krylov selection. The next
diagnostic restores pristine upstream PCG/AMS and changes only the supported
public lifecycle plus the separately frozen conforming mesh.
