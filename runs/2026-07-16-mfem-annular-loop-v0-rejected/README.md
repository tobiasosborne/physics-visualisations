# Rejected MFEM annular-loop v0

Question: does pinned MFEM TeslaSolver reproduce the frozen analytic magnetic
field of a physically normalized, closed `1 A` annular volume current on the
stock ball mesh?

Result: rejected, with the original thresholds retained. The benchmark identity
hash recorded by the result is
`f00b06c4662d9629adaaea4d02c960ca7bfe14d2375f10dad7d89b5965f2686a`;
MFEM is commit `d9d6526cc1749980a2ba1da16e2c1ca1e07d82ec`, and the producing image is
`sha256:a3920a7fa3d94d43b67fdd3f826b4f357d10302ac460bb9aca4829054f665016`.

The exact project callback and weak cleaned-current divergence gates pass. The
stock ball mesh does not conform to the thin source: the fine cleaned-current
cross-section is only `0.5616314031 A`, a `43.84%` error against the frozen `2%`
budget. Refined PCG runs exhaust 50 iterations with reported relative residuals
as large as `4.74855e6`; analytic `Bz`, `div(B)`, mesh, and air-domain gates then
fail. Tesla exits zero despite those failed convergence metrics, and the project
validator correctly rejects the result.

A later primary-source lifecycle audit found that the pinned Tesla constructor
does not populate essential H(curl) boundary true DOFs; its public `Update()`
does. Upstream omits `Update()` before the first solve, and this v0 adapter
followed that sequence. The successor tests `Update()` before assembly on a
conformal Gmsh mesh with pristine upstream PCG. v0 and its raw outputs remain
immutable and must never be relabelled or repaired.
