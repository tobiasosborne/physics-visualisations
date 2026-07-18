# MFEM annular-loop v5 failed mass-form lifecycle diagnostic

Question: can Tesla's persistent H(curl) mass form be reused first for the
callback Riesz `M jr = f` system and later for the unchanged upstream `M j`
source dual?

Result: no numerical result was produced. The invocation reached
`TeslaSolver::Solve` and exited with SIGSEGV in `BilinearForm::AddMult` after
the Riesz `FormLinearSystem` consumed the persistent mass form's assembled
local matrix. The captured log and corrected coarse mesh are retained as a
fail-loud integration-lifecycle record.

Correction: use a separate MFEM `ParBilinearForm` with the same
`VectorFEMassIntegrator` and integration order for the Riesz solve, leaving
Tesla's persistent `hCurlMass_` untouched. This bundle is diagnostic-only and
makes no magnetics acceptance claim.
