# MFEM annular-loop v8 D1 discriminator

Status: `d1-execution-failed`.

This is one bounded, single-mesh analytic discriminator. A pass permits only a
separate mesh/observer/air-domain convergence successor. It does not accept a
magnetic field, current-transfer seam, diode self-field, or release bundle.

The acceptance observables were measured inside the producing MFEM process,
after `TeslaSolver::Solve()` and before serialization. Legacy point/line
diagnostics retained by the frozen adapter are not acceptance evidence.
