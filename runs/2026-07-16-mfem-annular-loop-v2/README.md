# mfem-annular-loop-v2

Question: Conformal Gmsh/MFEM successor that invokes TeslaSolver's public Update lifecycle before assembly so the frozen outer vector-potential boundary DOFs are populated.

Result: `rejected` for benchmark SHA-256 `6becf292cb8500153f509283927c6b2d8710433e6b7917fd311617b29ee9abdc` and image `sha256:12257e33bc9239c897eab11e2b6a55f374b5dec00c8f451a3135a11303db3c2c`.

Failed gates: coarse:clean-current, coarse:ampere-current, medium:clean-current, medium:ampere-current, fine:clean-current, fine:ampere-current, air-short:clean-current, air-short:ampere-current, air-nominal:clean-current, air-nominal:ampere-current, air-large:clean-current, air-large:ampere-current, fine:axis-center:analytic-Bz, fine:axis-z-0p1:analytic-Bz, fine:axis-z-0p2:analytic-Bz, air-large:axis-center:analytic-Bz, air-large:axis-z-0p1:analytic-Bz, air-large:axis-z-0p2:analytic-Bz, mesh:medium-to-fine-Bz, mesh:decreasing-change, air-domain:nominal-to-large-Bz.

The raw directory contains each input mesh and audit, MFEM fields, metrics, exact commands, logs, and hashes. This analytic source is not a semiconductor-current transfer.
