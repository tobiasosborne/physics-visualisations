# mfem-annular-loop-v6

Question: Frozen full successor to the v5 coarse diagnostic, evaluating mesh and air-domain convergence of the compatible callback-mass-Riesz to upstream divergence-free-projector to upstream mass-dual MFEM source path without changing the v3 continuum model or numeric acceptance budgets.

Result: `rejected` for benchmark SHA-256 `ccd9f8a3c824b009d24a271a3e53248696daa0a386fd852363dd322699455f9c` and image `sha256:2255cb24d160aa61ade1e305a3ba1cba965a86c3ae044169e154c09d4130c5f5`.

Failed gates: coarse:ampere-current, medium:ampere-current, fine:ampere-current, air-short:ampere-current, air-nominal:ampere-current, air-large:ampere-current, fine:axis-center:analytic-segment-Bz, fine:axis-z-0p1:analytic-segment-Bz, fine:axis-z-0p2:analytic-segment-Bz, air-large:axis-center:analytic-segment-Bz, air-large:axis-z-0p1:analytic-segment-Bz, air-large:axis-z-0p2:analytic-segment-Bz, mesh:medium-to-fine-segment-Bz, mesh:decreasing-change, air-domain:nominal-to-large-segment-Bz, air-domain:decreasing-change.

The raw directory contains each input mesh and audit, MFEM fields, metrics, exact commands, logs, and hashes. This analytic source is not a semiconductor-current transfer.
