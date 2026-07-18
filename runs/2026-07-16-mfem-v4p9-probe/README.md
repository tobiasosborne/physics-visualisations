# MFEM 4.9 runtime feasibility probe

Question: can the exact pinned CPU/MPI/Hypre/MFEM stack build and execute the
upstream Tesla miniapp?

Result: yes, as feasibility evidence only. The two-rank upstream coarse ring
reported 79 H1, 202 H(curl), and 180 H(div) unknowns, six PCG iterations, and a
`4.4867e-15` final relative residual. The producing image was
`sha256:a3920a7fa3d94d43b67fdd3f826b4f357d10302ac460bb9aca4829054f665016`.

`source-normalization-audit.json` separately proves that upstream Tesla's ring
callback has magnitude proportional to radius and does not integrate its
parameter to the stated current. It is therefore not used as the project's
physical source. No analytic field, refinement, or semiconductor transfer is
claimed by this bundle.
