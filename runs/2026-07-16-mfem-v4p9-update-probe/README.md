# MFEM runtime feasibility probe

Question: does the exact pinned CPU/MPI/Hypre/MFEM image build and execute pristine upstream Tesla?

Result: `feasibility-only`. The two-rank probe used image `sha256:12257e33bc9239c897eab11e2b6a55f374b5dec00c8f451a3135a11303db3c2c`, reported 6 primary iterations and final relative residual `4.4867000000000001e-15`. This proves runtime feasibility only; it does not accept magnetic physics or semiconductor-current transfer.
