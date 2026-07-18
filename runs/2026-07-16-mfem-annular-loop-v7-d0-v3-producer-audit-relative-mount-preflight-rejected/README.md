# MFEM annular-loop v7 producer audit: rejected runner preflight

Docker rejected the fine-case bind mount with return code 125 because the host
output source path was relative. The container was never created; MFEM and
TeslaSolver never started; no producer audit or physics residual exists.

This bundle is retained only as container path-plumbing evidence. The later
hash-distinct runner revision changed the mount source to `output.resolve()`.
D1 was neither permitted nor run by this attempt.
