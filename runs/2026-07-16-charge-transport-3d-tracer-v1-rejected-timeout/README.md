# ChargeTransport direct-3D tracer v1 — rejected timeout

The hash-distinct v1 reduced v0 from `33 x 3 x 3` Double64 to
`17 x 2 x 2` Float64 and ran under GNU `timeout` with the unchanged `180 s`
cap. ChargeTransport completed the one-dimensional equilibrium solve, but the
process was terminated while Julia was compiling the carrier-density
extraction path. It did not reach the forward state, 2D, or 3D solves, and the
partial result file remained empty.

This is fail-closed execution/JIT evidence, not a physics rejection. A future
successor must be hash-distinct and pre-register any compilation-policy change.
