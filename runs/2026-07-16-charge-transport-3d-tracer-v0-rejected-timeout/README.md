# ChargeTransport direct-3D tracer v0 — rejected timeout

This immutable exploratory run tested the pre-registered `33 x 3 x 3`
Double64 tensor-simplex architecture. It was terminated after the frozen
`180 s` process cap while still inside the ChargeTransport/VoronoiFVM
equilibrium assembly path. No result JSON was produced; the pre-created
partial output remained empty.

The outcome is rejected timeout evidence, not evidence about the physical
solution. It authorizes neither a longer timeout nor a production precision
policy. The hash-distinct v1 successor reduces the bounded tracer to
`17 x 2 x 2` and uses Float64 with gates above the already measured Float64
conservation floor. Production precision remains undecided.
