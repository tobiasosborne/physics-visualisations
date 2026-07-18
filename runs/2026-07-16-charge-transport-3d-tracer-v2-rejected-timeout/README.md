# ChargeTransport direct-3D tracer v2 — preflight passed, solve timed out

The no-solve integration preflight passed on the pinned Julia 1.12.5,
ChargeTransport 1.8.0, ExtendableGrids 1.14.2, and VoronoiFVM 3.5.0
environment. Library-owned tensor-simplex grids had the expected 1D/2D/3D
node, cell, contact, and sidewall counts. Both contact boundary regions cover
the complete intended x-normal faces at exactly the declared SI coordinates;
no positive sidewall region was mistaken for a contact.

The pre-registered Float64 solve then ran with Julia minimal compilation under
the unchanged hard `180 s` cap. It timed out in the first one-dimensional
equilibrium assembly before producing any state. Every physics, residual,
current, symmetry, and cross-dimensional/oracle gate is therefore
not-evaluated. The terminal decision is rejected timeout, not direct-3D
acceptance and not a physics rejection.
