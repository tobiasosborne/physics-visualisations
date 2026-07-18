# ChargeTransport direct-3D equilibrium v3 — adapter contract invalid

The final hash-distinct discriminator removed the dynamic multi-dimensional
runner and all post-processing. It used a typed `TracerConfig`, a dedicated
3D system-construction barrier, normal Julia compilation, the unchanged
17 x 2 x 2 Float64 mesh/model/solver policy, and the unchanged hard 180-second
cap.

All build stages and the exact contact/sidewall audit passed. At equilibrium
entry, the project adapter supplied sidewall boundary region `0`.
ChargeTransport 1.8.0 iterated every `BFaceRegions` value and called
`set_contact!`; the resulting `boundaryType[0]` lookup raised `BoundsError`
because Julia arrays are one-based. The process exited 1 after 69.05 seconds
with no Newton result.

The evidence is therefore classified
`adapter-contract-invalid-before-equilibrium`, not as a ChargeTransport or
VoronoiFVM no-go. Only the system-built checkpoint is present; every physics
gate is not evaluated and no field may be rendered or transferred.

Read-only review of the pinned sources found a supported correction candidate:
positive boundary regions default to `InterfaceNone`, whose contact dispatch
and boundary reaction/storage are no-ops, and official unstructured 2D and 3D
examples use a positive no-flux region. A hash-distinct successor could assign
all tensor-grid sidewalls to positive region `3` while leaving contacts `1`
and `2`. That correction is proposed only; it was neither implemented nor run
in this retained evidence bundle.
