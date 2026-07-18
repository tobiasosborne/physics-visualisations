# Rejected direct-3D screen attempt

Status: **manually stopped; noncanonical evidence contract**.

The mesh preparation path completed and the coarse and medium DEVSIM screen
lanes converged. The fine lane was in progress when an independent audit found
that each derived refinement spec still declared the fixed topology-seam JSON
Schema even though its level-specific ID, transfinite counts, progression, and
acceptance counts legitimately differ. `_prepare_meshes` also did not validate
the derived spec before meshing.

The run was stopped before the fine result and all control lanes to avoid
spending compute on evidence that could not be accepted. The retained coarse
and medium outputs are characterization-only; they must not activate a full
sweep, current transfer, magnetics, a combined bundle, or the viewer.

The successor requires a dedicated derived-level schema, pre-mesh schema
validation, a correct schema reference, and mutation coverage before rerun.
