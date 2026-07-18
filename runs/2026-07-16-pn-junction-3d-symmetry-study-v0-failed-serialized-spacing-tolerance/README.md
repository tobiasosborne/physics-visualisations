# Failed direct-3D screen preparation attempt

Status: **failed before any semiconductor solve**.

The hardened runner generated the coarse mesh and the medium SI mesh, then the
medium audit rejected a per-side junction-spacing comparison. ASCII coordinate
serialization perturbs the two intervals on opposite sides of the fixed
junction in opposite directions. The successor audit checks the mean spacing
against the analytic progression and the antisymmetric component separately,
using the unchanged frozen `1e-7` relative tolerance for both.

`screen-decision.json` and its hashed traceback record this rejected attempt.
No DEVSIM solver process was launched; this is not physics evidence.
