# Failed direct-3D screen preparation attempt

Status: **failed before any semiconductor solve**.

The canonical screen command generated the coarse SI Gmsh mesh, then stopped
while writing its JSON audit because the audit dictionary still contained the
in-process `ParsedMsh22` object. Python raised:

```text
TypeError: Object of type ParsedMsh22 is not JSON serializable
```

No DEVSIM solver input was launched and this directory contains no physics
result. The regression fix persists only the recomputable scalar/group/hash
audit data and makes all future mesh-preparation exceptions produce a failed,
hashed `screen-decision.json` instead of escaping the runner.

This rejected partial attempt is retained to distinguish orchestration failure
from scientific nonconvergence.
