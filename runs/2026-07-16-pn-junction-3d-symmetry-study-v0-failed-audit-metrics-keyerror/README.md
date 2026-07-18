# Failed direct-3D screen preparation attempt

Status: **failed before any semiconductor solve**.

The hardened screen runner generated and audited the coarse mesh, then rejected
the preparation phase because its manifest adapter requested a nonexistent
`audit.counts` key. The authoritative 3D mesh audit uses `audit.metrics`.
`screen-decision.json` records the failed gate and the hashed traceback.

No DEVSIM solver process was launched. This bundle is retained as rejected
orchestration evidence and must not be used as a physics result.
