using Dates
using SHA

const HERE = @__DIR__
const RUN_ID = "2026-07-16-pn-junction-v0-rejected"
const RUN_DIR = joinpath(HERE, "runs", RUN_ID)

ispath(RUN_DIR) && error("immutable run already exists: $RUN_DIR")
mkpath(RUN_DIR)

files = [
    "Project.toml",
    "Manifest.toml",
    "README.md",
    "run_reference.jl",
    "compare_reference.py",
    "freeze_v0_rejected.jl",
]
for relative in files
    cp(joinpath(HERE, relative), joinpath(RUN_DIR, basename(relative)))
end
cp(
    joinpath(HERE, "output", "reference-samples.json"),
    joinpath(RUN_DIR, "reference-samples.json"),
)
cp(
    joinpath(HERE, "output", "comparison-report.json"),
    joinpath(RUN_DIR, "comparison-report.json"),
)

readme = """
# Rejected ChargeTransport v0 reference run

Status: **rejected and immutable**. Frozen at $(Dates.format(now(UTC), dateformat"yyyy-mm-ddTHH:MM:SS.sssZ")).

This bundle preserves the first genuinely independent ChargeTransport.jl 1.8.0 /
VoronoiFVM.jl 3.5.0 integration for `pn-junction-1d-v0`. It must not be used as
an accepted oracle. `reference-samples.json` retains both unpolished and
polished states; `comparison-report.json` retains every passing and failing
cross-solver gate.

Producing commands, from the repository root:

```sh
JULIA_NUM_THREADS=1 timeout 300s julia +1.12.5 \\
  --project=references/charge_transport --startup-file=no \\
  references/charge_transport/run_reference.jl
uv run python references/charge_transport/compare_reference.py
```

The comparison command exited 1 as required for a rejected report. Exact
sources, dependency locks, outputs, and hashes are stored together here. Do
not regenerate or edit this directory; create a new run ID for new evidence.
"""
write(joinpath(RUN_DIR, "README.run.md"), readme)

hashed = sort(filter(name -> name != "SHA256SUMS", readdir(RUN_DIR)))
open(joinpath(RUN_DIR, "SHA256SUMS"), "w") do io
    for name in hashed
        println(io, bytes2hex(sha256(read(joinpath(RUN_DIR, name)))), "  ", name)
    end
end

println("froze immutable rejected run at $RUN_DIR")
