using Dates
using SHA

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const SOURCE = joinpath(
    @__DIR__,
    "runs",
    "2026-07-16-pn-junction-v0-rejected",
)
const DESTINATION = joinpath(
    ROOT,
    "runs",
    "2026-07-16-charge-transport-v0-rejected",
)

function all_files(directory)
    files = String[]
    for (root, _, names) in walkdir(directory)
        for name in names
            relative = relpath(joinpath(root, name), directory)
            relative == "SHA256SUMS" || push!(files, relative)
        end
    end
    return sort!(files)
end

isdir(SOURCE) || error("missing immutable v0 source bundle")
ispath(DESTINATION) && error("immutable top-level v0 run already exists")
mkpath(DESTINATION)
for relative in readdir(SOURCE)
    relative == "SHA256SUMS" && continue
    cp(joinpath(SOURCE, relative), joinpath(DESTINATION, relative); force = false)
end
mkpath(joinpath(DESTINATION, "inputs"))
cp(
    joinpath(ROOT, "benchmarks", "pn-junction-1d-v0.json"),
    joinpath(DESTINATION, "inputs", "pn-junction-1d-v0.json"),
)
write(
    joinpath(DESTINATION, "TOP_LEVEL_PROVENANCE.md"),
    """
    # Top-level provenance

    Promoted at $(Dates.format(now(UTC), dateformat"yyyy-mm-ddTHH:MM:SS.sssZ"))
    from the byte-preserved nested diagnostic bundle at
    `references/charge_transport/runs/2026-07-16-pn-junction-v0-rejected/`.
    The frozen benchmark input is included here to satisfy the repository run
    layout. Status remains **rejected**; this is not a numerical oracle.
    """,
)
open(joinpath(DESTINATION, "SHA256SUMS"), "w") do io
    for relative in all_files(DESTINATION)
        println(
            io,
            bytes2hex(sha256(read(joinpath(DESTINATION, relative)))),
            "  ",
            relative,
        )
    end
end
println("promoted immutable v0 rejection to $DESTINATION")
