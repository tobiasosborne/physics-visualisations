using Dates
using JSON3
using SHA

const HERE = @__DIR__
const ROOT = normpath(joinpath(HERE, "..", "..", ".."))

function copy_file(source, destination)
    isfile(source) || error("missing evidence source: $source")
    mkpath(dirname(destination))
    cp(source, destination)
end

function evidence_files()
    return [
        (joinpath(ROOT, "benchmarks", "pn-junction-1d-v0.json"), "inputs/pn-junction-1d-v0.json"),
        (
            joinpath(ROOT, "benchmarks", "pn-junction-1d-dc-sweep-v0.json"),
            "inputs/pn-junction-1d-dc-sweep-v0.json",
        ),
        (joinpath(HERE, "Project.toml"), "environment/Project.toml"),
        (joinpath(HERE, "Manifest.toml"), "environment/Manifest.toml"),
        (
            joinpath(HERE, "src", "PhysicsVisualisationsChargeTransportReferenceV1.jl"),
            "environment/src/PhysicsVisualisationsChargeTransportReferenceV1.jl",
        ),
        (joinpath(HERE, "run_v1.jl"), "source/run_v1.jl"),
        (joinpath(HERE, "compare_v1.py"), "source/compare_v1.py"),
        (joinpath(HERE, "freeze_evidence.jl"), "source/freeze_evidence.jl"),
        (joinpath(HERE, "..", "run_reference.jl"), "source/run_reference.jl"),
        (joinpath(HERE, "output", "precision-probe.json"), "artifacts/precision-probe.json"),
        (joinpath(HERE, "output", "mesh-study.json"), "artifacts/mesh-study.json"),
        (joinpath(HERE, "output", "reference-sweep.json"), "artifacts/reference-sweep.json"),
        (joinpath(HERE, "output", "comparison-report.json"), "artifacts/comparison-report.json"),
    ]
end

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

function main()
    length(ARGS) == 2 || error("usage: freeze_evidence.jl RUN_ID rejected|accepted")
    run_id, expected_status = ARGS
    expected_status in ("rejected", "accepted") || error("unsupported expected status")
    run_directory = joinpath(ROOT, "runs", run_id)
    ispath(run_directory) && error("immutable run already exists: $run_directory")

    report = JSON3.read(read(joinpath(HERE, "output", "comparison-report.json")))
    String(report.status) == expected_status || error(
        "comparison status $(report.status) does not match $expected_status",
    )
    failed = [gate for gate in report.gates if !gate.passed]
    expected_status == "accepted" && !isempty(failed) && error("accepted report has failed gates")
    expected_status == "rejected" && isempty(failed) && error("rejected report has no failed gates")

    mkpath(run_directory)
    for (source, relative) in evidence_files()
        copy_file(source, joinpath(run_directory, relative))
    end
    julia_version = String(report.sources.reference.path) # force report field access before freezing
    write(
        joinpath(run_directory, "environment", "runtime.txt"),
        "Julia $(VERSION)\nJULIA_NUM_THREADS=$(Threads.nthreads())\nreport_reference=$julia_version\n",
    )

    failed_lines = isempty(failed) ? "- None." : join(
        [
            "- `$(gate.id)`: $(gate.observed) $(gate.comparison) $(gate.threshold) $(gate.unit)"
            for gate in failed
        ],
        "\n",
    )
    readme = """
    # ChargeTransport independent-reference evidence

    Status: **$expected_status and immutable**.

    Frozen at $(Dates.format(now(UTC), dateformat"yyyy-mm-ddTHH:MM:SS.sssZ")).
    This is an independent ChargeTransport.jl / VoronoiFVM.jl reference for the
    accepted DEVSIM `pn-junction-1d-dc-sweep-v0` production bundle. It uses the
    pinned environment and exact source snapshots in this directory. The
    production bundle is referenced by byte hash in the comparison report and is
    not duplicated here.

    Failed gates:

    $failed_lines

    Producing commands, from repository root:

    ```sh
    JULIA_NUM_THREADS=1 julia --startup-file=no \
      --project=references/charge_transport/v1 \
      references/charge_transport/v1/run_v1.jl probe
    JULIA_NUM_THREADS=1 julia --startup-file=no \
      --project=references/charge_transport/v1 \
      references/charge_transport/v1/run_v1.jl study
    JULIA_NUM_THREADS=1 julia --startup-file=no \
      --project=references/charge_transport/v1 \
      references/charge_transport/v1/run_v1.jl sweep
    uv run python references/charge_transport/v1/compare_v1.py
    ```

    The solver was configured with quiet nonlinear logs; no textual iteration log
    was captured for this diagnostic run. Structured solver policy, local
    conservation metrics, exact inputs, versions, fields, comparison locations,
    and hashes are retained. Do not edit this directory; create a new content ID
    for new evidence.
    """
    write(joinpath(run_directory, "README.md"), readme)

    open(joinpath(run_directory, "SHA256SUMS"), "w") do io
        for relative in all_files(run_directory)
            println(
                io,
                bytes2hex(sha256(read(joinpath(run_directory, relative)))),
                "  ",
                relative,
            )
        end
    end
    println("froze immutable $expected_status evidence at $run_directory")
end

main()
