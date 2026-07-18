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
        (joinpath(HERE, "run_v2.jl"), "source/run_v2.jl"),
        (joinpath(HERE, "compare_v2.py"), "source/compare_v2.py"),
        (joinpath(HERE, "screen_study.py"), "source/screen_study.py"),
        (joinpath(HERE, "test_policy.py"), "source/test_policy.py"),
        (joinpath(HERE, "README.md"), "source/README.md"),
        (joinpath(HERE, "MODEL_AUDIT.md"), "source/MODEL_AUDIT.md"),
        (joinpath(HERE, "freeze_evidence.jl"), "source/freeze_evidence.jl"),
        (joinpath(HERE, "..", "run_reference.jl"), "source/run_reference.jl"),
        (
            joinpath(
                ROOT,
                "runs",
                "2026-07-16-charge-transport-v1-rejected",
                "artifacts",
                "precision-probe.json",
            ),
            "artifacts/v1-precision-probe.json",
        ),
        (joinpath(HERE, "output", "mesh-study.json"), "artifacts/mesh-study.json"),
        (joinpath(HERE, "output", "reverse-screen.json"), "artifacts/reverse-screen.json"),
        (
            joinpath(HERE, "output", "reverse-error-profile.csv"),
            "artifacts/reverse-error-profile.csv",
        ),
        (
            joinpath(HERE, "output", "reverse-error-profile.svg"),
            "artifacts/reverse-error-profile.svg",
        ),
        (joinpath(HERE, "output", "reference-sweep.json"), "artifacts/reference-sweep.json"),
        (joinpath(HERE, "output", "comparison-report.json"), "artifacts/comparison-report.json"),
        (joinpath(HERE, "output", "study.log"), "logs/study.log"),
        (joinpath(HERE, "output", "screen.log"), "logs/screen.log"),
        (joinpath(HERE, "output", "sweep.log"), "logs/sweep.log"),
        (joinpath(HERE, "output", "comparison.log"), "logs/comparison.log"),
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
    screen = JSON3.read(read(joinpath(HERE, "output", "reverse-screen.json")))
    expected_status == "accepted" && screen.status != "accepted" && error(
        "accepted evidence requires an accepted reverse-bias pre-screen",
    )

    mkpath(run_directory)
    for (source, relative) in evidence_files()
        copy_file(source, joinpath(run_directory, relative))
    end
    write(
        joinpath(run_directory, "environment", "runtime.txt"),
        "Julia $(VERSION)\nJULIA_NUM_THREADS=$(Threads.nthreads())\n",
    )

    failed_lines = isempty(failed) ? "- None." : join(
        [
            "- `$(gate.id)`: $(gate.observed) $(gate.comparison) $(gate.threshold) $(gate.unit)"
            for gate in failed
        ],
        "\n",
    )
    readme = """
    # ChargeTransport v2 independent-reference evidence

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
      --project=references/charge_transport/v2 \
      references/charge_transport/v2/run_v2.jl study | tee \
      references/charge_transport/v2/output/study.log
    uv run python references/charge_transport/v2/screen_study.py | tee \
      references/charge_transport/v2/output/screen.log
    JULIA_NUM_THREADS=1 julia --startup-file=no \
      --project=references/charge_transport/v2 \
      references/charge_transport/v2/run_v2.jl sweep | tee \
      references/charge_transport/v2/output/sweep.log
    uv run python references/charge_transport/v2/compare_v2.py | tee \
      references/charge_transport/v2/output/comparison.log
    ```

    ChargeTransport's nonlinear iteration table is deliberately quiet, but the
    captured logs retain every mesh, continuation state, artifact write, and
    validation gate. Structured solver policy, local conservation metrics, exact
    inputs, versions, fields, per-position error profile, source audit, and hashes
    are retained. Do not edit this directory; create a new content ID for new
    evidence.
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
