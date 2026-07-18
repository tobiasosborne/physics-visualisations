"""Hash-distinct Gmsh mesh-quality successor for annular MFEM D1 topology.

This lane inherits the frozen v2 physical and no-PDE contract. It changes only
the Gmsh background size field around the exact embedded observer attributes.
"""

from __future__ import annotations

import argparse
import copy
import json
import os
import resource
import shutil
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any

from . import mfem_annular_v8_d1_topology_d0_v2 as v2
from .gmsh_mesh_3d import ParsedMsh22, parse_msh22
from .io import load_json, sha256_json, write_json

ROOT = Path(__file__).resolve().parents[2]
CONTRACT_PATH = ROOT / "benchmarks/mfem-annular-loop-v8-d1-topology-d0-v3.json"
CONTRACT_SCHEMA_PATH = ROOT / "schemas/mfem-annular-v8-d1-topology-d0-v3.schema.json"
REPORT_SCHEMA_PATH = (
    ROOT / "schemas/mfem-annular-v8-d1-topology-d0-v3-report.schema.json"
)
VALIDATION_SCHEMA_PATH = (
    ROOT / "schemas/mfem-annular-v8-d1-topology-d0-v3-validation.schema.json"
)
MODULE_NAME = "physics_visualisations.mfem_annular_v8_d1_topology_d0_v3"
OUTPUT_NAME = "2026-07-16-mfem-annular-loop-v8-d1-topology-d0-v3"
CANONICAL_COMMAND = (
    "uv run --group geometry --frozen python -m "
    f"{MODULE_NAME} build --output-dir runs/{OUTPUT_NAME}"
)
PRODUCER_FILES = v2.PRODUCER_FILES
D1TopologyError = v2.D1TopologyError


def _resolve(reference: dict[str, Any], label: str) -> Path:
    return v2._resolve(reference, label)


def _predecessor(contract: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
    predecessor = contract["predecessor_v2"]
    paths = {
        name: _resolve(predecessor[name], f"v2 predecessor {name}")
        for name in (
            "benchmark",
            "report",
            "validation",
            "producer_seal",
            "validation_seal",
            "mesh",
        )
    }
    v2_contract = v2.load_contract(paths["benchmark"])
    report = load_json(paths["report"])
    validation = load_json(paths["validation"])
    v2._validate_schema(report, v2.REPORT_SCHEMA_PATH, "retained v2 report")
    v2._validate_schema(validation, v2.VALIDATION_SCHEMA_PATH, "retained v2 validation")
    failed = [name for name, passed in report["gates"].items() if not passed]
    if (
        report["status"] != predecessor["required_status"]
        or validation["status"] != predecessor["required_status"]
        or failed != [predecessor["only_failed_gate"]]
        or validation["gates"] != report["gates"]
    ):
        raise D1TopologyError("v2 predecessor is not the quality-only rejection")
    return v2_contract, report


def load_contract(path: Path = CONTRACT_PATH) -> dict[str, Any]:
    contract = load_json(path)
    v2._validate_schema(contract, CONTRACT_SCHEMA_PATH, "D1 topology v3 contract")
    v2_contract, _ = _predecessor(contract)
    for name in ("runner", "contract_schema", "report_schema", "validation_schema"):
        _resolve(contract["execution"][name], f"v3 {name}")
    if contract["execution"]["runner"]["path"] != (
        "src/physics_visualisations/mfem_annular_v8_d1_topology_d0_v3.py"
    ):
        raise D1TopologyError("execution does not bind the v3 runner")
    caps = v2_contract["acceptance"]["resource_caps"]
    if contract["acceptance"] != {
        "tetrahedron_mean_ratio_minimum": v2_contract["acceptance"][
            "tetrahedron_mean_ratio_minimum"
        ],
        "tetrahedra_maximum": caps["tetrahedra"],
        "memory_bytes": caps["memory_bytes"],
        "wall_timeout_s": caps["wall_timeout_s"],
        "mpi_ranks": caps["mpi_ranks"],
        "threads": caps["threads"],
    }:
        raise D1TopologyError("v3 weakened or changed inherited acceptance limits")
    if any(contract["operations"].values()):
        raise D1TopologyError("v3 enabled a forbidden PDE or MFEM operation")
    return contract


def effective_contract(contract: dict[str, Any]) -> dict[str, Any]:
    base, _ = _predecessor(contract)
    effective = copy.deepcopy(base)
    effective["id"] = contract["id"]
    effective["mesh_policy"]["observer_transition"] = contract["mesh_correction"]
    return effective


def _install_observer_threshold(
    gmsh: Any, contract: dict[str, Any], effective: dict[str, Any]
) -> dict[str, Any]:
    correction = contract["mesh_correction"]
    distance_policy = correction["distance_field"]
    threshold_policy = correction["threshold_field"]
    existing = [int(value) for value in gmsh.model.mesh.field.list()]
    if len(existing) != 3:
        raise D1TopologyError("v2 background field inventory changed before v3 delta")
    surface_entities: dict[str, list[int]] = {}
    flattened: list[int] = []
    for attribute in distance_policy["physical_surface_attributes"]:
        entities = [
            int(value) for value in gmsh.model.getEntitiesForPhysicalGroup(2, attribute)
        ]
        if not entities:
            raise D1TopologyError(f"observer physical attribute {attribute} is empty")
        surface_entities[str(attribute)] = entities
        flattened.extend(entities)
    if len(flattened) != len(set(flattened)):
        raise D1TopologyError("observer physical attributes reuse an entity")

    distance = gmsh.model.mesh.field.add("Distance")
    gmsh.model.mesh.field.setNumbers(distance, "SurfacesList", flattened)
    gmsh.model.mesh.field.setNumber(distance, "Sampling", distance_policy["sampling"])
    threshold = gmsh.model.mesh.field.add("Threshold")
    for name, value in (
        ("InField", distance),
        ("SizeMin", threshold_policy["size_min_m"]),
        ("SizeMax", threshold_policy["size_max_m"]),
        ("DistMin", threshold_policy["distance_min_m"]),
        ("DistMax", threshold_policy["distance_max_m"]),
        ("Sigmoid", int(threshold_policy["sigmoid"])),
        ("StopAtDistMax", int(threshold_policy["stop_at_distance_max"])),
    ):
        gmsh.model.mesh.field.setNumber(threshold, name, value)
    minimum = gmsh.model.mesh.field.add("Min")
    gmsh.model.mesh.field.setNumbers(minimum, "FieldsList", [existing[-1], threshold])
    gmsh.model.mesh.field.setAsBackgroundMesh(minimum)
    return {
        "original_field_ids": existing,
        "distance_field_id": distance,
        "threshold_field_id": threshold,
        "background_min_field_id": minimum,
        "physical_surface_entities": surface_entities,
        "policy": correction,
    }


def generate_mesh(
    contract: dict[str, Any], effective: dict[str, Any], path: Path
) -> dict[str, Any]:
    """Reuse v2 OCC topology and inject only the preregistered Gmsh field delta."""
    import gmsh

    original_generate = gmsh.model.mesh.generate
    field_evidence: dict[str, Any] = {}

    def generate_with_threshold(dimension: int) -> None:
        field_evidence.update(_install_observer_threshold(gmsh, contract, effective))
        original_generate(dimension)

    gmsh.model.mesh.generate = generate_with_threshold
    try:
        generation = v2.generate_mesh(effective, path)
    finally:
        gmsh.model.mesh.generate = original_generate
    generation["mesh_policy_correction"] = field_evidence
    return generation


def quality_diagnostics(mesh: ParsedMsh22, effective: dict[str, Any]) -> dict[str, Any]:
    threshold = effective["acceptance"]["tetrahedron_mean_ratio_minimum"]
    owners: dict[tuple[int, int, int], list[float]] = defaultdict(list)
    all_qualities: list[float] = []
    for element in mesh.elements:
        if element.element_type != 4:
            continue
        quality = v2._tetrahedron_mean_ratio(mesh.nodes, element)
        all_qualities.append(quality)
        nodes = element.node_tags
        for face in (
            (nodes[0], nodes[1], nodes[2]),
            (nodes[0], nodes[1], nodes[3]),
            (nodes[0], nodes[2], nodes[3]),
            (nodes[1], nodes[2], nodes[3]),
        ):
            owners[v2._face_key(face)].append(quality)
    attributes = effective["physical_attributes"]["surfaces"]
    observer_names = (
        "SourceCrossSection",
        "ObservationDiskZ0",
        "ObservationDiskZ0p1",
        "ObservationDiskZ0p2",
    )
    observer: dict[str, Any] = {}
    for name in observer_names:
        values: list[float] = []
        attribute = attributes[name]
        for element in mesh.elements:
            if element.element_type == 2 and element.physical_tag == attribute:
                values.extend(owners[v2._face_key(element.node_tags)])
        observer[name] = {
            "attribute": attribute,
            "adjacent_tetrahedron_count_with_face_repeats": len(values),
            "minimum_adjacent_mean_ratio": min(values),
            "adjacent_below_quality_gate_count": sum(
                value < threshold for value in values
            ),
        }
    return {
        "quality_gate": threshold,
        "global_below_quality_gate_count": sum(
            value < threshold for value in all_qualities
        ),
        "observer_adjacent": observer,
    }


def preflight(path: Path = CONTRACT_PATH) -> dict[str, Any]:
    contract = load_contract(path)
    effective = effective_contract(contract)
    _, predecessor_report = _predecessor(contract)
    api = v2.run_api_probe(effective)
    return {
        "status": "ready-for-bounded-no-solve-topology-d0-v3",
        "benchmark_id": contract["id"],
        "benchmark_semantic_sha256": sha256_json(contract),
        "predecessor_status": predecessor_report["status"],
        "predecessor_only_failed_gate": contract["predecessor_v2"]["only_failed_gate"],
        "mesh_policy_correction": contract["mesh_correction"],
        "api_compile_probe_passed": all(api["native"]["compiled_apis"].values()),
        "api_runtime_operations": api["native"]["operations"],
        "production_d1_authorized": False,
        "pde_run": False,
    }


def _worker_evidence(staging_dir: Path, contract_path: Path) -> None:
    contract = load_contract(contract_path)
    effective = effective_contract(contract)
    memory_cap = effective["acceptance"]["resource_caps"]["memory_bytes"]
    if resource.getrlimit(resource.RLIMIT_AS) != (memory_cap, memory_cap):
        raise D1TopologyError("hidden v3 worker lacks the exact RLIMIT_AS cap")
    if staging_dir.name != f".{OUTPUT_NAME}.in-progress":
        raise D1TopologyError("hidden v3 worker received an unregistered staging path")
    mesh_path = staging_dir / "annular-v8-d1-topology.msh"
    generation = generate_mesh(contract, effective, mesh_path)
    parsed = parse_msh22(mesh_path)
    evidence = {
        "generation": generation,
        "topology": v2.audit_mesh(parsed, effective),
        "quality_diagnostics": quality_diagnostics(parsed, effective),
        "oracle": v2.compute_oracle(effective),
        "api": v2.run_api_probe(effective),
    }
    write_json(staging_dir / "worker-evidence.json", evidence)


def build(output_dir: Path, contract_path: Path = CONTRACT_PATH) -> dict[str, Any]:
    contract = load_contract(contract_path)
    effective = effective_contract(contract)
    _, predecessor_report = _predecessor(contract)
    output_dir = output_dir.resolve()
    if output_dir.exists():
        raise D1TopologyError(f"output directory must be fresh: {output_dir}")
    output_dir.parent.mkdir(parents=True, exist_ok=True)
    staging_dir = output_dir.parent / f".{output_dir.name}.in-progress"
    if staging_dir.exists():
        raise D1TopologyError(f"stale staging directory must be audited: {staging_dir}")
    if output_dir.name != OUTPUT_NAME:
        raise D1TopologyError("v3 canonical output directory name changed")
    staging_dir.mkdir()
    caps = effective["acceptance"]["resource_caps"]
    log_path = staging_dir / "worker.log"
    worker_command = [
        sys.executable,
        "-m",
        MODULE_NAME,
        "_worker",
        "--benchmark",
        str(contract_path.resolve()),
        "--staging-dir",
        str(staging_dir),
    ]
    started = time.monotonic()
    try:
        with log_path.open("w", encoding="utf-8") as log:
            process = subprocess.Popen(
                worker_command,
                cwd=ROOT,
                env={
                    **os.environ,
                    "OMP_NUM_THREADS": "1",
                    "OPENBLAS_NUM_THREADS": "1",
                    "MKL_NUM_THREADS": "1",
                },
                stdout=log,
                stderr=subprocess.STDOUT,
                start_new_session=True,
                preexec_fn=v2._address_space_limiter(caps["memory_bytes"]),
            )
            try:
                return_code = process.wait(timeout=caps["wall_timeout_s"])
            except subprocess.TimeoutExpired as error:
                v2._terminate_process_group(process)
                raise D1TopologyError(
                    f"v3 D0 worker exceeded {caps['wall_timeout_s']} s"
                ) from error
        wall_elapsed = time.monotonic() - started
        peak_rss_bytes = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss * 1024
        if return_code != 0:
            raise D1TopologyError(
                f"v3 D0 worker failed with exit {return_code}: "
                f"{v2._read_worker_failure(log_path)}"
            )
        evidence = load_json(staging_dir / "worker-evidence.json")
        (staging_dir / "worker-evidence.json").unlink()
        resources = {
            "worker_command": worker_command,
            "worker_exit_code": return_code,
            "wall_elapsed_s": wall_elapsed,
            "wall_timeout_s": caps["wall_timeout_s"],
            "peak_rss_bytes": peak_rss_bytes,
            "memory_cap_bytes": caps["memory_bytes"],
            "address_space_limit_bytes": caps["memory_bytes"],
            "measurement": (
                "parent monotonic wall clock and Linux RUSAGE_CHILDREN ru_maxrss; "
                "worker RLIMIT_AS hard and soft limits"
            ),
        }
        gates = v2.evaluate_gates(
            effective,
            evidence["topology"],
            evidence["oracle"],
            evidence["api"],
            resources,
        )
        quality = evidence["quality_diagnostics"]
        if quality["global_below_quality_gate_count"] != 0:
            gates["tetrahedron_quality_within_gate"] = False
        mesh_path = staging_dir / "annular-v8-d1-topology.msh"
        report = {
            "schema_version": "mfem-annular-v8-d1-topology-d0-report/v3",
            "claim": contract["claim"],
            "status": (
                "accepted-no-solve-evidence"
                if all(gates.values())
                else "rejected-no-solve-evidence"
            ),
            "benchmark": {
                "id": contract["id"],
                "semantic_sha256": sha256_json(contract),
            },
            "predecessor_v2": {
                "status": predecessor_report["status"],
                "report_sha256": contract["predecessor_v2"]["report"]["sha256"],
                "validation_sha256": contract["predecessor_v2"]["validation"]["sha256"],
                "only_failed_gate": contract["predecessor_v2"]["only_failed_gate"],
            },
            "mesh_policy_correction": contract["mesh_correction"],
            "producing_command": CANONICAL_COMMAND,
            "mesh": {
                "path": mesh_path.name,
                "sha256": v2._sha256_file(mesh_path),
                "byte_length": mesh_path.stat().st_size,
                "generation": evidence["generation"],
                "audit": evidence["topology"],
                "quality_diagnostics": quality,
            },
            "resources": resources,
            "api_compile_probe": evidence["api"],
            "fixed_order_oracle": evidence["oracle"],
            "gates": gates,
            "operations": contract["operations"],
            "next_step": (
                "root-user approval is required before any Tesla D1 PDE run; "
                "this D0 has no magnetic-field acceptance semantics"
            ),
        }
        v2._validate_schema(report, REPORT_SCHEMA_PATH, "D1 topology v3 report")
        write_json(staging_dir / "benchmark.json", contract)
        write_json(staging_dir / "topology-report.json", report)
        (staging_dir / "README.md").write_text(
            "# MFEM annular v8 D1 topology D0 v3\n\n"
            f"Status: `{report['status']}`.\n\n"
            "This bundle contains Gmsh topology/resource/API evidence only. "
            "It contains no magnetic PDE solve or accepted magnetic field.\n",
            encoding="utf-8",
        )
        v2._write_checksum_manifest(staging_dir, PRODUCER_FILES, "SHA256SUMS")
        staging_dir.rename(output_dir)
        if not all(gates.values()):
            failed = [name for name, passed in gates.items() if not passed]
            raise D1TopologyError(
                f"published rejected no-solve v3 evidence; failed gates: {failed}"
            )
        return report
    except BaseException:
        if staging_dir.exists():
            shutil.rmtree(staging_dir)
        raise


def validate_run(
    output_dir: Path, contract_path: Path = CONTRACT_PATH
) -> dict[str, Any]:
    contract = load_contract(contract_path)
    effective = effective_contract(contract)
    output_dir = output_dir.resolve()
    validation_path = output_dir / "validation-report.json"
    validation_seal = output_dir / "VALIDATION_SHA256SUMS"
    if validation_path.exists() or validation_seal.exists():
        raise D1TopologyError("validation output already exists; run is immutable")
    v2._verify_checksum_manifest(output_dir, PRODUCER_FILES, "SHA256SUMS")
    snapshot = load_json(output_dir / "benchmark.json")
    if snapshot != contract:
        raise D1TopologyError("retained v3 benchmark differs from the contract")
    report = load_json(output_dir / "topology-report.json")
    v2._validate_schema(report, REPORT_SCHEMA_PATH, "D1 topology v3 report")
    if report["mesh_policy_correction"] != contract["mesh_correction"]:
        raise D1TopologyError("retained v3 mesh correction changed")
    mesh_path = output_dir / report["mesh"]["path"]
    if (
        v2._sha256_file(mesh_path) != report["mesh"]["sha256"]
        or mesh_path.stat().st_size != report["mesh"]["byte_length"]
    ):
        raise D1TopologyError("v3 mesh artifact identity changed")
    parsed = parse_msh22(mesh_path)
    topology = v2.audit_mesh(parsed, effective)
    quality = quality_diagnostics(parsed, effective)
    oracle = v2.compute_oracle(effective)
    api = v2.run_api_probe(effective)
    gates = v2.evaluate_gates(effective, topology, oracle, api, report["resources"])
    if quality["global_below_quality_gate_count"] != 0:
        gates["tetrahedron_quality_within_gate"] = False
    if topology != report["mesh"]["audit"]:
        raise D1TopologyError("independent v3 topology audit differs")
    if quality != report["mesh"]["quality_diagnostics"]:
        raise D1TopologyError("independent v3 quality diagnostics differ")
    if oracle != report["fixed_order_oracle"]:
        raise D1TopologyError("complete independent v3 oracle differs")
    if api != report["api_compile_probe"]:
        raise D1TopologyError("independent v3 API probe evidence differs")
    if gates != report["gates"]:
        raise D1TopologyError("retained v3 gates differ from recomputation")
    expected_status = (
        "accepted-no-solve-evidence"
        if all(gates.values())
        else "rejected-no-solve-evidence"
    )
    if report["status"] != expected_status:
        raise D1TopologyError("v3 status does not match its gates")
    validation = {
        "schema_version": "mfem-annular-v8-d1-topology-d0-validation/v3",
        "status": expected_status,
        "benchmark_semantic_sha256": sha256_json(contract),
        "benchmark_snapshot_sha256": v2._sha256_file(output_dir / "benchmark.json"),
        "producer_seal_sha256": v2._sha256_file(output_dir / "SHA256SUMS"),
        "report_sha256": v2._sha256_file(output_dir / "topology-report.json"),
        "mesh_sha256": v2._sha256_file(mesh_path),
        "predecessor_v2_report_sha256": contract["predecessor_v2"]["report"]["sha256"],
        "independently_reparsed_mesh": True,
        "independently_recomputed_complete_fixed_order_oracle": True,
        "independently_reran_compile_probe_describe": True,
        "producer_status_and_gates_recomputed": True,
        "mesh_correction_reopened": True,
        "gates": gates,
        "production_d1_run": False,
        "pde_run": False,
    }
    v2._validate_schema(validation, VALIDATION_SCHEMA_PATH, "D1 topology v3 validation")
    write_json(validation_path, validation)
    v2._write_checksum_manifest(
        output_dir,
        {"SHA256SUMS", "validation-report.json"},
        "VALIDATION_SHA256SUMS",
    )
    reopen(output_dir, contract_path)
    if not all(gates.values()):
        raise D1TopologyError("independent no-solve v3 validation rejected the run")
    return validation


def _read_manifest(path: Path) -> dict[str, str]:
    observed: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        digest, separator, name = line.partition("  ")
        if separator != "  " or len(digest) != 64 or name in observed:
            raise D1TopologyError(f"malformed checksum manifest: {path.name}")
        observed[name] = digest
    return observed


def reopen(output_dir: Path, contract_path: Path = CONTRACT_PATH) -> dict[str, Any]:
    """Read-only reopening of both append-only v3 evidence seals."""
    contract = load_contract(contract_path)
    output_dir = output_dir.resolve()
    expected_files = PRODUCER_FILES | {
        "SHA256SUMS",
        "validation-report.json",
        "VALIDATION_SHA256SUMS",
    }
    actual_files = {path.name for path in output_dir.iterdir() if path.is_file()}
    if actual_files != expected_files or any(
        path.is_dir() for path in output_dir.iterdir()
    ):
        raise D1TopologyError("post-validation v3 inventory changed")
    producer = _read_manifest(output_dir / "SHA256SUMS")
    validator = _read_manifest(output_dir / "VALIDATION_SHA256SUMS")
    if set(producer) != PRODUCER_FILES or set(validator) != {
        "SHA256SUMS",
        "validation-report.json",
    }:
        raise D1TopologyError("v3 logical seal inventory changed")
    for name, digest in {**producer, **validator}.items():
        if v2._sha256_file(output_dir / name) != digest:
            raise D1TopologyError(f"v3 sealed artifact changed: {name}")
    if load_json(output_dir / "benchmark.json") != contract:
        raise D1TopologyError("v3 benchmark snapshot changed")
    report = load_json(output_dir / "topology-report.json")
    validation = load_json(output_dir / "validation-report.json")
    v2._validate_schema(report, REPORT_SCHEMA_PATH, "reopened v3 report")
    v2._validate_schema(validation, VALIDATION_SCHEMA_PATH, "reopened v3 validation")
    if (
        report["status"] != validation["status"]
        or report["gates"] != validation["gates"]
        or validation["report_sha256"]
        != v2._sha256_file(output_dir / "topology-report.json")
        or validation["mesh_sha256"]
        != v2._sha256_file(output_dir / report["mesh"]["path"])
    ):
        raise D1TopologyError("reopened v3 report and validation disagree")
    return validation


def _parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    for name in ("preflight", "build", "validate", "reopen"):
        command = subparsers.add_parser(name)
        command.add_argument("--benchmark", type=Path, default=CONTRACT_PATH)
        if name != "preflight":
            command.add_argument("--output-dir", type=Path, required=True)
    worker = subparsers.add_parser("_worker", help=argparse.SUPPRESS)
    worker.add_argument("--benchmark", type=Path, required=True)
    worker.add_argument("--staging-dir", type=Path, required=True)
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = _parse_args(argv)
    if args.command == "preflight":
        result = preflight(args.benchmark)
    elif args.command == "build":
        result = build(args.output_dir, args.benchmark)
    elif args.command == "validate":
        result = validate_run(args.output_dir, args.benchmark)
    elif args.command == "reopen":
        result = reopen(args.output_dir, args.benchmark)
    else:
        _worker_evidence(args.staging_dir, args.benchmark)
        return 0
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
