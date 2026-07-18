"""Hash-distinct MFEM reader/API preflight for closed-circuit transfer."""

from __future__ import annotations

import argparse
import json
import subprocess
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator
from jsonschema.exceptions import ValidationError

from .gmsh_mesh_3d import MeshElement, parse_msh22
from .io import load_json, sha256_bytes, sha256_json, write_json

ROOT = Path(__file__).resolve().parents[2]
CONTRACT_PATH = ROOT / "benchmarks" / "mfem-current-transfer-reader-api-v1.json"
CONTRACT_SCHEMA_PATH = (
    ROOT / "schemas" / "mfem-current-transfer-reader-api-v1.schema.json"
)
NATIVE_SCHEMA_PATH = (
    ROOT / "schemas" / "mfem-current-transfer-reader-api-v1-native.schema.json"
)
REPORT_SCHEMA_PATH = (
    ROOT / "schemas" / "mfem-current-transfer-reader-api-v1-report.schema.json"
)
VALIDATION_SCHEMA_PATH = (
    ROOT / "schemas" / "mfem-current-transfer-reader-api-v1-validation.schema.json"
)
INPUT_SCHEMA_PATH = ROOT / "schemas" / "mfem-current-transfer-input.schema.json"
DEFAULT_OUTPUT_DIR = (
    ROOT / "runs" / "2026-07-16-closed-circuit-current-transfer-reader-v1"
)
SOURCE_PATH = Path(__file__).resolve()
READER_SOURCE_PATH = ROOT / "magnetics" / "closed_circuit_transfer_reader_v1.cpp"
READER_DOCKERFILE_PATH = (
    ROOT / "magnetics" / "Dockerfile.mfem-current-transfer-reader-v1"
)
REPORT_SCHEMA_URI = (
    "https://physics-visualisations.local/schemas/"
    "mfem-current-transfer-reader-api-v1-report.schema.json"
)
VALIDATION_SCHEMA_URI = (
    "https://physics-visualisations.local/schemas/"
    "mfem-current-transfer-reader-api-v1-validation.schema.json"
)
CANONICAL_COMMAND = (
    "uv run --frozen python -m "
    "physics_visualisations.mfem_current_transfer_reader_v1 generate "
    "--benchmark benchmarks/mfem-current-transfer-reader-api-v1.json "
    "--output-dir runs/2026-07-16-closed-circuit-current-transfer-reader-v1"
)

FaceKey = tuple[int, int, int]
TETRAHEDRON_FACES = ((1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1))


class ReaderV1Error(RuntimeError):
    """The hash-distinct reader/API-only contract or evidence is invalid."""


def _sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def _schema_validate(value: dict[str, Any], path: Path, label: str) -> None:
    try:
        Draft202012Validator(load_json(path)).validate(value)
    except ValidationError as error:
        location = "/".join(str(part) for part in error.absolute_path)
        raise ReaderV1Error(
            f"{label} schema violation at {location or '<root>'}: {error.message}"
        ) from error


def _root_path(relative: str) -> Path:
    value = Path(relative)
    if value.is_absolute() or ".." in value.parts:
        raise ReaderV1Error(f"path is not repository-relative: {relative}")
    path = (ROOT / value).resolve()
    if not path.is_relative_to(ROOT.resolve()):
        raise ReaderV1Error(f"path escapes repository: {relative}")
    return path


def _verify_reference(reference: dict[str, Any], label: str) -> Path:
    path = _root_path(reference["path"])
    if not path.is_file():
        raise ReaderV1Error(f"{label} is missing: {path}")
    if path.stat().st_size != reference["byte_length"]:
        raise ReaderV1Error(f"{label} byte length changed")
    if _sha256_file(path) != reference["sha256"]:
        raise ReaderV1Error(f"{label} SHA-256 changed")
    if (
        "semantic_sha256" in reference
        and sha256_json(load_json(path)) != reference["semantic_sha256"]
    ):
        raise ReaderV1Error(f"{label} semantic SHA-256 changed")
    return path


def load_contract(path: Path = CONTRACT_PATH) -> dict[str, Any]:
    contract = load_json(path)
    _schema_validate(contract, CONTRACT_SCHEMA_PATH, "reader v1 contract")
    _verify_reference(
        contract["current_transfer_contract"], "current transfer contract"
    )
    for reference in contract["immutable_mesh_seam_v1"]:
        _verify_reference(reference, "immutable mesh-seam-v1 artifact")
    for reference in contract["immutable_predecessor_preflight"]:
        _verify_reference(reference, "immutable predecessor preflight artifact")
    fixture_path = _verify_reference(contract["input_fixture"], "current fixture")
    fixture = load_json(fixture_path)
    _schema_validate(fixture, INPUT_SCHEMA_PATH, "current fixture")
    if (
        fixture["contract"]["artifact"]["sha256"]
        != contract["current_transfer_contract"]["sha256"]
    ):
        raise ReaderV1Error("fixture is not bound to the current transfer contract")
    mesh = contract["mesh"]
    if fixture["mesh"]["manifest"]["sha256"] != mesh["manifest_sha256"]:
        raise ReaderV1Error("fixture mesh manifest identity changed")
    if fixture["mesh"]["artifact"]["sha256"] != mesh["artifact_sha256"]:
        raise ReaderV1Error("fixture mesh artifact identity changed")
    _verify_reference(contract["execution"]["generator_source"], "generator source")
    reader = contract["execution"]["reader"]
    _verify_reference(reader["source"], "reader C++ source")
    _verify_reference(reader["dockerfile"], "reader Dockerfile")
    source = READER_SOURCE_PATH.read_text(encoding="utf-8")
    for required in (
        "Mesh serial_mesh",
        "ParMesh parallel_mesh",
        "RT_FECollection",
        "L2_FECollection",
        "ParFiniteElementSpace",
        r"\"form\":false",
        r"\"matrix\":false",
        r"\"solve\":false",
    ):
        if required not in source:
            raise ReaderV1Error("reader source no longer contains the frozen API path")
    for forbidden in (
        "BilinearForm",
        "MixedBilinearForm",
        "LinearForm",
        "SparseMatrix",
        "HypreParMatrix",
        "OperatorHandle",
        "ParGridFunction",
        "GridFunction ",
        ".Assemble(",
        ".Mult(",
        "MINRESSolver",
        "CGSolver",
    ):
        if forbidden in source:
            raise ReaderV1Error(f"reader source contains forbidden token: {forbidden}")
    if contract["claim_level"] != "reader-api-preflight-only-no-field-no-form-no-solve":
        raise ReaderV1Error("reader v1 claim level changed")
    return contract


def preflight(path: Path = CONTRACT_PATH) -> dict[str, Any]:
    contract = load_contract(path)
    for schema_path in (
        CONTRACT_SCHEMA_PATH,
        NATIVE_SCHEMA_PATH,
        REPORT_SCHEMA_PATH,
        VALIDATION_SCHEMA_PATH,
    ):
        Draft202012Validator.check_schema(load_json(schema_path))
    return {
        "status": "ready-for-reader-api-preflight-only",
        "benchmark_id": contract["id"],
        "benchmark_semantic_sha256": sha256_json(contract),
        "current_transfer_contract_sha256": contract["current_transfer_contract"][
            "sha256"
        ],
        "immutable_mesh_seam_reopened": True,
        "immutable_predecessor_preflight_reopened": True,
        "submesh_created": False,
        "grid_function_created": False,
        "form_created": False,
        "matrix_created": False,
        "assembly_performed": False,
        "solve_performed": False,
    }


def _face_inventory(tetrahedra: list[MeshElement]) -> dict[FaceKey, list[int]]:
    faces: dict[FaceKey, list[int]] = defaultdict(list)
    for index, tetrahedron in enumerate(tetrahedra):
        for local in TETRAHEDRON_FACES:
            face = tuple(sorted(tetrahedron.node_tags[item] for item in local))
            faces[face].append(index)
    return dict(faces)


def audit_mesh(contract: dict[str, Any]) -> dict[str, Any]:
    mesh_path = _root_path(contract["mesh"]["artifact_path"])
    mesh = parse_msh22(mesh_path)
    tetrahedra = [element for element in mesh.elements if element.element_type == 4]
    triangles = [element for element in mesh.elements if element.element_type == 2]
    faces = _face_inventory(tetrahedra)
    volume_counts = Counter(element.physical_tag for element in tetrahedra)
    boundary_counts = Counter(element.physical_tag for element in triangles)
    named_faces: list[dict[str, Any]] = []
    expected_owners = {
        int(tag): set(owners)
        for tag, owners in contract["expected"]["interface_owner_attributes"].items()
    }
    for attribute in contract["expected"]["boundary_attributes"]:
        members = [
            element for element in triangles if element.physical_tag == attribute
        ]
        one_owner_count = 0
        two_owner_count = 0
        mismatch_count = 0
        owner_attributes: set[int] = set()
        for triangle in members:
            owners = faces.get(tuple(sorted(triangle.node_tags)), [])
            owner_values = {tetrahedra[index].physical_tag for index in owners}
            owner_attributes.update(owner_values)
            if len(owners) == 1:
                one_owner_count += 1
            elif len(owners) == 2:
                two_owner_count += 1
            else:
                mismatch_count += 1
            owner_mismatch = any(
                (
                    (
                        attribute in expected_owners
                        and owner_values != expected_owners[attribute]
                    ),
                    (
                        attribute == 301
                        and not (len(owner_values) == 2 and 100 in owner_values)
                    ),
                    attribute == 302 and owner_values != {100},
                ),
            )
            if owner_mismatch:
                mismatch_count += 1
        named_faces.append(
            {
                "attribute": attribute,
                "element_count": len(members),
                "one_owner_count": one_owner_count,
                "two_owner_count": two_owner_count,
                "unexpected_owner_count": mismatch_count,
                "owner_attributes": sorted(owner_attributes),
            }
        )
    return {
        "format": "Gmsh MSH 2.2 ASCII",
        "node_count": len(mesh.nodes),
        "element_count": len(tetrahedra),
        "face_count": len(faces),
        "boundary_element_count": len(triangles),
        "volume_attribute_counts": {
            str(key): value for key, value in sorted(volume_counts.items())
        },
        "boundary_attribute_counts": {
            str(key): value for key, value in sorted(boundary_counts.items())
        },
        "named_faces": named_faces,
    }


def _inspect_image(contract: dict[str, Any]) -> dict[str, Any]:
    reader = contract["execution"]["reader"]
    completed = subprocess.run(
        ["docker", "image", "inspect", reader["image_tag"]],
        check=True,
        capture_output=True,
        text=True,
        timeout=30,
    )
    records = json.loads(completed.stdout)
    if len(records) != 1 or records[0]["Id"] != reader["image_id"]:
        raise ReaderV1Error("reader image ID mismatch")
    labels = records[0]["Config"]["Labels"]
    for key, value in reader["labels"].items():
        if labels.get(key) != value:
            raise ReaderV1Error(f"reader image label mismatch: {key}")
    hashed = subprocess.run(
        [
            "docker",
            "run",
            "--rm",
            "--network",
            "none",
            "--read-only",
            reader["image_tag"],
            "sha256sum",
            reader["executable"],
        ],
        check=True,
        capture_output=True,
        text=True,
        timeout=30,
    )
    executable_sha256 = hashed.stdout.split()[0]
    if executable_sha256 != reader["executable_sha256"]:
        raise ReaderV1Error("reader executable SHA-256 mismatch")
    return {
        "image_tag": reader["image_tag"],
        "image_id": reader["image_id"],
        "executable": reader["executable"],
        "executable_sha256": executable_sha256,
        "labels_verified": True,
    }


def _reader_command(contract: dict[str, Any]) -> list[str]:
    reader = contract["execution"]["reader"]
    mesh_path = _root_path(contract["mesh"]["artifact_path"])
    return [
        "docker",
        "run",
        "--rm",
        "--network",
        "none",
        "--read-only",
        "--tmpfs",
        "/tmp:rw,noexec,nosuid,size=16m",
        "--volume",
        f"{mesh_path}:/input/mesh.msh:ro",
        reader["image_tag"],
        reader["executable"],
        "--mode",
        "reader-api",
        "--mesh",
        "/input/mesh.msh",
    ]


def run_reader(
    contract: dict[str, Any],
) -> tuple[dict[str, Any], str, list[str]]:
    command = _reader_command(contract)
    completed = subprocess.run(
        command,
        check=False,
        capture_output=True,
        text=True,
        timeout=contract["execution"]["timeout_s"],
    )
    if completed.returncode != 0:
        detail = completed.stderr.strip()
        raise ReaderV1Error(f"reader process failed ({completed.returncode}): {detail}")
    if completed.stderr:
        raise ReaderV1Error("reader process emitted stderr")
    try:
        value = json.loads(completed.stdout)
    except json.JSONDecodeError as error:
        raise ReaderV1Error("reader stdout is not one JSON value") from error
    _schema_validate(value, NATIVE_SCHEMA_PATH, "reader native output")
    return value, completed.stderr, command


def _gate(
    gate_id: str,
    observed: Any,
    expected: Any,
) -> dict[str, Any]:
    return {
        "id": gate_id,
        "observed": observed,
        "operator": "==",
        "threshold": expected,
        "passed": observed == expected,
    }


def evaluate_gates(
    contract: dict[str, Any],
    audit: dict[str, Any],
    native: dict[str, Any],
) -> list[dict[str, Any]]:
    expected = contract["expected"]
    gates = [
        _gate("node-count", audit["node_count"], expected["node_count"]),
        _gate("element-count", audit["element_count"], expected["element_count"]),
        _gate(
            "boundary-element-count",
            audit["boundary_element_count"],
            expected["boundary_element_count"],
        ),
        _gate(
            "volume-attribute-counts",
            audit["volume_attribute_counts"],
            expected["volume_attribute_counts"],
        ),
        _gate(
            "boundary-attribute-counts",
            audit["boundary_attribute_counts"],
            expected["boundary_attribute_counts"],
        ),
        _gate("mfem-mesh-node-count", native["mesh"]["vertices"], audit["node_count"]),
        _gate(
            "mfem-mesh-element-count",
            native["mesh"]["elements"],
            audit["element_count"],
        ),
        _gate(
            "mfem-volume-attribute-counts",
            native["mesh"]["volume_attribute_counts"],
            audit["volume_attribute_counts"],
        ),
        _gate(
            "mfem-boundary-attribute-counts",
            native["mesh"]["boundary_attribute_counts"],
            audit["boundary_attribute_counts"],
        ),
    ]
    native_faces = {item["attribute"]: item for item in native["named_faces"]}
    for face in audit["named_faces"]:
        attribute = face["attribute"]
        prefix = f"named-face-{attribute}"
        gates.extend(
            [
                _gate(
                    f"{prefix}-python-owner-audit", face["unexpected_owner_count"], 0
                ),
                _gate(f"{prefix}-mfem-match", native_faces.get(attribute), face),
            ]
        )
    finite_elements = native["finite_element_api"]
    gates.extend(
        [
            _gate(
                "rt-current-true-dofs",
                finite_elements["current_true_dofs"],
                expected["current_true_dofs"],
            ),
            _gate(
                "l2-multiplier-true-dofs",
                finite_elements["multiplier_true_dofs"],
                expected["multiplier_true_dofs"],
            ),
            _gate(
                "reader-operations-no-form-matrix-solve",
                native["operations"],
                expected["operations"],
            ),
        ]
    )
    return gates


def _dependency_hashes() -> dict[str, str]:
    return {
        "generator_source_sha256": _sha256_file(SOURCE_PATH),
        "reader_source_sha256": _sha256_file(READER_SOURCE_PATH),
        "reader_dockerfile_sha256": _sha256_file(READER_DOCKERFILE_PATH),
        "contract_schema_sha256": _sha256_file(CONTRACT_SCHEMA_PATH),
        "native_schema_sha256": _sha256_file(NATIVE_SCHEMA_PATH),
        "report_schema_sha256": _sha256_file(REPORT_SCHEMA_PATH),
        "validation_schema_sha256": _sha256_file(VALIDATION_SCHEMA_PATH),
    }


def _write_checksums(output_dir: Path, inventory: list[str]) -> None:
    (output_dir / "SHA256SUMS").write_text(
        "".join(
            f"{_sha256_file(output_dir / relative)}  {relative}\n"
            for relative in sorted(inventory)
        ),
        encoding="utf-8",
    )


def _read_checksums(path: Path) -> dict[str, str]:
    result: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        digest, relative = line.split("  ", 1)
        if relative in result:
            raise ReaderV1Error(f"duplicate checksum path: {relative}")
        result[relative] = digest
    return result


def _validate_run(
    contract_path: Path,
    output_dir: Path,
    *,
    inventory_required: bool,
) -> dict[str, Any]:
    contract = load_contract(contract_path)
    inventory = {
        "README.md",
        "benchmark.json",
        "command.json",
        "mesh-audit.json",
        "reader.json",
        "reader.stderr.log",
        "report.json",
        "validation-report.json",
    }
    if inventory_required:
        checksums = _read_checksums(output_dir / "SHA256SUMS")
        if set(checksums) != inventory:
            raise ReaderV1Error("reader v1 checksum inventory changed")
        for relative, expected in checksums.items():
            if _sha256_file(output_dir / relative) != expected:
                raise ReaderV1Error(f"reader v1 artifact hash changed: {relative}")
        actual = {path.name for path in output_dir.iterdir() if path.is_file()}
        if actual != inventory | {"SHA256SUMS"}:
            raise ReaderV1Error("reader v1 file inventory changed")
    if load_json(output_dir / "benchmark.json") != contract:
        raise ReaderV1Error("reader v1 benchmark snapshot changed")
    report = load_json(output_dir / "report.json")
    _schema_validate(report, REPORT_SCHEMA_PATH, "reader v1 report")
    audit = audit_mesh(contract)
    if audit != load_json(output_dir / "mesh-audit.json"):
        raise ReaderV1Error("independent mesh reader audit changed")
    producer = _inspect_image(contract)
    native, stderr, command = run_reader(contract)
    if stderr or native != load_json(output_dir / "reader.json"):
        raise ReaderV1Error("independent MFEM reader rerun changed")
    gates = evaluate_gates(contract, audit, native)
    if not all(gate["passed"] for gate in gates):
        failed = next(gate["id"] for gate in gates if not gate["passed"])
        raise ReaderV1Error(f"independent reader gate failed: {failed}")
    if report["gates"] != gates or report["status"] != "accepted-reader-api-preflight":
        raise ReaderV1Error("reader v1 report gate/status values changed")
    expected_report_sections = {
        "benchmark": {
            "id": contract["id"],
            "semantic_sha256": sha256_json(contract),
            "file_sha256": _sha256_file(output_dir / "benchmark.json"),
        },
        "bindings": {
            "current_transfer_contract_sha256": contract["current_transfer_contract"][
                "sha256"
            ],
            "fixture_sha256": contract["input_fixture"]["sha256"],
            "mesh_manifest_sha256": contract["mesh"]["manifest_sha256"],
            "mesh_sha256": contract["mesh"]["artifact_sha256"],
            "topology_sha256": contract["mesh"]["topology_sha256"],
        },
        "dependencies": {
            "mfem_version": "4.9.0",
            "mfem_commit": contract["dependencies"]["mfem_commit"],
            **_dependency_hashes(),
        },
        "producer": producer,
        "reader": {
            "command": command,
            "stderr_byte_length": 0,
            "result": native,
        },
        "mesh_audit": audit,
        "successor_policy": {
            "reader_api_compatible": True,
            "transfer_solve_permitted": False,
            "accepted_direct_3d_source_present": False,
        },
        "operations": contract["expected"]["operations"],
        "limitations": contract["limitations"],
    }
    for key, expected in expected_report_sections.items():
        if report[key] != expected:
            raise ReaderV1Error(f"reader v1 report section changed: {key}")
    validation = {
        "$schema": VALIDATION_SCHEMA_URI,
        "schema_version": "mfem-current-transfer-reader-api-validation/v1",
        "benchmark": report["benchmark"],
        "report_sha256": _sha256_file(output_dir / "report.json"),
        "mesh_sha256": contract["mesh"]["artifact_sha256"],
        "checks": {
            "current_transfer_contract_reopened": True,
            "mesh_seam_v1_reopened": True,
            "predecessor_preflight_reopened": True,
            "mesh_topology_recomputed": True,
            "mfem_reader_rerun": True,
            "submesh_created": False,
            "grid_function_created": False,
            "form_created": False,
            "matrix_created": False,
            "assembly_performed": False,
            "solve_performed": False,
        },
        "gate_count": len(gates),
        "status": "accepted-independent-reader-reopen",
    }
    _schema_validate(validation, VALIDATION_SCHEMA_PATH, "reader v1 validation")
    return validation


def generate(
    contract_path: Path = CONTRACT_PATH,
    output_dir: Path = DEFAULT_OUTPUT_DIR,
) -> dict[str, Any]:
    contract = load_contract(contract_path)
    if output_dir.exists():
        raise ReaderV1Error(f"output directory already exists: {output_dir}")
    producer = _inspect_image(contract)
    output_dir.mkdir(parents=True)
    write_json(output_dir / "benchmark.json", contract)
    write_json(
        output_dir / "command.json",
        {
            "schema_version": "mfem-current-transfer-reader-api-command/v1",
            "canonical_command": CANONICAL_COMMAND,
            "operations": contract["expected"]["operations"],
        },
    )
    audit = audit_mesh(contract)
    write_json(output_dir / "mesh-audit.json", audit)
    native, stderr, command = run_reader(contract)
    write_json(output_dir / "reader.json", native)
    (output_dir / "reader.stderr.log").write_text(stderr, encoding="utf-8")
    gates = evaluate_gates(contract, audit, native)
    passed = all(gate["passed"] for gate in gates)
    report = {
        "$schema": REPORT_SCHEMA_URI,
        "schema_version": "mfem-current-transfer-reader-api-report/v1",
        "benchmark": {
            "id": contract["id"],
            "semantic_sha256": sha256_json(contract),
            "file_sha256": _sha256_file(output_dir / "benchmark.json"),
        },
        "claim_level": contract["claim_level"],
        "bindings": {
            "current_transfer_contract_sha256": contract["current_transfer_contract"][
                "sha256"
            ],
            "fixture_sha256": contract["input_fixture"]["sha256"],
            "mesh_manifest_sha256": contract["mesh"]["manifest_sha256"],
            "mesh_sha256": contract["mesh"]["artifact_sha256"],
            "topology_sha256": contract["mesh"]["topology_sha256"],
        },
        "dependencies": {
            "mfem_version": "4.9.0",
            "mfem_commit": contract["dependencies"]["mfem_commit"],
            **_dependency_hashes(),
        },
        "producer": producer,
        "reader": {
            "command": command,
            "stderr_byte_length": len(stderr.encode()),
            "result": native,
        },
        "mesh_audit": audit,
        "gates": gates,
        "status": (
            "accepted-reader-api-preflight"
            if passed
            else "rejected-reader-api-preflight"
        ),
        "successor_policy": {
            "reader_api_compatible": passed,
            "transfer_solve_permitted": False,
            "accepted_direct_3d_source_present": False,
        },
        "operations": contract["expected"]["operations"],
        "limitations": contract["limitations"],
    }
    _schema_validate(report, REPORT_SCHEMA_PATH, "reader v1 report")
    write_json(output_dir / "report.json", report)
    if not passed:
        failed = next(gate["id"] for gate in gates if not gate["passed"])
        raise ReaderV1Error(f"reader v1 rejected: {failed}")
    (output_dir / "README.md").write_text(
        f"""# Closed-circuit current-transfer reader/API v1

Status: **accepted at reader/API preflight only** ({len(gates)}/{len(gates)}
gates). The current transfer contract SHA-256 is
`{contract["current_transfer_contract"]["sha256"]}` and the immutable nominal
mesh SHA-256 is `{contract["mesh"]["artifact_sha256"]}`.

Pinned MFEM 4.9 loaded 13 volume attributes and 14 named-face attributes,
reopened the twelve two-owner interfaces plus conductor/air and air/outer
faces, and instantiated the declared RT(1) and L2(1) spaces. It created no
submesh, GridFunction, form, matrix, operator, assembly, or solve.

This hash-distinct run preserves the older API-preflight bytes. It refreshes
only the reader/compiler seam against the current fixture and immutable
mesh-seam-v1. It cannot activate current transfer without an accepted direct-3D
semiconductor source.

Producing command:

```sh
{CANONICAL_COMMAND}
```
""",
        encoding="utf-8",
    )
    validation = _validate_run(contract_path, output_dir, inventory_required=False)
    write_json(output_dir / "validation-report.json", validation)
    inventory = [
        "README.md",
        "benchmark.json",
        "command.json",
        "mesh-audit.json",
        "reader.json",
        "reader.stderr.log",
        "report.json",
        "validation-report.json",
    ]
    _write_checksums(output_dir, inventory)
    _validate_run(contract_path, output_dir, inventory_required=True)
    return report


def validate(
    contract_path: Path = CONTRACT_PATH,
    output_dir: Path = DEFAULT_OUTPUT_DIR,
) -> dict[str, Any]:
    value = _validate_run(contract_path, output_dir, inventory_required=True)
    if value != load_json(output_dir / "validation-report.json"):
        raise ReaderV1Error("stored reader validation report changed")
    return value


def _main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    for name in ("preflight", "generate", "validate"):
        command = subparsers.add_parser(name)
        command.add_argument("--benchmark", type=Path, default=CONTRACT_PATH)
        if name != "preflight":
            command.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    arguments = parser.parse_args()
    if arguments.command == "preflight":
        result = preflight(arguments.benchmark)
    elif arguments.command == "generate":
        result = generate(arguments.benchmark, arguments.output_dir)
    else:
        result = validate(arguments.benchmark, arguments.output_dir)
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(_main())
