from __future__ import annotations

import copy
import hashlib
import math
import shutil
import struct
from pathlib import Path

import pytest
from jsonschema import Draft202012Validator
from jsonschema.exceptions import ValidationError

from physics_visualisations.io import load_json, write_json
from physics_visualisations.mfem_viewer_sampling import (
    ADAPTER_SOURCE_PATH,
    BASE_IMAGE_ID,
    BUNDLE_SCHEMA_PATH,
    CONTRACT_PATH,
    CONTRACT_SCHEMA_PATH,
    FAILURE_SCHEMA_PATH,
    MFEM_COMMIT,
    OBSERVABLES_SCHEMA_PATH,
    REQUEST_SCHEMA_PATH,
    MFEMViewerSamplingError,
    finalize_sampling_bundle,
    load_sampling_contract,
    record_sampling_failure,
    validate_sampler_description,
    validate_sampling_bundle,
    validate_sampling_request,
)


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _reference(root: Path, path: Path) -> dict:
    return {
        "path": path.relative_to(root).as_posix(),
        "sha256": _sha(path),
        "byte_length": path.stat().st_size,
    }


def _write_values(path: Path, code: str, values: list[float | int]) -> None:
    path.write_bytes(b"".join(struct.pack("<" + code, value) for value in values))


def _fixture(root: Path) -> tuple[Path, Path, Path]:
    root.mkdir(parents=True, exist_ok=True)
    contract_copy = root / "mfem-viewer-sampling-v0.json"
    shutil.copyfile(CONTRACT_PATH, contract_copy)
    combined = root / "combined.json"
    magnetics = root / "magnetics.json"
    mesh = root / "mesh.mesh"
    a_raw = root / "A.gf"
    b_raw = root / "B.gf"
    executable = root / "mfem-viewer-sampler"
    for path, value in (
        (combined, b"synthetic combined control\n"),
        (magnetics, b"synthetic magnetics control\n"),
        (mesh, b"synthetic MFEM mesh control\n"),
        (a_raw, b"synthetic A GridFunction control\n"),
        (b_raw, b"synthetic B GridFunction control\n"),
        (executable, b"synthetic executable control\n"),
    ):
        path.write_bytes(value)
    topology_sha = _sha(mesh)
    contract = load_sampling_contract()
    request = {
        "$schema": "schemas/mfem-viewer-sampling-request.schema.json",
        "schema_version": "mfem-viewer-sampling-request/v0",
        "id": "synthetic-mfem-browser-sampling-control",
        "status": "ready-to-sample-accepted-source",
        "contract": _reference(root, contract_copy),
        "source": {
            "combined_index": _reference(root, combined),
            "magnetics_index": _reference(root, magnetics),
            "magnetics_validation_report_sha256": "1" * 64,
            "current_transfer_report_sha256": "2" * 64,
            "current_field_sha256": "3" * 64,
            "topology_sha256": topology_sha,
            "mesh": _reference(root, mesh),
            "magnetic_vector_potential": {
                "artifact": _reference(root, a_raw),
                "unit": "T*m",
                "association": "Nedelec-Hcurl-grid-function",
                "basis_family": "Nedelec",
                "basis_order": 1,
                "value_type": "float64",
                "component_names": ["x", "y", "z"],
                "topology_sha256": topology_sha,
            },
            "magnetic_flux_density": {
                "artifact": _reference(root, b_raw),
                "unit": "T",
                "association": "Raviart-Thomas-Hdiv-grid-function",
                "basis_family": "Raviart-Thomas",
                "basis_order": 1,
                "value_type": "float64",
                "component_names": ["x", "y", "z"],
                "topology_sha256": topology_sha,
            },
        },
        "state": {
            "id": "forward-0p1V",
            "semiconductor_state_id": "forward-0p1V",
            "bias": {
                "anode_v": 0.1,
                "cathode_v": 0.0,
                "anode_minus_cathode_v": 0.1,
            },
        },
        "runtime": {
            "owner": "MFEM",
            "version": "4.9",
            "commit": MFEM_COMMIT,
            "base_image_id": BASE_IMAGE_ID,
            "sampler_image_id": "sha256:" + "4" * 64,
            "executable_sha256": _sha(executable),
            "adapter_source_sha256": contract["runtime"]["adapter_source"]["sha256"],
            "runner_source_sha256": contract["runtime"]["runner_source"]["sha256"],
            "mpi_ranks": 1,
            "threads": 1,
            "timeout_s": 600,
        },
        "outputs": [
            "sampler-observables.json",
            "mesh.positions.f64le",
            "mesh.positions.f32le",
            "mesh.tetrahedra.u32le",
            "mesh.attributes.u32le",
            "mesh.cell-centers.f64le",
            "A.cells.f64le",
            "A.cells.f32le",
            "B.cells.f64le",
            "B.cells.f32le",
        ],
        "claims": {
            "physics_solve_performed": False,
            "native_grid_functions_replaced": False,
            "field_lines_generated": False,
            "accepted_browser_artifact_exists": False,
        },
    }
    request_path = root / "sampling-request.json"
    write_json(request_path, request)

    output = root / "browser"
    output.mkdir()
    positions = [
        0.0,
        0.0,
        0.0,
        1.0,
        0.0,
        0.0,
        0.0,
        1.0,
        0.0,
        0.0,
        0.0,
        1.0,
    ]
    _write_values(output / "mesh.positions.f64le", "d", positions)
    _write_values(output / "mesh.positions.f32le", "f", positions)
    _write_values(output / "mesh.tetrahedra.u32le", "I", [0, 1, 2, 3])
    _write_values(output / "mesh.attributes.u32le", "I", [7])
    _write_values(output / "mesh.cell-centers.f64le", "d", [0.25, 0.25, 0.25])
    a_values = [1.0e-8, -2.0e-8, 3.0e-8]
    b_values = [4.0e-6, 5.0e-6, -6.0e-6]
    _write_values(output / "A.cells.f64le", "d", a_values)
    _write_values(output / "A.cells.f32le", "f", a_values)
    _write_values(output / "B.cells.f64le", "d", b_values)
    _write_values(output / "B.cells.f32le", "f", b_values)
    observables = {
        "schema_version": "mfem-viewer-sampler-observables/v0",
        "adapter_contract": "mfem-viewer-sampler/v0",
        "adapter_source_sha256": contract["runtime"]["adapter_source"]["sha256"],
        "mfem": {
            "version": "4.9.0",
            "commit": MFEM_COMMIT,
            "scalar": "float64",
        },
        "mesh": {
            "dimension": 3,
            "space_dimension": 3,
            "node_count": 4,
            "cell_count": 1,
            "element": "tetrahedron",
            "geometry_order": 1,
        },
        "fields": {
            "magnetic_vector_potential": {
                "finite_element_collection": "ND_3D_P1",
                "vector_dimension": 3,
                "sample_count": 1,
            },
            "magnetic_flux_density": {
                "finite_element_collection": "RT_3D_P0",
                "vector_dimension": 3,
                "sample_count": 1,
            },
        },
        "operations": {
            "solve_performed": False,
            "projection_performed": False,
            "averaging_performed": False,
            "rescaling_performed": False,
            "field_lines_generated": False,
        },
    }
    write_json(output / "sampler-observables.json", observables)
    return request_path, output, root / "mfem-viewer-sampling-index.json"


def test_contract_and_all_new_schemas_are_strict_and_no_output() -> None:
    contract = load_sampling_contract()
    assert contract["status"] == "contract-only-no-producer-output"
    assert _sha(ADAPTER_SOURCE_PATH) == contract["runtime"]["adapter_source"]["sha256"]
    for schema_path in (
        CONTRACT_SCHEMA_PATH,
        REQUEST_SCHEMA_PATH,
        OBSERVABLES_SCHEMA_PATH,
        BUNDLE_SCHEMA_PATH,
        FAILURE_SCHEMA_PATH,
    ):
        Draft202012Validator.check_schema(load_json(schema_path))
    mutated = copy.deepcopy(contract)
    mutated["field_sampling"]["magnetic_vector_potential"]["unit"] = "T"
    with pytest.raises(ValidationError):
        Draft202012Validator(load_json(CONTRACT_SCHEMA_PATH)).validate(mutated)


def test_compile_time_sampler_description_is_exact() -> None:
    contract = load_sampling_contract()
    validate_sampler_description(
        {
            "adapter_contract": "mfem-viewer-sampler/v0",
            "adapter_source_sha256": contract["runtime"]["adapter_source"]["sha256"],
            "mfem_version": "4.9.0",
            "mfem_commit": MFEM_COMMIT,
            "scalar": "float64",
            "mpi_ranks": 1,
        }
    )
    with pytest.raises(MFEMViewerSamplingError, match="description changed"):
        validate_sampler_description(
            {
                "adapter_contract": "mfem-viewer-sampler/v0",
                "adapter_source_sha256": "0" * 64,
                "mfem_version": "4.9.0",
                "mfem_commit": MFEM_COMMIT,
                "scalar": "float64",
                "mpi_ranks": 1,
            }
        )


def test_synthetic_control_proves_float64_float32_and_associations(
    tmp_path: Path,
) -> None:
    request_path, output, index_path = _fixture(tmp_path)
    validate_sampling_request(request_path, require_source_admission=False)
    index = finalize_sampling_bundle(
        request_path,
        output_dir=output,
        index_path=index_path,
        require_source_admission=False,
    )
    assert index["status"] == "synthetic-control-only"
    assert index["authoritative"]["magnetic_vector_potential"]["association"] == (
        "Nedelec-Hcurl-grid-function"
    )
    assert index["fields"]["magnetic_vector_potential"]["browser_association"] == "cell"
    assert index["browser_mesh"]["positions_analysis"]["association"] == "node"
    assert index["browser_mesh"]["cell_centers_analysis"]["dtype"] == "float64"
    assert index["rendering_policy"]["field_lines_available"] is False
    validate_sampling_bundle(index_path, require_source_admission=False)


@pytest.mark.parametrize(
    ("mutation", "message"),
    [
        ("state", "bundle state metadata changed"),
        ("source", "current_field_sha256 changed"),
        ("topology", "topology_sha256 changed"),
        ("association", "authoritative magnetic_flux_density association changed"),
        ("derived_topology", "derived magnetic_flux_density topology changed"),
        ("shape", "derived magnetic_flux_density analysis metadata changed"),
        ("threshold", "derived magnetic_flux_density error threshold changed"),
        ("runtime", "bundle runtime provenance changed"),
    ],
)
def test_state_source_topology_and_native_association_mutations_fail(
    tmp_path: Path, mutation: str, message: str
) -> None:
    request_path, output, index_path = _fixture(tmp_path)
    index = finalize_sampling_bundle(
        request_path,
        output_dir=output,
        index_path=index_path,
        require_source_admission=False,
    )
    changed = copy.deepcopy(index)
    if mutation == "state":
        changed["state"]["id"] = "another-state"
    elif mutation == "source":
        changed["source"]["current_field_sha256"] = "9" * 64
    elif mutation == "topology":
        changed["source"]["topology_sha256"] = "8" * 64
    elif mutation == "association":
        changed["authoritative"]["magnetic_flux_density"]["association"] = (
            "Nedelec-Hcurl-grid-function"
        )
    elif mutation == "derived_topology":
        changed["fields"]["magnetic_flux_density"]["topology_sha256"] = "7" * 64
    elif mutation == "shape":
        changed["fields"]["magnetic_flux_density"]["analysis"]["shape"] = [3, 1]
    elif mutation == "threshold":
        changed["fields"]["magnetic_flux_density"]["render_error"]["threshold"] = 0.1
    else:
        changed["runtime"]["sampler_image_id"] = "sha256:" + "6" * 64
    write_json(index_path, changed)
    with pytest.raises(MFEMViewerSamplingError, match=message):
        validate_sampling_bundle(index_path, require_source_admission=False)


def test_render_value_must_be_exact_float32_cast(tmp_path: Path) -> None:
    request_path, output, index_path = _fixture(tmp_path)
    _write_values(output / "B.cells.f32le", "f", [4.1e-6, 5.0e-6, -6.0e-6])
    with pytest.raises(MFEMViewerSamplingError, match="exact float32 cast"):
        finalize_sampling_bundle(
            request_path,
            output_dir=output,
            index_path=index_path,
            require_source_admission=False,
        )


def test_nonfinite_analysis_and_invalid_tetrahedron_fail(tmp_path: Path) -> None:
    request_path, output, index_path = _fixture(tmp_path)
    _write_values(output / "A.cells.f64le", "d", [math.nan, 2.0, 3.0])
    with pytest.raises(MFEMViewerSamplingError, match="must be finite"):
        finalize_sampling_bundle(
            request_path,
            output_dir=output,
            index_path=index_path,
            require_source_admission=False,
        )

    request_path, output, index_path = _fixture(tmp_path / "second")
    _write_values(output / "mesh.tetrahedra.u32le", "I", [0, 1, 2, 9])
    with pytest.raises(MFEMViewerSamplingError, match="topology is invalid"):
        finalize_sampling_bundle(
            request_path,
            output_dir=output,
            index_path=index_path,
            require_source_admission=False,
        )


def test_request_raw_hash_and_bias_mutations_fail(tmp_path: Path) -> None:
    request_path, _, _ = _fixture(tmp_path)
    request = load_json(request_path)
    request["source"]["magnetic_vector_potential"]["artifact"]["sha256"] = "0" * 64
    write_json(request_path, request)
    with pytest.raises(MFEMViewerSamplingError, match="hash mismatch"):
        validate_sampling_request(request_path, require_source_admission=False)

    request_path, _, _ = _fixture(tmp_path / "second")
    request = load_json(request_path)
    request["state"]["bias"]["anode_minus_cathode_v"] = 0.2
    write_json(request_path, request)
    with pytest.raises(MFEMViewerSamplingError, match="bias convention"):
        validate_sampling_request(request_path, require_source_admission=False)


def test_schema_forbids_fake_field_lines_and_node_relabelling(tmp_path: Path) -> None:
    request_path, output, index_path = _fixture(tmp_path)
    index = finalize_sampling_bundle(
        request_path,
        output_dir=output,
        index_path=index_path,
        require_source_admission=False,
    )
    index["rendering_policy"]["field_lines_available"] = True
    write_json(index_path, index)
    with pytest.raises(MFEMViewerSamplingError, match="schema violation"):
        validate_sampling_bundle(index_path, require_source_admission=False)

    request_path, output, index_path = _fixture(tmp_path / "second")
    index = finalize_sampling_bundle(
        request_path,
        output_dir=output,
        index_path=index_path,
        require_source_admission=False,
    )
    index["fields"]["magnetic_flux_density"]["browser_association"] = "node"
    write_json(index_path, index)
    with pytest.raises(MFEMViewerSamplingError, match="schema violation"):
        validate_sampling_bundle(index_path, require_source_admission=False)


def test_failure_package_is_rejected_checksummed_and_removes_index(
    tmp_path: Path,
) -> None:
    request_path, output, index_path = _fixture(tmp_path)
    index_path.write_text("must be removed", encoding="utf-8")
    failure = record_sampling_failure(
        output,
        request_path=request_path,
        reason="nonzero-exit",
        message="synthetic process failure",
        command=["mfem-viewer-sampler", "--synthetic-control"],
        returncode=17,
        timed_out=False,
    )
    assert failure["status"] == "rejected"
    assert failure["accepted_bundle_emitted"] is False
    assert not index_path.exists()
    Draft202012Validator(load_json(FAILURE_SCHEMA_PATH)).validate(
        load_json(output / "failure.json")
    )
    checksums = (output / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    assert checksums == sorted(checksums, key=lambda line: line.split("  ", 1)[1])
    for line in checksums:
        digest, name = line.split("  ", 1)
        assert digest == _sha(output / name)
