from __future__ import annotations

import copy
import hashlib
from dataclasses import dataclass
from pathlib import Path

import pytest

from physics_visualisations import combined_bundle
from physics_visualisations.combined_bundle import (
    COMBINED_SCHEMA_PATH,
    COMPOSITION_REPORT_SCHEMA_PATH,
    CombinedBundleContractError,
    compose_combined_bundle,
    publish_combined_bundle,
    validate_combined_bundle,
)
from physics_visualisations.io import load_json, write_json

ROOT = Path(__file__).resolve().parents[1]


@dataclass(frozen=True)
class SyntheticChain:
    root: Path
    semiconductor_path: Path
    semiconductor_sha256: str
    transfer_path: Path
    transfer_sha256: str
    magnetics_path: Path
    magnetics_sha256: str
    output_path: Path
    state_id: str


def _write_bytes(path: Path, value: bytes) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(value)
    return hashlib.sha256(value).hexdigest()


def _gate(identifier: str) -> dict:
    return {
        "id": identifier,
        "passed": True,
        "observed": 0.0,
        "threshold": 1e-10,
        "comparison": "<=",
        "unit": "relative",
    }


def _artifact(path: str, sha256: str) -> dict:
    return {"path": path, "sha256": sha256}


def _magnetic_field(
    *,
    name: str,
    meaning: str,
    association: str,
    topology_reference: str,
    unit: str,
    basis_family: str,
    artifact: dict,
) -> dict:
    return {
        "name": name,
        "meaning": meaning,
        "association": association,
        "topology_reference": topology_reference,
        "component_names": ["x", "y", "z"],
        "unit": unit,
        "basis_family": basis_family,
        "basis_order": 1,
        "value_type": "float64",
        "analysis": artifact,
        "source_operation": "MFEM GridFunction export without reassociation",
        "orientation": "right-handed Cartesian components in the owning FE space",
    }


def _build_chain(tmp_path: Path) -> SyntheticChain:
    state_id = "forward-0p1V"
    root = tmp_path / "combined"
    semiconductor_dir = root / "semiconductor"
    semiconductor_report_path = semiconductor_dir / "validation-report.json"
    semiconductor_report_sha = write_json(
        semiconductor_report_path,
        {
            "status": "accepted",
            "claim_level": "mesh-refined-3d-symmetry",
            "gates": [_gate("direct-3d-control")],
        },
    )
    state_chunk_sha = _write_bytes(
        semiconductor_dir / "states" / f"{state_id}.analysis.bin",
        b"synthetic direct-3d float64 control",
    )
    mesh_chunk_sha = _write_bytes(
        semiconductor_dir / "mesh.analysis.bin",
        b"synthetic direct-3d topology control",
    )
    semiconductor = {
        "schema_version": "field-bundle-index/v0",
        "benchmark": {
            "id": "pn-junction-3d-symmetry-study-v1",
            "schema_version": "benchmark-3d-symmetry-study/v1",
            "sha256": "1" * 64,
        },
        "mesh": {
            "dimension": 3,
            "coordinate_unit": "m",
            "axes": ["x", "y", "z"],
            "analysis_chunk": {
                "path": "mesh.analysis.bin",
                "sha256": mesh_chunk_sha,
            },
            "render_geometry": {"analysis_values_authoritative": True},
        },
        "states": [
            {
                "id": state_id,
                "bias": {
                    "anode_v": 0.1,
                    "cathode_v": 0.0,
                    "anode_minus_cathode_v": 0.1,
                },
                "analysis_chunk": {
                    "path": f"states/{state_id}.analysis.bin",
                    "sha256": state_chunk_sha,
                },
                "fields": {
                    "potential": {
                        "name": "electrostatic potential",
                        "association": "node",
                        "topology_reference": "mesh.arrays.nodes",
                        "component_names": ["value"],
                        "unit": "V",
                        "basis_order": 1,
                        "analysis": {"dtype": "float64-le"},
                    },
                    "total_current_density": {
                        "name": "total conventional current density",
                        "association": "element-edge",
                        "topology_reference": "mesh.arrays.element_edges",
                        "component_names": ["x", "y", "z"],
                        "unit": "A/m^2",
                        "basis_order": 0,
                        "analysis": {"dtype": "float64-le"},
                    },
                },
                "terminals": {
                    "anode": {
                        "electron_current_density_a_per_m2": 1.25,
                        "hole_current_density_a_per_m2": 0.75,
                        "total_current_density_a_per_m2": 2.0,
                        "outward_normal_sign": -1,
                    },
                    "cathode": {
                        "electron_current_density_a_per_m2": -1.25,
                        "hole_current_density_a_per_m2": -0.75,
                        "total_current_density_a_per_m2": -2.0,
                        "outward_normal_sign": 1,
                    },
                },
                "diagnostics": {
                    "terminal_balance_relative": 0.0,
                    "current_uniformity": 0.0,
                    "transverse_vector_component_relative": 0.0,
                },
            }
        ],
        "validation": {
            "status": "accepted",
            "claim_level": "mesh-refined-3d-symmetry",
            "report_path": "validation-report.json",
            "report_sha256": semiconductor_report_sha,
            "gates": [_gate("direct-3d-control")],
        },
    }
    semiconductor_path = semiconductor_dir / "field-bundle-index.json"
    semiconductor_sha = write_json(semiconductor_path, semiconductor)

    mesh_sha = _write_bytes(root / "transfer" / "closed-circuit.msh", b"gmsh")
    current_sha = _write_bytes(root / "transfer" / "current.gf", b"hdiv")
    transfer_environment_sha = _write_bytes(
        root / "transfer" / "environment.json", b"mfem-transfer-env"
    )
    transfer_contract_sha = hashlib.sha256(
        (
            ROOT / "benchmarks" / "pn-junction-closed-circuit-transfer-v0.json"
        ).read_bytes()
    ).hexdigest()
    transfer_contract = load_json(
        ROOT / "benchmarks" / "pn-junction-closed-circuit-transfer-v0.json"
    )
    interface_fluxes = [
        {
            "interface_id": interface["id"],
            "forward_integrated_current_a": 2e-12,
            "relative_error": 0.0,
        }
        for interface in transfer_contract["topology"]["interfaces"]
    ]
    transfer = {
        "$schema": "../../schemas/current-transfer-report.schema.json",
        "schema_version": "current-transfer-report/v0",
        "benchmark": {
            "id": "pn-junction-closed-circuit-transfer-v0",
            "sha256": transfer_contract_sha,
        },
        "status": "accepted",
        "claim_level": "closed-circuit-current-transfer",
        "source": {
            "kind": "accepted-direct-3d-semiconductor",
            "index": _artifact(
                "semiconductor/field-bundle-index.json", semiconductor_sha
            ),
            "validation_report": _artifact(
                "semiconductor/validation-report.json", semiconductor_report_sha
            ),
            "selected_state_id": state_id,
            "state_analysis_chunk": _artifact(
                f"semiconductor/states/{state_id}.analysis.bin", state_chunk_sha
            ),
            "terminal_current_density_a_per_m2": {
                "anode": 2.0,
                "cathode": -2.0,
                "unit": "A/m^2",
            },
            "diagnostics": {
                "terminal_balance_relative": 0.0,
                "current_uniformity_relative": 0.0,
                "transverse_component_relative": 0.0,
            },
            "axis_current_density_a_per_m2": 2.0,
            "cycle_current_a": 2e-12,
        },
        "mesh": {
            "generator": "Gmsh",
            "version": "4.15.2",
            "format": "MSH-2.2",
            "coordinate_unit": "m",
            "artifact": _artifact("transfer/closed-circuit.msh", mesh_sha),
            "conformal": True,
            "region_physical_tags": {
                region["id"]: index + 1
                for index, region in enumerate(transfer_contract["geometry"]["regions"])
            },
            "interface_physical_tags": {
                interface["id"]: index + 101
                for index, interface in enumerate(
                    transfer_contract["topology"]["interfaces"]
                )
            },
        },
        "transfer": {
            "owner": "MFEM",
            "version": "4.9",
            "finite_element_family": "Raviart-Thomas",
            "finite_element_space": "H(div)",
            "order": 1,
            "algebra_owner": "MFEM/Hypre",
            "linear_solver": "synthetic contract control",
            "relative_residual": 0.0,
            "converged": True,
            "iteration_count": 1,
            "maximum_iterations": 10,
            "project_owned_numerical_core": False,
        },
        "current_field": {
            "name": "closed_circuit_total_conventional_current_density",
            "meaning": "stationary closed-circuit total conventional current density",
            "unit": "A/m^2",
            "association": "Raviart-Thomas-Hdiv-grid-function",
            "basis_family": "Raviart-Thomas",
            "basis_order": 1,
            "value_type": "float64",
            "component_names": ["x", "y", "z"],
            "artifact": _artifact("transfer/current.gf", current_sha),
            "topology_reference": "mesh.artifact",
            "topology_sha256": mesh_sha,
            "post_solve_rescaled": False,
        },
        "interface_fluxes": interface_fluxes,
        "compatibility": {
            "unit": "A",
            "exterior_normal_flux_a": 0.0,
            "integrated_volume_divergence_a": 0.0,
            "net_compatibility_residual_a": 0.0,
            "weak_divergence_relative_error": 0.0,
        },
        "gates": [
            {
                "id": gate_id,
                "passed": True,
                "observed": observed,
                "threshold": transfer_contract["acceptance"][threshold_key],
                "comparison": "<=",
                "unit": "relative",
            }
            for gate_id, observed, threshold_key in (
                (
                    "source-terminal-balance-relative",
                    0.0,
                    "source_terminal_balance_relative",
                ),
                (
                    "source-current-uniformity-relative",
                    0.0,
                    "source_current_uniformity_relative",
                ),
                (
                    "source-transverse-component-relative",
                    0.0,
                    "source_transverse_component_relative",
                ),
                (
                    "interface-current-max-relative-error",
                    0.0,
                    "interface_current_relative_error",
                ),
                (
                    "exterior-flux-relative-error",
                    0.0,
                    "exterior_flux_relative_error",
                ),
                (
                    "weak-divergence-relative-error",
                    0.0,
                    "weak_divergence_relative_error",
                ),
                (
                    "mixed-linear-relative-residual",
                    0.0,
                    "mixed_linear_relative_residual",
                ),
            )
        ],
        "provenance": {
            "canonical_command": "synthetic fixture only",
            "thread_count": 1,
            "environment": _artifact(
                "transfer/environment.json", transfer_environment_sha
            ),
            "hash_algorithm": "sha256",
        },
        "warnings": [],
        "limitations": ["Ephemeral synthetic contract fixture; no physics claim."],
    }
    transfer_path = root / "current-transfer-report.json"
    transfer_sha = write_json(transfer_path, transfer)

    magnetic_environment_sha = _write_bytes(
        root / "magnetics" / "environment.json", b"mfem-magnetics-env"
    )
    a_sha = _write_bytes(root / "magnetics" / "a.gf", b"hcurl-a")
    b_sha = _write_bytes(root / "magnetics" / "b.gf", b"hdiv-b")
    magnetic_benchmark_path = (
        ROOT / "benchmarks" / "pn-junction-closed-circuit-magnetics-v0.json"
    )
    magnetic_benchmark_sha = _write_bytes(
        root / "magnetics" / "benchmark.json",
        magnetic_benchmark_path.read_bytes(),
    )
    magnetic_benchmark = load_json(magnetic_benchmark_path)
    magnetic_gates = [
        {
            **gate,
            "passed": True,
            "observed": 0.0,
        }
        for gate in magnetic_benchmark["acceptance"]["required_gates"]
    ]
    magnetic_solver = {
        "name": "MFEM",
        "version": "4.9",
        "source_revision": "d" * 40,
        "finite_element_library": "MFEM/Hypre",
    }
    magnetic_report = {
        "$schema": "../../schemas/magnetics-validation-report.schema.json",
        "schema_version": "magnetics-validation-report/v0",
        "status": "accepted",
        "claim_level": "closed-circuit-diode-self-field",
        "benchmark": {
            "id": "pn-junction-closed-circuit-magnetics-v0",
            "sha256": magnetic_benchmark_sha,
        },
        "source": {
            "current_transfer_report_sha256": transfer_sha,
            "current_field_sha256": current_sha,
            "current_mesh_sha256": mesh_sha,
            "selected_semiconductor_state_id": state_id,
            "cycle_current_a": 2e-12,
        },
        "solver": magnetic_solver,
        "state": {
            "id": state_id,
            "bias": {
                "anode_v": 0.1,
                "cathode_v": 0.0,
                "anode_minus_cathode_v": 0.1,
            },
        },
        "gates": magnetic_gates,
        "limitations": ["Ephemeral synthetic contract fixture; no physics claim."],
    }
    magnetic_report_path = root / "magnetics" / "validation-report.json"
    magnetic_report_sha = write_json(magnetic_report_path, magnetic_report)
    magnetics = {
        "$schema": "../../schemas/magnetics-field-bundle-index.schema.json",
        "schema_version": "magnetics-field-bundle-index/v0",
        "benchmark": {
            "id": "pn-junction-closed-circuit-magnetics-v0",
            "path": "magnetics/benchmark.json",
            "sha256": magnetic_benchmark_sha,
        },
        "provenance": {
            "producer": "physics-visualisations",
            "canonical_command": "synthetic fixture only",
            "solver": {
                **magnetic_solver,
            },
            "environment": _artifact(
                "magnetics/environment.json", magnetic_environment_sha
            ),
            "hash_algorithm": "sha256",
        },
        "source": {
            "kind": "accepted-closed-circuit-current-transfer",
            "current_transfer_report": _artifact(
                "current-transfer-report.json", transfer_sha
            ),
            "selected_semiconductor_state_id": state_id,
            "cycle_current_a": 2e-12,
            "current_field": _artifact("transfer/current.gf", current_sha),
            "current_mesh": _artifact("transfer/closed-circuit.msh", mesh_sha),
            "current_field_topology_reference": "mesh.artifact",
            "current_field_topology_sha256": mesh_sha,
        },
        "coordinate_frame": {
            "id": "closed-circuit-cartesian",
            "handedness": "right-handed",
            "axes": ["x", "y", "z"],
            "origin_m": [0.0, 0.0, 0.0],
            "coordinate_unit": "m",
        },
        "mesh": {
            "coordinate_unit": "m",
            "artifact": _artifact("transfer/closed-circuit.msh", mesh_sha),
            "topology": "MFEM tetrahedral mesh with physical attributes",
            "dimension": 3,
        },
        "states": [
            {
                "id": state_id,
                "semiconductor_state_id": state_id,
                "bias": {
                    "anode_v": 0.1,
                    "cathode_v": 0.0,
                    "anode_minus_cathode_v": 0.1,
                },
                "fields": {
                    "magnetic_vector_potential": _magnetic_field(
                        name="magnetic vector potential",
                        meaning="magnetic vector potential A",
                        association="Nedelec-Hcurl-grid-function",
                        topology_reference="mesh.fespaces.hcurl",
                        unit="T*m",
                        basis_family="Nedelec",
                        artifact=_artifact("magnetics/a.gf", a_sha),
                    ),
                    "magnetic_flux_density": _magnetic_field(
                        name="magnetic flux density",
                        meaning="magnetic flux density B=curl(A)",
                        association="Raviart-Thomas-Hdiv-grid-function",
                        topology_reference="mesh.fespaces.hdiv",
                        unit="T",
                        basis_family="Raviart-Thomas",
                        artifact=_artifact("magnetics/b.gf", b_sha),
                    ),
                },
            }
        ],
        "validation": {
            "status": "accepted",
            "claim_level": "closed-circuit-diode-self-field",
            "report": _artifact(
                "magnetics/validation-report.json", magnetic_report_sha
            ),
            "gates": magnetic_gates,
            "warnings": [],
        },
        "limitations": ["Ephemeral synthetic contract fixture; no physics claim."],
    }
    magnetics_path = root / "magnetics-field-bundle-index.json"
    magnetics_sha = write_json(magnetics_path, magnetics)
    return SyntheticChain(
        root=root,
        semiconductor_path=semiconductor_path,
        semiconductor_sha256=semiconductor_sha,
        transfer_path=transfer_path,
        transfer_sha256=transfer_sha,
        magnetics_path=magnetics_path,
        magnetics_sha256=magnetics_sha,
        output_path=root / "combined-field-bundle-index.json",
        state_id=state_id,
    )


def _compose(chain: SyntheticChain) -> dict:
    return compose_combined_bundle(
        chain.output_path,
        semiconductor_index_path=chain.semiconductor_path,
        semiconductor_index_sha256=chain.semiconductor_sha256,
        current_transfer_report_path=chain.transfer_path,
        current_transfer_report_sha256=chain.transfer_sha256,
        magnetics_index_path=chain.magnetics_path,
        magnetics_index_sha256=chain.magnetics_sha256,
        state_id=chain.state_id,
        canonical_command="physics-vis compose-combined --state forward-0p1V",
    )


@pytest.fixture
def chain(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> SyntheticChain:
    result = _build_chain(tmp_path)
    monkeypatch.setattr(
        combined_bundle,
        "validate_bundle_index",
        lambda path, require_accepted: load_json(path),
    )
    return result


def _rewrite(path: Path, value: dict) -> str:
    return write_json(path, value)


def test_composer_emits_schema_valid_lazy_reference_index(chain: SyntheticChain):
    index = _compose(chain)
    combined_bundle._schema_validate(index, COMBINED_SCHEMA_PATH, "combined index")
    assert validate_combined_bundle(chain.output_path) == index
    assert index["loading_policy"] == {
        "load_indexes_before_binary_data": True,
        "verify_sha256_before_use": True,
        "state_data_lazy": True,
        "analysis_values_authoritative": True,
        "renderer_may_repair_data": False,
    }
    assert {field["unit"] for field in index["field_catalog"]} >= {
        "V",
        "A/m^2",
        "T*m",
        "T",
    }
    transfer_current = next(
        field
        for field in index["field_catalog"]
        if field["domain"] == "current-transfer"
    )
    transfer = load_json(chain.transfer_path)
    assert transfer_current["topology_reference"] == "mesh.artifact"
    assert transfer_current["topology_sha256"] == transfer["mesh"]["artifact"]["sha256"]
    assert index["validation"]["claim_level"] == ("content-integrity-and-state-linkage")


def test_content_hash_change_fails_closed(chain: SyntheticChain):
    _compose(chain)
    payload = bytearray(chain.semiconductor_path.read_bytes())
    payload[10] ^= 1
    chain.semiconductor_path.write_bytes(payload)
    with pytest.raises(CombinedBundleContractError, match="hash mismatch"):
        validate_combined_bundle(chain.output_path)


def test_rejected_transfer_status_cannot_be_composed(chain: SyntheticChain):
    transfer = load_json(chain.transfer_path)
    transfer["status"] = "rejected"
    transfer["claim_level"] = "characterization-only"
    rejected_sha = _rewrite(chain.transfer_path, transfer)
    with pytest.raises(CombinedBundleContractError, match="not accepted"):
        compose_combined_bundle(
            chain.output_path,
            semiconductor_index_path=chain.semiconductor_path,
            semiconductor_index_sha256=chain.semiconductor_sha256,
            current_transfer_report_path=chain.transfer_path,
            current_transfer_report_sha256=rejected_sha,
            magnetics_index_path=chain.magnetics_path,
            magnetics_index_sha256=chain.magnetics_sha256,
            state_id=chain.state_id,
            canonical_command="synthetic rejection control",
        )


def test_synthetic_current_control_is_never_composable(chain: SyntheticChain):
    control = load_json(
        ROOT / "tests" / "fixtures" / "closed-circuit-synthetic-1a.json"
    )
    control_sha = _rewrite(chain.transfer_path, control)
    with pytest.raises(CombinedBundleContractError, match="schema violation"):
        compose_combined_bundle(
            chain.output_path,
            semiconductor_index_path=chain.semiconductor_path,
            semiconductor_index_sha256=chain.semiconductor_sha256,
            current_transfer_report_path=chain.transfer_path,
            current_transfer_report_sha256=control_sha,
            magnetics_index_path=chain.magnetics_path,
            magnetics_index_sha256=chain.magnetics_sha256,
            state_id=chain.state_id,
            canonical_command="synthetic control rejection",
        )


@pytest.mark.parametrize("mutation", ["terminal-current", "source-diagnostic"])
def test_transfer_report_values_must_match_the_exact_selected_semiconductor_state(
    chain: SyntheticChain, mutation: str
):
    transfer = load_json(chain.transfer_path)
    if mutation == "terminal-current":
        transfer["source"]["terminal_current_density_a_per_m2"] = {
            "anode": 3.0,
            "cathode": -3.0,
            "unit": "A/m^2",
        }
        transfer["source"]["axis_current_density_a_per_m2"] = 3.0
        transfer["source"]["cycle_current_a"] = 3e-12
        for interface in transfer["interface_fluxes"]:
            interface["forward_integrated_current_a"] = 3e-12
    else:
        transfer["source"]["diagnostics"]["current_uniformity_relative"] = 5e-7
        gate = next(
            item
            for item in transfer["gates"]
            if item["id"] == "source-current-uniformity-relative"
        )
        gate["observed"] = 5e-7
    transfer_sha = _rewrite(chain.transfer_path, transfer)
    with pytest.raises(CombinedBundleContractError, match="admitted source state"):
        compose_combined_bundle(
            chain.output_path,
            semiconductor_index_path=chain.semiconductor_path,
            semiconductor_index_sha256=chain.semiconductor_sha256,
            current_transfer_report_path=chain.transfer_path,
            current_transfer_report_sha256=transfer_sha,
            magnetics_index_path=chain.magnetics_path,
            magnetics_index_sha256=chain.magnetics_sha256,
            state_id=chain.state_id,
            canonical_command=f"synthetic {mutation} binding control",
        )


@pytest.mark.parametrize("reference", ["source", "solve"])
def test_magnetics_must_use_the_exact_transfer_mesh_topology(
    chain: SyntheticChain, reference: str
):
    other_sha = _write_bytes(chain.root / "magnetics" / "other.mesh", b"other mesh")
    magnetics = load_json(chain.magnetics_path)
    if reference == "source":
        magnetics["source"]["current_mesh"] = _artifact(
            "magnetics/other.mesh", other_sha
        )
    else:
        magnetics["mesh"]["artifact"] = _artifact("magnetics/other.mesh", other_sha)
    magnetics_sha = _rewrite(chain.magnetics_path, magnetics)
    with pytest.raises(
        CombinedBundleContractError, match="transfer mesh|mesh topology"
    ):
        compose_combined_bundle(
            chain.output_path,
            semiconductor_index_path=chain.semiconductor_path,
            semiconductor_index_sha256=chain.semiconductor_sha256,
            current_transfer_report_path=chain.transfer_path,
            current_transfer_report_sha256=chain.transfer_sha256,
            magnetics_index_path=chain.magnetics_path,
            magnetics_index_sha256=magnetics_sha,
            state_id=chain.state_id,
            canonical_command=f"synthetic mismatched {reference} mesh control",
        )


def test_arbitrary_magnetics_benchmark_cannot_be_self_declared_accepted(
    chain: SyntheticChain,
):
    benchmark_path = chain.root / "magnetics" / "benchmark.json"
    arbitrary_sha = _write_bytes(
        benchmark_path, b'{"purpose":"self-declared magnetic evidence"}\n'
    )
    magnetics = load_json(chain.magnetics_path)
    magnetics["benchmark"]["sha256"] = arbitrary_sha
    magnetics_sha = _rewrite(chain.magnetics_path, magnetics)
    with pytest.raises(CombinedBundleContractError, match="pinned acceptance contract"):
        compose_combined_bundle(
            chain.output_path,
            semiconductor_index_path=chain.semiconductor_path,
            semiconductor_index_sha256=chain.semiconductor_sha256,
            current_transfer_report_path=chain.transfer_path,
            current_transfer_report_sha256=chain.transfer_sha256,
            magnetics_index_path=chain.magnetics_path,
            magnetics_index_sha256=magnetics_sha,
            state_id=chain.state_id,
            canonical_command="synthetic arbitrary magnetics benchmark control",
        )


def test_minimal_self_declared_magnetics_report_cannot_be_accepted(
    chain: SyntheticChain,
):
    report_path = chain.root / "magnetics" / "validation-report.json"
    report_sha = write_json(
        report_path,
        {
            "schema_version": "magnetics-validation-report/v0",
            "status": "accepted",
            "claim_level": "closed-circuit-diode-self-field",
            "gates": [_gate("self-declared")],
        },
    )
    magnetics = load_json(chain.magnetics_path)
    magnetics["validation"]["report"]["sha256"] = report_sha
    magnetics_sha = _rewrite(chain.magnetics_path, magnetics)
    with pytest.raises(CombinedBundleContractError, match="schema violation"):
        compose_combined_bundle(
            chain.output_path,
            semiconductor_index_path=chain.semiconductor_path,
            semiconductor_index_sha256=chain.semiconductor_sha256,
            current_transfer_report_path=chain.transfer_path,
            current_transfer_report_sha256=chain.transfer_sha256,
            magnetics_index_path=chain.magnetics_path,
            magnetics_index_sha256=magnetics_sha,
            state_id=chain.state_id,
            canonical_command="synthetic minimal report rejection control",
        )


def test_magnetic_unit_mutation_cannot_be_composed(chain: SyntheticChain):
    magnetics = load_json(chain.magnetics_path)
    magnetics["states"][0]["fields"]["magnetic_flux_density"]["unit"] = "G"
    mutated_sha = _rewrite(chain.magnetics_path, magnetics)
    with pytest.raises(CombinedBundleContractError, match="schema violation"):
        compose_combined_bundle(
            chain.output_path,
            semiconductor_index_path=chain.semiconductor_path,
            semiconductor_index_sha256=chain.semiconductor_sha256,
            current_transfer_report_path=chain.transfer_path,
            current_transfer_report_sha256=chain.transfer_sha256,
            magnetics_index_path=chain.magnetics_path,
            magnetics_index_sha256=mutated_sha,
            state_id=chain.state_id,
            canonical_command="synthetic unit control",
        )


def test_coordinate_frame_mutation_cannot_be_composed(chain: SyntheticChain):
    magnetics = load_json(chain.magnetics_path)
    magnetics["coordinate_frame"]["axes"] = ["x", "z", "y"]
    mutated_sha = _rewrite(chain.magnetics_path, magnetics)
    with pytest.raises(CombinedBundleContractError, match="schema violation"):
        compose_combined_bundle(
            chain.output_path,
            semiconductor_index_path=chain.semiconductor_path,
            semiconductor_index_sha256=chain.semiconductor_sha256,
            current_transfer_report_path=chain.transfer_path,
            current_transfer_report_sha256=chain.transfer_sha256,
            magnetics_index_path=chain.magnetics_path,
            magnetics_index_sha256=mutated_sha,
            state_id=chain.state_id,
            canonical_command="synthetic frame control",
        )


def test_state_mapping_mutation_cannot_be_composed(chain: SyntheticChain):
    magnetics = load_json(chain.magnetics_path)
    magnetics["states"][0]["semiconductor_state_id"] = "forward-0p2V"
    mutated_sha = _rewrite(chain.magnetics_path, magnetics)
    with pytest.raises(CombinedBundleContractError, match="state mapping"):
        compose_combined_bundle(
            chain.output_path,
            semiconductor_index_path=chain.semiconductor_path,
            semiconductor_index_sha256=chain.semiconductor_sha256,
            current_transfer_report_path=chain.transfer_path,
            current_transfer_report_sha256=chain.transfer_sha256,
            magnetics_index_path=chain.magnetics_path,
            magnetics_index_sha256=mutated_sha,
            state_id=chain.state_id,
            canonical_command="synthetic state control",
        )


def test_combined_metadata_cannot_reinterpret_an_upstream_field(chain: SyntheticChain):
    _compose(chain)
    index = load_json(chain.output_path)
    mutated = copy.deepcopy(index)
    potential = next(
        field for field in mutated["field_catalog"] if field["key"] == "potential"
    )
    potential["unit"] = "mV"
    _rewrite(chain.output_path, mutated)
    with pytest.raises(CombinedBundleContractError, match="authoritative upstream"):
        validate_combined_bundle(chain.output_path)


def _publish(
    chain: SyntheticChain,
    evidence_dir: Path,
    *,
    output_index_path: Path | None = None,
    magnetics_report_path: Path | None = None,
    magnetics_report_sha256: str | None = None,
) -> dict:
    report_path = chain.root / "magnetics" / "validation-report.json"
    return publish_combined_bundle(
        artifact_root=chain.root,
        output_index_path=(
            chain.output_path if output_index_path is None else output_index_path
        ),
        evidence_dir=evidence_dir,
        semiconductor_index_path=chain.semiconductor_path,
        semiconductor_index_sha256=chain.semiconductor_sha256,
        current_transfer_report_path=chain.transfer_path,
        current_transfer_report_sha256=chain.transfer_sha256,
        magnetics_index_path=chain.magnetics_path,
        magnetics_index_sha256=chain.magnetics_sha256,
        magnetics_validation_report_path=(
            report_path if magnetics_report_path is None else magnetics_report_path
        ),
        magnetics_validation_report_sha256=(
            hashlib.sha256(report_path.read_bytes()).hexdigest()
            if magnetics_report_sha256 is None
            else magnetics_report_sha256
        ),
        state_id=chain.state_id,
        canonical_command="python -m physics_visualisations.combined_bundle compose",
    )


def _assert_attempt_inventory(evidence_dir: Path) -> None:
    lines = (evidence_dir / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    assert lines == sorted(lines, key=lambda line: line.split("  ", 1)[1])
    assert {line.split("  ", 1)[1] for line in lines} == {
        "composition-report.json",
        "composition-request.json",
    }
    for line in lines:
        expected, name = line.split("  ", 1)
        observed = hashlib.sha256((evidence_dir / name).read_bytes()).hexdigest()
        assert observed == expected


def test_production_publisher_stages_revalidates_and_atomically_publishes(
    chain: SyntheticChain, tmp_path: Path
):
    upstream_hashes = {
        path.relative_to(chain.root).as_posix(): hashlib.sha256(
            path.read_bytes()
        ).hexdigest()
        for path in chain.root.rglob("*")
        if path.is_file()
    }
    evidence_dir = tmp_path / "accepted-composition-evidence"
    report = _publish(chain, evidence_dir)
    combined_bundle._schema_validate(
        report, COMPOSITION_REPORT_SCHEMA_PATH, "composition report"
    )
    assert report["status"] == "admitted"
    assert (
        report["candidate_index"]["sha256"]
        == hashlib.sha256(chain.output_path.read_bytes()).hexdigest()
    )
    assert validate_combined_bundle(chain.output_path)["validation"]["status"] == (
        "accepted"
    )
    _assert_attempt_inventory(evidence_dir)
    assert not (chain.root / f".{chain.output_path.name}.staging").exists()
    for relative, expected in upstream_hashes.items():
        observed = hashlib.sha256((chain.root / relative).read_bytes()).hexdigest()
        assert observed == expected


def test_production_publisher_requires_the_explicit_index_owned_magnetics_report(
    chain: SyntheticChain, tmp_path: Path
):
    real_report = chain.root / "magnetics" / "validation-report.json"
    detached_report = chain.root / "magnetics" / "detached-validation-report.json"
    detached_sha = _write_bytes(detached_report, real_report.read_bytes())
    evidence_dir = tmp_path / "detached-report-rejection"
    report = _publish(
        chain,
        evidence_dir,
        magnetics_report_path=detached_report,
        magnetics_report_sha256=detached_sha,
    )
    assert report["status"] == "rejected"
    assert report["failure"]["stage"] == "admission"
    assert "differs from the index report" in report["failure"]["message"]
    assert not chain.output_path.exists()
    _assert_attempt_inventory(evidence_dir)


def test_production_publisher_never_overwrites_an_existing_final_index(
    chain: SyntheticChain, tmp_path: Path
):
    original = b"user-owned final index\n"
    chain.output_path.write_bytes(original)
    report = _publish(chain, tmp_path / "existing-index-rejection")
    assert report["status"] == "rejected"
    assert report["failure"]["stage"] == "preflight"
    assert chain.output_path.read_bytes() == original


def test_production_publisher_never_removes_a_preexisting_staging_path(
    chain: SyntheticChain, tmp_path: Path
):
    staging_path = chain.root / f".{chain.output_path.name}.staging"
    original = b"another composition owns this staging path\n"
    staging_path.write_bytes(original)
    report = _publish(chain, tmp_path / "existing-stage-rejection")
    assert report["status"] == "rejected"
    assert report["failure"]["stage"] == "preflight"
    assert staging_path.read_bytes() == original
    assert not chain.output_path.exists()


def test_production_publisher_rejects_a_final_index_outside_the_artifact_root(
    chain: SyntheticChain, tmp_path: Path
):
    escaped_output = tmp_path / "escaped-combined-index.json"
    report = _publish(
        chain,
        tmp_path / "escaped-output-rejection",
        output_index_path=escaped_output,
    )
    assert report["status"] == "rejected"
    assert report["failure"]["stage"] == "preflight"
    assert "directly below the artifact root" in report["failure"]["message"]
    assert not escaped_output.exists()


def test_publication_failure_retains_checksums_but_no_index_or_staging(
    chain: SyntheticChain, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    def fail_publication(source: Path, destination: Path) -> None:
        raise OSError(f"injected atomic publication failure for {destination.name}")

    monkeypatch.setattr(combined_bundle.os, "replace", fail_publication)
    evidence_dir = tmp_path / "publication-rejection"
    report = _publish(chain, evidence_dir)
    assert report["status"] == "rejected"
    assert report["failure"]["stage"] == "publication"
    assert not chain.output_path.exists()
    assert not (chain.root / f".{chain.output_path.name}.staging").exists()
    _assert_attempt_inventory(evidence_dir)


def test_post_commit_wrapper_error_does_not_mislabel_published_index_rejected(
    chain: SyntheticChain, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    atomic_replace = combined_bundle.os.replace

    def commit_then_report_error(source: Path, destination: Path) -> None:
        atomic_replace(source, destination)
        raise OSError("injected wrapper error after committed rename")

    monkeypatch.setattr(combined_bundle.os, "replace", commit_then_report_error)
    evidence_dir = tmp_path / "post-commit-wrapper-evidence"
    report = _publish(chain, evidence_dir)
    assert report["status"] == "admitted"
    assert chain.output_path.is_file()
    assert validate_combined_bundle(chain.output_path)["validation"]["status"] == (
        "accepted"
    )
    _assert_attempt_inventory(evidence_dir)


def test_rejection_evidence_is_deterministic_for_the_same_failed_request(
    chain: SyntheticChain, tmp_path: Path
):
    first = _publish(
        chain,
        tmp_path / "first-rejection",
        magnetics_report_sha256="0" * 64,
    )
    second = _publish(
        chain,
        tmp_path / "second-rejection",
        magnetics_report_sha256="0" * 64,
    )
    assert first == second
    for name in ("composition-request.json", "composition-report.json", "SHA256SUMS"):
        assert (tmp_path / "first-rejection" / name).read_bytes() == (
            tmp_path / "second-rejection" / name
        ).read_bytes()
