from __future__ import annotations

import math
from pathlib import Path

from physics_visualisations.io import load_json, sha256_bytes
from physics_visualisations.mfem_annular_v8_d1_topology_d0_v1 import (
    ROOT,
    _disk_average_direct,
    _disk_average_elliptic,
    _mapped_rule,
    load_contract,
)


def test_v1_preserves_v0_scientific_contract_and_binds_v0_bytes() -> None:
    v0 = load_json(ROOT / "benchmarks" / "mfem-annular-loop-v8-d1-topology-d0.json")
    v1 = load_contract()

    for field in (
        "claim",
        "dependency",
        "physics",
        "source",
        "geometry",
        "mesh_policy",
        "physical_attributes",
        "production_d1",
        "api_compile_probe",
        "oracle",
        "acceptance",
        "future_refinement",
        "operations",
    ):
        assert v1[field] == v0[field]

    predecessors = {item["id"]: item for item in v1["predecessor_identities"]}
    for identifier in (
        "v8-d0-v0-contract",
        "v8-d0-v0-contract-schema",
        "v8-d0-v0-report-schema",
        "v8-d0-v0-validation-schema",
        "v8-d0-v0-runner",
    ):
        reference = predecessors[identifier]
        path = ROOT / reference["path"]
        assert path.stat().st_size == reference["byte_length"]
        assert sha256_bytes(path.read_bytes()) == reference["sha256"]


def test_compile_probe_keeps_proposed_api_body_out_of_runtime_main() -> None:
    contract = load_contract()
    source = (ROOT / contract["api_compile_probe"]["source"]["path"]).read_text()
    compile_only_body, runtime_main = source.split("int main", maxsplit=1)

    for fragment in (
        "common::ParDiscreteCurlOperator",
        "ParLinearForm ordinary",
        "ParLinearForm high",
        "VectorFEBoundaryFluxLFIntegrator",
        "AddBoundaryIntegrator",
        "ordinary(magnetic_flux_density)",
        "ordinary(curl_h)",
    ):
        assert fragment in compile_only_body
        assert fragment not in runtime_main
    assert '\\"production_mesh_loaded\\":false' in runtime_main
    assert '\\"solve_performed\\":false' in runtime_main


def test_outer_only_marker_and_positive_physical_attributes_are_frozen() -> None:
    contract = load_contract()
    assert contract["production_d1"]["tesla_essential_boundary_attributes"] == [1]
    assert contract["physical_attributes"] == {
        "volumes": {"Air": 1, "Source": 2},
        "surfaces": {
            "Outer": 1,
            "SourceCrossSection": 101,
            "ObservationDiskZ0": 102,
            "ObservationDiskZ0p1": 103,
            "ObservationDiskZ0p2": 104,
        },
    }


def test_fixed_gauss_legendre_rule_integrates_declared_polynomial_orders() -> None:
    for order in (4, 8):
        rule = _mapped_rule(order, -1.0, 1.0)
        for exponent in range(2 * order):
            observed = sum(weight * node**exponent for node, weight in rule)
            expected = 0.0 if exponent % 2 else 2.0 / (exponent + 1)
            assert math.isclose(observed, expected, rel_tol=2e-13, abs_tol=2e-15)


def test_low_order_dual_route_oracle_detects_same_quantity() -> None:
    contract = load_contract()
    direct = _disk_average_direct(contract, 0.1, 8)
    elliptic = _disk_average_elliptic(contract, 0.1, 8)

    assert direct > 0.0
    assert math.isclose(direct, elliptic, rel_tol=2e-12, abs_tol=1e-18)


def test_makefile_exposes_only_v1_d0_workflow() -> None:
    makefile = Path(ROOT / "Makefile").read_text()
    for target in (
        "mfem-annular-v8-d1-d0-v1-preflight:",
        "mfem-annular-v8-d1-d0-v1-build:",
        "mfem-annular-v8-d1-d0-v1-validate:",
    ):
        assert target in makefile
    assert "mfem-annular-v8-d1-d0-v0-" not in makefile
    assert "mfem-annular-v8-d1-run" not in makefile
