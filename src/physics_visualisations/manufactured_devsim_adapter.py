"""Pinned DEVSIM 2.10 adapter for the manufactured 1D operator study.

DEVSIM owns the mesh, Scharfetter--Gummel fluxes, finite-volume assembly, and
nonlinear solve.  This module owns only the frozen SI/native-unit boundary,
API mapping, independent assembly audit, result serialization, and bounded
subprocess orchestration.  ``prepare`` and ``assembly-probe`` never solve.
"""

from __future__ import annotations

import argparse
import contextlib
import io
import json
import math
import subprocess
import sys
import uuid
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator

from .io import load_json, sha256_bytes, sha256_json, write_json
from .manufactured_verification import (
    assess_solver_evidence,
    dual_cell_continuity_residual_map,
    manufactured_values,
    validate_specification,
)

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_SPEC = ROOT / "benchmarks" / "semiconductor-manufactured-operators-v2.json"
INPUT_SCHEMA = ROOT / "schemas" / "manufactured-devsim-input.schema.json"
LEVEL_RESULT_SCHEMA = ROOT / "schemas" / "manufactured-devsim-level-result.schema.json"
FAILURE_SCHEMA = ROOT / "schemas" / "manufactured-execution-failure.schema.json"
RESIDUAL_SCHEMA = ROOT / "schemas" / "dual-cell-continuity-residual-map.schema.json"
RUN_VALIDATION_SCHEMA = ROOT / "schemas" / "manufactured-run-validation.schema.json"

EQUATIONS = (
    ("PotentialEquation", "Potential", "PotentialEdgeFlux", "PoissonNodeSource"),
    (
        "ElectronContinuityEquation",
        "Electrons",
        "ElectronCurrent",
        "ElectronNodeSource",
    ),
    ("HoleContinuityEquation", "Holes", "HoleCurrent", "HoleNodeSource"),
)
CONTACTS = ("x_min", "x_max")
HISTORICAL_ADAPTER_SOURCE_SHA256 = {
    "semiconductor-manufactured-operators-v0": {
        "acc5975060dedb684ddb5743c049f9c1fd6390287f97c858e33f5ecb1fe4addd"
    },
    "semiconductor-manufactured-operators-v1": {
        "87c0f4b0cd0c10b2ec58c93d6b6007c1e596e9db417ed834a4c40c0cc182649a"
    },
    "semiconductor-manufactured-operators-v2": {
        "31e07b1b1981eaae696bd28aa4246b7c513d4a13bfc0916e8944f3947e742336"
    },
}


class ManufacturedDevsimContractError(RuntimeError):
    """The pinned solver or a generated artifact violated the frozen seam."""


@dataclass
class Assembly:
    devsim: Any
    device: str
    mesh_name: str
    region: str
    level: dict[str, Any]
    spec: dict[str, Any]
    coordinates_cm: list[float]
    edges: list[list[int]]
    edge_couple: list[float]
    node_volume_cm: list[float]
    model_records: list[dict[str, Any]]
    input_record: dict[str, Any] | None = None

    def close(self) -> None:
        self.devsim.delete_device(device=self.device)
        self.devsim.delete_mesh(mesh=self.mesh_name)


def _schema_validate(value: Any, path: Path) -> None:
    Draft202012Validator(load_json(path)).validate(value)


def _float_values(values: Any) -> list[float]:
    result = [float(value) for value in values]
    if not all(math.isfinite(value) for value in result):
        raise ManufacturedDevsimContractError("DEVSIM returned a non-finite value")
    return result


def _jsonable(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(key): _jsonable(child) for key, child in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(child) for child in value]
    if isinstance(value, (str, bool, int, float)) or value is None:
        return value
    return float(value)


def _source_sha256() -> str:
    return sha256_bytes(Path(__file__).read_bytes())


def _source_sha256_is_admitted(spec: dict[str, Any], observed: str) -> bool:
    """Admit the current adapter or an exact source frozen in a retained run.

    Historical hashes are scoped to their exact benchmark identity.  This lets
    the read-only run validator continue reopening immutable v0/v1 evidence
    after the v2-only convention selection was added to this module.
    """
    historical = HISTORICAL_ADAPTER_SOURCE_SHA256.get(spec["id"], set())
    return observed == _source_sha256() or observed in historical


def _level(spec: dict[str, Any], level_id: str) -> dict[str, Any]:
    matches = [
        level for level in spec["mesh_refinement"]["levels"] if level["id"] == level_id
    ]
    if len(matches) != 1:
        raise ManufacturedDevsimContractError(
            f"unknown or duplicate manufactured mesh level {level_id!r}"
        )
    return matches[0]


def _solver_options(spec: dict[str, Any]) -> dict[str, Any]:
    return dict(spec["execution"]["solver_options"])


def _assert_solver(spec: dict[str, Any], devsim: Any) -> dict[str, Any]:
    info = dict(devsim.get_parameter(name="info"))
    required = spec["dependencies"]["devsim"]["required_version"]
    if info.get("version") != required:
        raise ManufacturedDevsimContractError(
            f"DEVSIM {required} required; found {info.get('version')!r}"
        )
    if not info.get("extended_precision", False):
        raise ManufacturedDevsimContractError(
            "DEVSIM extended precision support is required"
        )
    for name in ("extended_model", "extended_equation", "extended_solver"):
        devsim.set_parameter(name=name, value=True)
    return info


def _record_model(
    records: list[dict[str, Any]],
    *,
    name: str,
    association: str,
    native_unit: str,
    equation: str,
    derivatives: tuple[str, ...] = (),
    values: list[float] | None = None,
) -> None:
    records.append(
        {
            "name": name,
            "association": association,
            "native_unit": native_unit,
            "equation": equation,
            "derivatives": list(derivatives),
            "values": values,
        }
    )


def _create_mesh(
    devsim: Any, spec: dict[str, Any], level: dict[str, Any]
) -> tuple[str, str, str, list[float], list[list[int]], list[float], list[float]]:
    suffix = uuid.uuid4().hex
    mesh_name = f"manufactured_mesh_{level['id']}_{suffix}"
    device = f"manufactured_device_{level['id']}_{suffix}"
    region = "manufactured_semiconductor"
    factor = spec["dependencies"]["devsim"]["native_unit_boundary"][
        "coordinate_cm_per_m"
    ]
    x_min_cm = float(spec["domain"]["x_min_m"]) * factor
    x_max_cm = float(spec["domain"]["x_max_m"]) * factor
    spacing_cm = float(level["maximum_spacing_m"]) * factor

    devsim.create_1d_mesh(mesh=mesh_name)
    for position, tag in ((x_min_cm, "x_min"), (x_max_cm, "x_max")):
        devsim.add_1d_mesh_line(
            mesh=mesh_name,
            pos=position,
            ps=spacing_cm,
            tag=tag,
        )
        devsim.add_1d_contact(
            mesh=mesh_name,
            name=tag,
            tag=tag,
            material="metal",
        )
    devsim.add_1d_region(
        mesh=mesh_name,
        material="Si",
        region=region,
        tag1="x_min",
        tag2="x_max",
    )
    devsim.finalize_mesh(mesh=mesh_name)
    devsim.create_device(mesh=mesh_name, device=device)

    coordinates = _float_values(
        devsim.get_node_model_values(device=device, region=region, name="x")
    )
    edges = [
        [int(node) for node in edge]
        for edge in devsim.get_element_node_list(device=device, region=region)
    ]
    edge_couple = _float_values(
        devsim.get_edge_model_values(device=device, region=region, name="EdgeCouple")
    )
    node_volume = _float_values(
        devsim.get_node_model_values(device=device, region=region, name="NodeVolume")
    )
    if len(edges) != len(coordinates) - 1:
        raise ManufacturedDevsimContractError("DEVSIM mesh is not a connected line")
    for index, edge in enumerate(edges):
        if edge != [index, index + 1]:
            raise ManufacturedDevsimContractError(
                "DEVSIM edge orientation does not match increasing x"
            )
    if max(
        coordinates[right] - coordinates[left] for left, right in edges
    ) > spacing_cm * (1.0 + 1e-12):
        raise ManufacturedDevsimContractError("DEVSIM exceeded requested spacing")
    if any(abs(value - 1.0) > 1e-14 for value in edge_couple):
        raise ManufacturedDevsimContractError(
            "DEVSIM 1D EdgeCouple is not the frozen unit cross-section weight"
        )
    return (
        mesh_name,
        device,
        region,
        coordinates,
        edges,
        edge_couple,
        node_volume,
    )


def _set_models(assembly: Assembly) -> None:
    devsim = assembly.devsim
    spec = assembly.spec
    device = assembly.device
    region = assembly.region
    unit = spec["dependencies"]["devsim"]["native_unit_boundary"]
    material = spec["material"]
    records = assembly.model_records

    q = float(material["elementary_charge_c"])
    thermal_voltage = (
        float(material["boltzmann_constant_j_per_k"])
        * float(material["temperature_k"])
        / q
    )
    parameters = {
        "ElectronCharge": q,
        "V_t": thermal_voltage,
        "Permittivity": float(material["relative_permittivity"])
        * float(material["vacuum_permittivity_f_per_m"])
        * float(unit["permittivity_f_per_cm_per_f_per_m"]),
        "mu_n": float(material["electron_mobility_m2_per_v_s"])
        * float(unit["mobility_cm2_per_v_s_per_m2_per_v_s"]),
        "mu_p": float(material["hole_mobility_m2_per_v_s"])
        * float(unit["mobility_cm2_per_v_s_per_m2_per_v_s"]),
        "Temperature": float(material["temperature_k"]),
        "CrossSectionAreaCm2": float(spec["domain"]["cross_section_area_m2"]) * 1.0e4,
    }
    for name, value in parameters.items():
        devsim.set_parameter(device=device, region=region, name=name, value=value)

    density_factor = float(unit["density_per_cm3_per_per_m3"])
    charge_factor = float(unit["charge_density_c_per_cm3_per_c_per_m3"])
    source_factor = float(unit["charge_source_a_per_cm3_per_a_per_m3"])
    exact = [
        manufactured_values(
            spec,
            coordinate / float(unit["coordinate_cm_per_m"]),
        )
        for coordinate in assembly.coordinates_cm
    ]
    initial_values = {
        "Potential": [value["potential_v"] for value in exact],
        "Electrons": [
            value["electron_density_per_m3"] * density_factor for value in exact
        ],
        "Holes": [value["hole_density_per_m3"] * density_factor for value in exact],
        "PoissonNodeSource": [
            -value["poisson_charge_density_c_per_m3"] * charge_factor for value in exact
        ],
        "ElectronNodeSource": [
            value["electron_generation_charge_density_a_per_m3"] * source_factor
            for value in exact
        ],
        "HoleNodeSource": [
            value["hole_generation_charge_density_a_per_m3"] * source_factor
            for value in exact
        ],
    }
    units = {
        "Potential": "V",
        "Electrons": "cm^-3",
        "Holes": "cm^-3",
        "PoissonNodeSource": "C/cm^3",
        "ElectronNodeSource": "A/cm^3",
        "HoleNodeSource": "A/cm^3",
    }
    for name, values in initial_values.items():
        devsim.node_solution(device=device, region=region, name=name)
        devsim.set_node_values(device=device, region=region, name=name, values=values)
        _record_model(
            records,
            name=name,
            association="node",
            native_unit=units[name],
            equation="node_solution-with-explicit-tabulated-values",
            values=values,
        )

    for name in ("Potential", "Electrons", "Holes"):
        devsim.edge_from_node_model(device=device, region=region, node_model=name)

    edge_models = {
        "ElectricField": "(Potential@n0-Potential@n1)*EdgeInverseLength",
        "PotentialEdgeFlux": "Permittivity*ElectricField",
    }
    for name, expression in edge_models.items():
        devsim.edge_model(device=device, region=region, name=name, equation=expression)
        devsim.edge_model(
            device=device,
            region=region,
            name=f"{name}:Potential@n0",
            equation=f"simplify(diff({expression}, Potential@n0))",
        )
        devsim.edge_model(
            device=device,
            region=region,
            name=f"{name}:Potential@n1",
            equation=f"simplify(diff({expression}, Potential@n1))",
        )
        _record_model(
            records,
            name=name,
            association="edge",
            native_unit="V/cm" if name == "ElectricField" else "C/cm^2",
            equation=expression,
            derivatives=("Potential@n0", "Potential@n1"),
            values=None,
        )

    from devsim.python_packages import simple_dd

    simple_dd.CreateBernoulli(device, region)
    simple_dd.CreateElectronCurrent(device, region, "mu_n")
    simple_dd.CreateHoleCurrent(device, region, "mu_p")
    _record_model(
        records,
        name="vdiff",
        association="edge",
        native_unit="dimensionless",
        equation="(Potential@n0-Potential@n1)/V_t",
        derivatives=("Potential@n0", "Potential@n1"),
        values=None,
    )
    _record_model(
        records,
        name="Bern01",
        association="edge",
        native_unit="dimensionless",
        equation="B(vdiff)",
        derivatives=("Potential@n0", "Potential@n1"),
        values=None,
    )
    _record_model(
        records,
        name="ElectronCurrent",
        association="edge",
        native_unit="A/cm^2",
        equation=(
            "ElectronCharge*mu_n*EdgeInverseLength*V_t*"
            "kahan3(Electrons@n1*Bern01,Electrons@n1*vdiff,"
            "-Electrons@n0*Bern01)"
        ),
        derivatives=(
            "Electrons@n0",
            "Electrons@n1",
            "Potential@n0",
            "Potential@n1",
            "Holes@n0",
            "Holes@n1",
        ),
        values=None,
    )
    _record_model(
        records,
        name="HoleCurrent",
        association="edge",
        native_unit="A/cm^2",
        equation=(
            "-ElectronCharge*mu_p*EdgeInverseLength*V_t*"
            "kahan3(Holes@n1*Bern01,-Holes@n0*Bern01,-Holes@n0*vdiff)"
        ),
        derivatives=(
            "Holes@n0",
            "Holes@n1",
            "Potential@n0",
            "Potential@n1",
            "Electrons@n0",
            "Electrons@n1",
        ),
        values=None,
    )


def _set_equations_and_contacts(assembly: Assembly) -> None:
    devsim = assembly.devsim
    device = assembly.device
    region = assembly.region
    spec = assembly.spec
    density_factor = float(
        spec["dependencies"]["devsim"]["native_unit_boundary"][
            "density_per_cm3_per_per_m3"
        ]
    )
    for equation, variable, edge_model, node_model in EQUATIONS:
        devsim.equation(
            device=device,
            region=region,
            name=equation,
            variable_name=variable,
            edge_model=edge_model,
            node_model=node_model,
            variable_update="positive" if variable != "Potential" else "default",
        )

    boundary_values: dict[str, dict[str, float]] = {}
    for contact in CONTACTS:
        boundary = spec["boundary_conditions"][contact]
        values = {
            "Potential": float(boundary["potential_v"]),
            "Electrons": float(boundary["electron_density_per_m3"]) * density_factor,
            "Holes": float(boundary["hole_density_per_m3"]) * density_factor,
        }
        boundary_values[contact] = values
        for equation, variable, edge_model, _ in EQUATIONS:
            model = f"{contact}_{variable}_dirichlet"
            devsim.contact_node_model(
                device=device,
                contact=contact,
                name=model,
                equation=f"{variable}-({values[variable]:.17e})",
            )
            devsim.contact_node_model(
                device=device,
                contact=contact,
                name=f"{model}:{variable}",
                equation="1",
            )
            kwargs = {
                "device": device,
                "contact": contact,
                "name": equation,
                "node_model": model,
            }
            if equation == "PotentialEquation":
                kwargs["edge_charge_model"] = edge_model
            else:
                kwargs["edge_current_model"] = edge_model
            devsim.contact_equation(**kwargs)


def _equation_commands(assembly: Assembly) -> list[dict[str, Any]]:
    commands = []
    for equation, variable, edge_model, node_model in EQUATIONS:
        observed = dict(
            assembly.devsim.get_equation_command(
                device=assembly.device,
                region=assembly.region,
                name=equation,
            )
        )
        expected = {
            "name": equation,
            "variable_name": variable,
            "edge_model": edge_model,
            "node_model": node_model,
            "variable_update": "positive" if variable != "Potential" else "default",
        }
        if any(observed.get(key) != value for key, value in expected.items()):
            raise ManufacturedDevsimContractError(
                f"DEVSIM equation command mismatch for {equation}"
            )
        commands.append(expected)
    return commands


def _contact_records(assembly: Assembly) -> list[dict[str, Any]]:
    spec = assembly.spec
    density_factor = float(
        spec["dependencies"]["devsim"]["native_unit_boundary"][
            "density_per_cm3_per_per_m3"
        ]
    )
    records = []
    for contact, node_id in (("x_min", 0), ("x_max", len(assembly.coordinates_cm) - 1)):
        boundary = spec["boundary_conditions"][contact]
        values = {
            "Potential": float(boundary["potential_v"]),
            "Electrons": float(boundary["electron_density_per_m3"]) * density_factor,
            "Holes": float(boundary["hole_density_per_m3"]) * density_factor,
        }
        equations = []
        for equation, variable, edge_model, _ in EQUATIONS:
            observed = dict(
                assembly.devsim.get_contact_equation_command(
                    device=assembly.device, contact=contact, name=equation
                )
            )
            model = f"{contact}_{variable}_dirichlet"
            flux_key = (
                "edge_charge_model"
                if equation == "PotentialEquation"
                else "edge_current_model"
            )
            if (
                observed.get("node_model") != model
                or observed.get(flux_key) != edge_model
            ):
                raise ManufacturedDevsimContractError(
                    f"DEVSIM contact command mismatch for {contact}:{equation}"
                )
            equations.append(
                {
                    "name": equation,
                    "node_model": model,
                    "edge_flux_model": edge_model,
                    "edge_flux_role": (
                        "charge" if equation == "PotentialEquation" else "current"
                    ),
                }
            )
        records.append(
            {
                "name": contact,
                "node_id": node_id,
                "row_semantics": (
                    "dirichlet-node-model-replaces-bulk-pde-row-and-is-"
                    "weighted-by-NodeVolume"
                ),
                "boundary_values_native": values,
                "equations": equations,
            }
        )
    return records


def _bulk_residual_native(
    assembly: Assembly, edge_model: str, node_model: str
) -> tuple[list[float], list[float]]:
    edge_values = _float_values(
        assembly.devsim.get_edge_model_values(
            device=assembly.device, region=assembly.region, name=edge_model
        )
    )
    node_values = _float_values(
        assembly.devsim.get_node_model_values(
            device=assembly.device, region=assembly.region, name=node_model
        )
    )
    residual = [
        value * volume
        for value, volume in zip(node_values, assembly.node_volume_cm, strict=True)
    ]
    throughput = [abs(value) for value in residual]
    for (node0, node1), value, couple in zip(
        assembly.edges, edge_values, assembly.edge_couple, strict=True
    ):
        flux = value * couple
        residual[node0] += flux
        residual[node1] -= flux
        throughput[node0] += abs(flux)
        throughput[node1] += abs(flux)
    return residual, throughput


def _assembled_rhs_audit(assembly: Assembly) -> dict[str, Any]:
    matrix = assembly.devsim.get_matrix_and_rhs(format="csr")
    rhs = _float_values(matrix["static"]["rhs"])
    equation_rows: dict[str, Any] = {}
    maximum = 0.0
    for equation, variable, edge_model, node_model in EQUATIONS:
        numbers = [
            int(value)
            for value in assembly.devsim.get_equation_numbers(
                device=assembly.device,
                region=assembly.region,
                equation=equation,
            )
        ]
        residual, throughput = _bulk_residual_native(assembly, edge_model, node_model)
        row_kinds = ["bulk-pde"] * len(residual)
        for contact, node_id in (("x_min", 0), ("x_max", len(residual) - 1)):
            model = f"{contact}_{variable}_dirichlet"
            contact_values = _float_values(
                assembly.devsim.get_node_model_values(
                    device=assembly.device, region=assembly.region, name=model
                )
            )
            residual[node_id] = (
                contact_values[node_id] * assembly.node_volume_cm[node_id]
            )
            throughput[node_id] = max(abs(residual[node_id]), 1e-30)
            row_kinds[node_id] = "dirichlet-contact"
        observed_rhs = [rhs[number] for number in numbers]
        differences = []
        for expected, observed, row_scale in zip(
            residual, observed_rhs, throughput, strict=True
        ):
            scale = max(abs(expected), abs(observed), row_scale, 1e-30)
            differences.append(abs(observed + expected) / scale)
        equation_maximum = max(differences)
        maximum = max(maximum, equation_maximum)
        equation_rows[equation] = {
            "equation_numbers": numbers,
            "row_kinds": row_kinds,
            "computed_residual_native": residual,
            "assembled_rhs_native": observed_rhs,
            "maximum_relative_difference": equation_maximum,
        }
    return {
        "get_matrix_and_rhs_called": True,
        "nonlinear_solve_called": False,
        "rhs_sign": "assembled-rhs-equals-negative-equation-residual",
        "edge_flux_weight": "edge_model*EdgeCouple",
        "node_source_weight": "node_model*NodeVolume-on-bulk-pde-rows",
        "contact_row_weight": ("contact_node_model*NodeVolume-replaces-bulk-row"),
        "maximum_relative_difference": maximum,
        "equation_rows": equation_rows,
    }


def assemble_level(spec: dict[str, Any], level_id: str) -> Assembly:
    """Create the exact DEVSIM mesh/models/equations without solving."""
    validate_specification(spec)
    import devsim

    _assert_solver(spec, devsim)
    level = _level(spec, level_id)
    mesh_name = device = ""
    try:
        (
            mesh_name,
            device,
            region,
            coordinates,
            edges,
            edge_couple,
            node_volume,
        ) = _create_mesh(devsim, spec, level)
        assembly = Assembly(
            devsim=devsim,
            device=device,
            mesh_name=mesh_name,
            region=region,
            level=level,
            spec=spec,
            coordinates_cm=coordinates,
            edges=edges,
            edge_couple=edge_couple,
            node_volume_cm=node_volume,
            model_records=[],
        )
        _set_models(assembly)
        _set_equations_and_contacts(assembly)
        assembly.input_record = build_input_record(assembly)
        return assembly
    except Exception:
        if device:
            devsim.delete_device(device=device)
        if mesh_name:
            devsim.delete_mesh(mesh=mesh_name)
        raise


def build_input_record(assembly: Assembly) -> dict[str, Any]:
    spec = assembly.spec
    benchmark_hash = sha256_json(spec)
    unit = spec["dependencies"]["devsim"]["native_unit_boundary"]
    x_factor = float(unit["coordinate_cm_per_m"])
    solver_info = dict(assembly.devsim.get_parameter(name="info"))
    parameters = {
        name: float(
            assembly.devsim.get_parameter(
                device=assembly.device, region=assembly.region, name=name
            )
        )
        for name in (
            "ElectronCharge",
            "V_t",
            "Permittivity",
            "mu_n",
            "mu_p",
            "Temperature",
            "CrossSectionAreaCm2",
        )
    }
    command = [
        sys.executable,
        "-m",
        "physics_visualisations.manufactured_devsim_adapter",
        "run-level",
        "--spec",
        str(Path("benchmarks") / f"{spec['id']}.json"),
        "--level-id",
        assembly.level["id"],
        "--benchmark-sha256",
        benchmark_hash,
        "--output-dir",
        f"levels/{assembly.level['id']}",
    ]
    audit = _assembled_rhs_audit(assembly)
    record = {
        "$schema": "../../schemas/manufactured-devsim-input.schema.json",
        "schema_version": "manufactured-devsim-input/v0",
        "benchmark": {"id": spec["id"], "sha256": benchmark_hash},
        "adapter": {
            "module": "physics_visualisations.manufactured_devsim_adapter",
            "source_sha256": _source_sha256(),
        },
        "solver": {
            "name": "DEVSIM",
            "version": solver_info["version"],
            "extended_precision_available": bool(solver_info["extended_precision"]),
            "extended_flags": {
                "extended_model": True,
                "extended_equation": True,
                "extended_solver": True,
            },
        },
        "solve_performed": False,
        "level": dict(assembly.level),
        "native_unit_boundary": dict(unit),
        "mesh": {
            "generator": "DEVSIM native 1D mesh",
            "coordinate_unit": "cm",
            "x_min_cm": float(spec["domain"]["x_min_m"]) * x_factor,
            "x_max_cm": float(spec["domain"]["x_max_m"]) * x_factor,
            "requested_maximum_spacing_cm": float(assembly.level["maximum_spacing_m"])
            * x_factor,
            "node_count": len(assembly.coordinates_cm),
            "coordinates_cm": assembly.coordinates_cm,
            "edges": assembly.edges,
            "edge_couple": assembly.edge_couple,
            "node_volume_cm": assembly.node_volume_cm,
            "contact_node_ids": {
                "x_min": 0,
                "x_max": len(assembly.coordinates_cm) - 1,
            },
        },
        "parameters": parameters,
        "models": assembly.model_records,
        "equations": _equation_commands(assembly),
        "contacts": _contact_records(assembly),
        "solver_options": _solver_options(spec),
        "canonical_command": command,
        "assembly_audit": audit,
    }
    _schema_validate(record, INPUT_SCHEMA)
    validate_input_record(spec, record)
    tolerance = float(spec["execution"]["assembly_rhs_relative_tolerance"])
    if audit["maximum_relative_difference"] > tolerance:
        raise ManufacturedDevsimContractError(
            "DEVSIM assembled RHS disagrees with explicit EdgeCouple/NodeVolume/"
            "contact-row reconstruction: "
            f"{audit['maximum_relative_difference']:.17e} > {tolerance:.17e}"
        )
    return record


def validate_input_record(spec: dict[str, Any], record: dict[str, Any]) -> None:
    """Recompute load-bearing unit, source, equation, and contact semantics."""
    validate_specification(spec)
    _schema_validate(record, INPUT_SCHEMA)
    if record["benchmark"] != {"id": spec["id"], "sha256": sha256_json(spec)}:
        raise ManufacturedDevsimContractError("solver input benchmark mismatch")
    if not _source_sha256_is_admitted(spec, record["adapter"]["source_sha256"]):
        raise ManufacturedDevsimContractError("solver input adapter source mismatch")
    expected_level = _level(spec, record["level"]["id"])
    if record["level"] != expected_level:
        raise ManufacturedDevsimContractError("solver input mesh level mismatch")
    unit = spec["dependencies"]["devsim"]["native_unit_boundary"]
    if record["native_unit_boundary"] != unit:
        raise ManufacturedDevsimContractError("solver input unit boundary mismatch")
    material = spec["material"]
    q = float(material["elementary_charge_c"])
    expected_parameters = {
        "ElectronCharge": q,
        "V_t": float(material["boltzmann_constant_j_per_k"])
        * float(material["temperature_k"])
        / q,
        "Permittivity": float(material["relative_permittivity"])
        * float(material["vacuum_permittivity_f_per_m"])
        * float(unit["permittivity_f_per_cm_per_f_per_m"]),
        "mu_n": float(material["electron_mobility_m2_per_v_s"])
        * float(unit["mobility_cm2_per_v_s_per_m2_per_v_s"]),
        "mu_p": float(material["hole_mobility_m2_per_v_s"])
        * float(unit["mobility_cm2_per_v_s_per_m2_per_v_s"]),
        "Temperature": float(material["temperature_k"]),
        "CrossSectionAreaCm2": float(spec["domain"]["cross_section_area_m2"]) * 1e4,
    }
    if record["parameters"] != expected_parameters:
        raise ManufacturedDevsimContractError(
            "solver input material/cross-section parameter mismatch"
        )
    if record["solver_options"] != _solver_options(spec):
        raise ManufacturedDevsimContractError("solver input options mismatch")

    models = {model["name"]: model for model in record["models"]}
    if len(models) != len(record["models"]):
        raise ManufacturedDevsimContractError("solver model names must be unique")
    coordinates = record["mesh"]["coordinates_cm"]
    exact = [
        manufactured_values(spec, x_cm / float(unit["coordinate_cm_per_m"]))
        for x_cm in coordinates
    ]
    density_factor = float(unit["density_per_cm3_per_per_m3"])
    charge_factor = float(unit["charge_density_c_per_cm3_per_c_per_m3"])
    source_factor = float(unit["charge_source_a_per_cm3_per_a_per_m3"])
    expected_values = {
        "Potential": [value["potential_v"] for value in exact],
        "Electrons": [
            value["electron_density_per_m3"] * density_factor for value in exact
        ],
        "Holes": [value["hole_density_per_m3"] * density_factor for value in exact],
        "PoissonNodeSource": [
            -value["poisson_charge_density_c_per_m3"] * charge_factor for value in exact
        ],
        "ElectronNodeSource": [
            value["electron_generation_charge_density_a_per_m3"] * source_factor
            for value in exact
        ],
        "HoleNodeSource": [
            value["hole_generation_charge_density_a_per_m3"] * source_factor
            for value in exact
        ],
    }
    for name, expected in expected_values.items():
        if models.get(name, {}).get("values") != expected:
            raise ManufacturedDevsimContractError(
                f"solver input values/sign/unit mismatch for {name}"
            )
    expected_model_contracts = {
        "PoissonNodeSource": ("node", "C/cm^3", None),
        "ElectronNodeSource": ("node", "A/cm^3", None),
        "HoleNodeSource": ("node", "A/cm^3", None),
        "ElectricField": (
            "edge",
            "V/cm",
            "(Potential@n0-Potential@n1)*EdgeInverseLength",
        ),
        "PotentialEdgeFlux": (
            "edge",
            "C/cm^2",
            "Permittivity*ElectricField",
        ),
        "vdiff": (
            "edge",
            "dimensionless",
            "(Potential@n0-Potential@n1)/V_t",
        ),
        "Bern01": ("edge", "dimensionless", "B(vdiff)"),
        "ElectronCurrent": (
            "edge",
            "A/cm^2",
            "ElectronCharge*mu_n*EdgeInverseLength*V_t*"
            "kahan3(Electrons@n1*Bern01,Electrons@n1*vdiff,"
            "-Electrons@n0*Bern01)",
        ),
        "HoleCurrent": (
            "edge",
            "A/cm^2",
            "-ElectronCharge*mu_p*EdgeInverseLength*V_t*"
            "kahan3(Holes@n1*Bern01,-Holes@n0*Bern01,-Holes@n0*vdiff)",
        ),
    }
    for name, (association, native_unit, equation) in expected_model_contracts.items():
        model = models.get(name, {})
        if (
            model.get("association") != association
            or model.get("native_unit") != native_unit
            or (equation is not None and model.get("equation") != equation)
        ):
            raise ManufacturedDevsimContractError(
                f"solver input model sign/unit/expression mismatch for {name}"
            )

    expected_equations = [
        {
            "name": equation,
            "variable_name": variable,
            "edge_model": edge,
            "node_model": node,
            "variable_update": "positive" if variable != "Potential" else "default",
        }
        for equation, variable, edge, node in EQUATIONS
    ]
    if record["equations"] != expected_equations:
        raise ManufacturedDevsimContractError("solver input equation mapping mismatch")
    expected_contacts = {
        "x_min": (0, spec["boundary_conditions"]["x_min"]),
        "x_max": (
            len(coordinates) - 1,
            spec["boundary_conditions"]["x_max"],
        ),
    }
    for contact in record["contacts"]:
        node_id, boundary = expected_contacts[contact["name"]]
        expected_boundary = {
            "Potential": float(boundary["potential_v"]),
            "Electrons": float(boundary["electron_density_per_m3"]) * density_factor,
            "Holes": float(boundary["hole_density_per_m3"]) * density_factor,
        }
        if (
            contact["node_id"] != node_id
            or contact["boundary_values_native"] != expected_boundary
        ):
            raise ManufacturedDevsimContractError(
                f"solver input contact mapping mismatch for {contact['name']}"
            )
        expected_roles = {
            "PotentialEquation": ("PotentialEdgeFlux", "charge"),
            "ElectronContinuityEquation": ("ElectronCurrent", "current"),
            "HoleContinuityEquation": ("HoleCurrent", "current"),
        }
        for equation in contact["equations"]:
            expected_flux, expected_role = expected_roles[equation["name"]]
            if (
                equation["edge_flux_model"] != expected_flux
                or equation["edge_flux_role"] != expected_role
            ):
                raise ManufacturedDevsimContractError(
                    f"solver input contact flux role mismatch for {contact['name']}"
                )
    audit = record["assembly_audit"]
    if audit["nonlinear_solve_called"] or audit["maximum_relative_difference"] > float(
        spec["execution"]["assembly_rhs_relative_tolerance"]
    ):
        raise ManufacturedDevsimContractError("solver input assembly audit failed")


def assembly_probe(spec: dict[str, Any], level_id: str) -> dict[str, Any]:
    assembly = assemble_level(spec, level_id)
    try:
        assert assembly.input_record is not None
        return assembly.input_record
    finally:
        assembly.close()


def _field(association: str, unit: str, values: list[float]) -> dict[str, Any]:
    return {
        "association": association,
        "basis_order": 1 if association == "node" else 0,
        "unit": unit,
        "value_type": "float64",
        "values": values,
    }


def _validate_terminal_current_replay(
    spec: dict[str, Any], result: dict[str, Any]
) -> None:
    contact_rows = result["contact_rows"]
    if spec["id"] != "semiconductor-manufactured-operators-v2":
        if "terminal_current_replay" in contact_rows:
            raise ManufacturedDevsimContractError(
                "historical level result unexpectedly contains v2 contact replay"
            )
        return

    replay = contact_rows["terminal_current_replay"]
    convention = spec["contact_current_convention"]
    expected_header = {
        "api_orientation": convention["devsim_api_orientation"],
        "analytic_current_orientation": convention["analytic_current_orientation"],
        "edge_orientation": convention["edge_model_orientation"],
        "region_outward_relation": convention["region_outward_relation"],
        "native_quantity": "edge-current-model-times-EdgeCouple",
    }
    if any(replay[key] != value for key, value in expected_header.items()):
        raise ManufacturedDevsimContractError(
            "terminal-current replay convention differs from benchmark"
        )

    current_factor = float(
        spec["dependencies"]["devsim"]["native_unit_boundary"][
            "current_density_a_per_cm2_per_a_per_m2"
        ]
    )
    fields = result["fields"]
    identities = (
        (
            "ElectronContinuityEquation",
            "ElectronCurrent",
            "electron_current_density",
            "electron_current_density_a_per_m2",
            "x_min",
            0,
            1.0,
            "head-node0",
            float(spec["domain"]["x_min_m"]),
        ),
        (
            "ElectronContinuityEquation",
            "ElectronCurrent",
            "electron_current_density",
            "electron_current_density_a_per_m2",
            "x_max",
            len(fields["electron_current_density"]["values"]) - 1,
            -1.0,
            "tail-node1",
            float(spec["domain"]["x_max_m"]),
        ),
        (
            "HoleContinuityEquation",
            "HoleCurrent",
            "hole_current_density",
            "hole_current_density_a_per_m2",
            "x_min",
            0,
            1.0,
            "head-node0",
            float(spec["domain"]["x_min_m"]),
        ),
        (
            "HoleContinuityEquation",
            "HoleCurrent",
            "hole_current_density",
            "hole_current_density_a_per_m2",
            "x_max",
            len(fields["hole_current_density"]["values"]) - 1,
            -1.0,
            "tail-node1",
            float(spec["domain"]["x_max_m"]),
        ),
    )
    if len(replay["records"]) != len(identities):
        raise ManufacturedDevsimContractError(
            "terminal-current replay record count mismatch"
        )
    recomputed_errors = []
    for record, identity in zip(replay["records"], identities, strict=True):
        (
            equation,
            edge_model,
            field_name,
            analytic_key,
            contact,
            edge_index,
            sign,
            role,
            x_m,
        ) = identity
        if (
            record["equation"],
            record["edge_model"],
            record["contact"],
            record["edge_index"],
            record["contact_edge_node_role"],
        ) != (equation, edge_model, contact, edge_index, role):
            raise ManufacturedDevsimContractError(
                "terminal-current replay identity/order mismatch"
            )
        field_edge_native = (
            float(fields[field_name]["values"][edge_index]) * current_factor
        )
        edge_native = float(record["edge_current_density_native"])
        analytic_native = manufactured_values(spec, x_m)[analytic_key] * current_factor
        couple = float(record["edge_couple"])
        expected = sign * edge_native * couple
        analytic_expected = sign * analytic_native * couple
        observed = float(record["observed_api_current_native"])
        error = abs(observed - expected) / max(abs(observed), abs(expected), 1e-30)
        numeric_checks = {
            "edge_current_density_native": edge_native,
            "analytic_current_density_native": analytic_native,
            "analytic_expected_api_current_native": analytic_expected,
            "expected_api_current_native": expected,
            "region_outward_current_native": -observed,
            "mapping_relative_error": error,
        }
        if (
            couple != 1.0
            or not math.isclose(
                edge_native, field_edge_native, rel_tol=2e-15, abs_tol=1e-30
            )
            or any(float(record[key]) != value for key, value in numeric_checks.items())
        ):
            raise ManufacturedDevsimContractError(
                "terminal-current replay numerical reconstruction mismatch"
            )
        recomputed_errors.append(error)
    if float(contact_rows["terminal_current_mapping_maximum_relative"]) != max(
        recomputed_errors
    ):
        raise ManufacturedDevsimContractError(
            "terminal-current replay maximum mismatch"
        )


def validate_level_result(spec: dict[str, Any], result: dict[str, Any]) -> None:
    """Validate result semantics that JSON Schema cannot express."""
    validate_specification(spec)
    _schema_validate(result, LEVEL_RESULT_SCHEMA)
    if result["benchmark"] != {"id": spec["id"], "sha256": sha256_json(spec)}:
        raise ManufacturedDevsimContractError("level result benchmark mismatch")
    if result["level"] != _level(spec, result["level"]["id"]):
        raise ManufacturedDevsimContractError("level result mesh identity mismatch")
    if (
        result["status"] != "converged"
        or not result["solver"]["converged"]
        or not result["solver"]["solve_performed"]
    ):
        raise ManufacturedDevsimContractError("level result is not converged evidence")
    mesh = result["mesh"]
    node_count = int(mesh["node_count"])
    coordinates = mesh["coordinates_m"]
    edges = mesh["edges"]
    if len(coordinates) != node_count or len(edges) != node_count - 1:
        raise ManufacturedDevsimContractError("level result mesh cardinality mismatch")
    if not all(
        edge == [index, index + 1] for index, edge in enumerate(edges)
    ) or not all(
        left < right for left, right in zip(coordinates, coordinates[1:], strict=False)
    ):
        raise ManufacturedDevsimContractError(
            "level result mesh ordering/orientation mismatch"
        )
    for name, field in result["fields"].items():
        expected_count = node_count if field["association"] == "node" else len(edges)
        if len(field["values"]) != expected_count:
            raise ManufacturedDevsimContractError(
                f"level result field cardinality mismatch for {name}"
            )
        if not all(math.isfinite(float(value)) for value in field["values"]):
            raise ManufacturedDevsimContractError(
                f"level result field is non-finite for {name}"
            )
    if (
        not result["assembly_audit"]["passed"]
        or result["contact_rows"]["semantics"]
        != "dirichlet-constraint-rows-not-continuity-pde-rows"
    ):
        raise ManufacturedDevsimContractError(
            "level result adapter/contact-row audit failed"
        )
    _validate_terminal_current_replay(spec, result)


def validate_level_artifacts(
    spec: dict[str, Any],
    result: dict[str, Any],
    level_dir: Path,
    study_dir: Path,
) -> None:
    """Reopen all hash-bound child artifacts before study composition."""
    validate_level_result(spec, result)
    input_path = level_dir / "solver-input.json"
    if sha256_bytes(input_path.read_bytes()) != result["input_sha256"]:
        raise ManufacturedDevsimContractError("level solver-input hash mismatch")
    validate_input_record(spec, load_json(input_path))
    study_root = study_dir.resolve()
    for reference in result["continuity_residuals"].values():
        if not isinstance(reference, dict):
            continue
        path = (study_dir / reference["path"]).resolve()
        if not path.is_relative_to(study_root) or not path.is_file():
            raise ManufacturedDevsimContractError("unsafe residual-map path")
        if sha256_bytes(path.read_bytes()) != reference["sha256"]:
            raise ManufacturedDevsimContractError("residual-map hash mismatch")
        residual = load_json(path)
        _schema_validate(residual, RESIDUAL_SCHEMA)
        for metric in ("maximum_local_relative", "global_relative"):
            if float(reference[metric]) != float(residual["metrics"][metric]):
                raise ManufacturedDevsimContractError(
                    f"residual-map metric mismatch for {metric}"
                )


def _relative_l2_node(
    coordinates_m: list[float],
    numeric: list[float],
    exact_key: str,
    spec: dict[str, Any],
) -> float:
    numerator = denominator = 0.0
    points = (-math.sqrt(3.0 / 5.0), 0.0, math.sqrt(3.0 / 5.0))
    weights = (5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0)
    for index in range(len(coordinates_m) - 1):
        left, right = coordinates_m[index : index + 2]
        centre = 0.5 * (left + right)
        half = 0.5 * (right - left)
        for point, weight in zip(points, weights, strict=True):
            x = centre + half * point
            fraction = (x - left) / (right - left)
            approximation = (
                numeric[index] * (1.0 - fraction) + numeric[index + 1] * fraction
            )
            exact = manufactured_values(spec, x)[exact_key]
            numerator += weight * half * (approximation - exact) ** 2
            denominator += weight * half * exact**2
    return math.sqrt(numerator / denominator)


def _relative_l2_edge(
    coordinates_m: list[float],
    numeric: list[float],
    exact_key: str,
    spec: dict[str, Any],
) -> float:
    numerator = denominator = 0.0
    points = (-math.sqrt(3.0 / 5.0), 0.0, math.sqrt(3.0 / 5.0))
    weights = (5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0)
    for index, approximation in enumerate(numeric):
        left, right = coordinates_m[index : index + 2]
        centre = 0.5 * (left + right)
        half = 0.5 * (right - left)
        for point, weight in zip(points, weights, strict=True):
            x = centre + half * point
            exact = manufactured_values(spec, x)[exact_key]
            numerator += weight * half * (approximation - exact) ** 2
            denominator += weight * half * exact**2
    return math.sqrt(numerator / denominator)


def _solver_summary(info: dict[str, Any]) -> tuple[int, float]:
    iterations = list(info.get("iterations", []))
    if not iterations:
        return 0, 0.0 if info.get("converged") else 1.0
    devices = iterations[-1].get("devices", [])
    final = float(devices[0]["relative_error"]) if devices else 1.0
    return len(iterations), final


def _continuity_map(
    assembly: Assembly, edge_model: str, node_model: str
) -> dict[str, Any]:
    spec = assembly.spec
    area_m2 = float(spec["domain"]["cross_section_area_m2"])
    area_cm2 = area_m2 * 1e4
    current_si = [
        value * 1e4
        for value in _float_values(
            assembly.devsim.get_edge_model_values(
                device=assembly.device, region=assembly.region, name=edge_model
            )
        )
    ]
    volume_m3 = [value * 1e-2 * area_m2 for value in assembly.node_volume_cm]
    source_native = _float_values(
        assembly.devsim.get_node_model_values(
            device=assembly.device, region=assembly.region, name=node_model
        )
    )
    sources = [
        source * volume_cm * area_cm2
        for source, volume_cm in zip(
            source_native, assembly.node_volume_cm, strict=True
        )
    ]
    sources[0] = 0.0
    sources[-1] = 0.0
    edge_measure = [couple * area_m2 for couple in assembly.edge_couple]
    edge_flux = [
        current * measure
        for current, measure in zip(current_si, edge_measure, strict=True)
    ]
    boundary = [0.0] * len(volume_m3)
    boundary[0] = -edge_flux[0]
    boundary[-1] = edge_flux[-1]
    return dual_cell_continuity_residual_map(
        edges=assembly.edges,
        edge_current_density_a_per_m2=current_si,
        edge_interface_measure_m2=edge_measure,
        dual_cell_volume_m3=volume_m3,
        integrated_node_source_a=sources,
        boundary_outward_current_a=boundary,
        normalisation_floor_a=float(
            spec["acceptance"]["continuity_residual"]["normalisation_floor_a"]
        ),
    )


def _terminal_current_replay(assembly: Assembly) -> dict[str, Any]:
    """Replay DEVSIM's contact API orientation against edge and analytic signs."""
    spec = assembly.spec
    convention = spec["contact_current_convention"]
    current_factor = float(
        spec["dependencies"]["devsim"]["native_unit_boundary"][
            "current_density_a_per_cm2_per_a_per_m2"
        ]
    )
    x_min_m = float(spec["domain"]["x_min_m"])
    x_max_m = float(spec["domain"]["x_max_m"])
    records: list[dict[str, Any]] = []
    for equation, edge_model, analytic_key in (
        (
            "ElectronContinuityEquation",
            "ElectronCurrent",
            "electron_current_density_a_per_m2",
        ),
        (
            "HoleContinuityEquation",
            "HoleCurrent",
            "hole_current_density_a_per_m2",
        ),
    ):
        edge_values = _float_values(
            assembly.devsim.get_edge_model_values(
                device=assembly.device, region=assembly.region, name=edge_model
            )
        )
        for contact, edge_index, sign, role, x_m in (
            ("x_min", 0, 1.0, "head-node0", x_min_m),
            ("x_max", len(edge_values) - 1, -1.0, "tail-node1", x_max_m),
        ):
            couple = assembly.edge_couple[edge_index]
            edge_current = edge_values[edge_index]
            expected = sign * edge_current * couple
            observed = float(
                assembly.devsim.get_contact_current(
                    device=assembly.device, contact=contact, equation=equation
                )
            )
            analytic_current = (
                manufactured_values(spec, x_m)[analytic_key] * current_factor
            )
            records.append(
                {
                    "equation": equation,
                    "edge_model": edge_model,
                    "contact": contact,
                    "edge_index": edge_index,
                    "contact_edge_node_role": role,
                    "edge_current_density_native": edge_current,
                    "edge_couple": couple,
                    "analytic_current_density_native": analytic_current,
                    "analytic_expected_api_current_native": (
                        sign * analytic_current * couple
                    ),
                    "expected_api_current_native": expected,
                    "observed_api_current_native": observed,
                    "region_outward_current_native": -observed,
                    "mapping_relative_error": abs(observed - expected)
                    / max(abs(observed), abs(expected), 1e-30),
                }
            )
    return {
        "api_orientation": convention["devsim_api_orientation"],
        "analytic_current_orientation": convention["analytic_current_orientation"],
        "edge_orientation": convention["edge_model_orientation"],
        "region_outward_relation": convention["region_outward_relation"],
        "native_quantity": "edge-current-model-times-EdgeCouple",
        "records": records,
    }


def _contact_metrics(assembly: Assembly) -> dict[str, Any]:
    spec = assembly.spec
    density_factor = float(
        spec["dependencies"]["devsim"]["native_unit_boundary"][
            "density_per_cm3_per_per_m3"
        ]
    )
    potential_errors = []
    electron_errors = []
    hole_errors = []
    for contact, node in (("x_min", 0), ("x_max", len(assembly.coordinates_cm) - 1)):
        boundary = spec["boundary_conditions"][contact]
        for variable, expected, target in (
            ("Potential", float(boundary["potential_v"]), potential_errors),
            (
                "Electrons",
                float(boundary["electron_density_per_m3"]) * density_factor,
                electron_errors,
            ),
            (
                "Holes",
                float(boundary["hole_density_per_m3"]) * density_factor,
                hole_errors,
            ),
        ):
            values = _float_values(
                assembly.devsim.get_node_model_values(
                    device=assembly.device, region=assembly.region, name=variable
                )
            )
            error = abs(values[node] - expected)
            target.append(error if variable == "Potential" else error / expected)
    result = {
        "semantics": "dirichlet-constraint-rows-not-continuity-pde-rows",
        "potential_maximum_abs_v": max(potential_errors),
        "electron_maximum_relative": max(electron_errors),
        "hole_maximum_relative": max(hole_errors),
    }
    if spec["id"] == "semiconductor-manufactured-operators-v2":
        replay = _terminal_current_replay(assembly)
        result["terminal_current_mapping_maximum_relative"] = max(
            record["mapping_relative_error"] for record in replay["records"]
        )
        result["terminal_current_replay"] = replay
        return result

    # Preserve the exact historical v0/v1 comparison and its rejected v1
    # result.  Those versions compared the DEVSIM API value to the region-
    # outward sign, which is the negative of DEVSIM's contact-outward sign.
    mapping_errors = []
    for equation, edge_model in (
        ("ElectronContinuityEquation", "ElectronCurrent"),
        ("HoleContinuityEquation", "HoleCurrent"),
    ):
        edge = _float_values(
            assembly.devsim.get_edge_model_values(
                device=assembly.device, region=assembly.region, name=edge_model
            )
        )
        for contact, expected in (("x_min", -edge[0]), ("x_max", edge[-1])):
            observed = float(
                assembly.devsim.get_contact_current(
                    device=assembly.device, contact=contact, equation=equation
                )
            )
            mapping_errors.append(
                abs(observed - expected) / max(abs(observed), abs(expected), 1e-30)
            )
    result["terminal_current_mapping_maximum_relative"] = max(mapping_errors)
    return result


def solve_level(
    spec: dict[str, Any],
    level_id: str,
    output_dir: Path,
    canonical_command: list[str] | None = None,
) -> dict[str, Any]:
    """Run one admitted level; intended only for the bounded child command."""
    assembly = assemble_level(spec, level_id)
    output_dir.mkdir(parents=True, exist_ok=False)
    try:
        assert assembly.input_record is not None
        input_record = dict(assembly.input_record)
        if canonical_command is not None:
            input_record["canonical_command"] = canonical_command
            validate_input_record(spec, input_record)
        solver_log_path = output_dir / "solver.log"
        solver_log_path.write_text("", encoding="utf-8")
        input_hash = write_json(output_dir / "solver-input.json", input_record)
        with (
            solver_log_path.open("a", encoding="utf-8", buffering=1) as solver_log,
            contextlib.redirect_stdout(solver_log),
            contextlib.redirect_stderr(solver_log),
        ):
            info = _jsonable(dict(assembly.devsim.solve(**_solver_options(spec))))
        if not info.get("converged", False):
            raise ManufacturedDevsimContractError("DEVSIM returned nonconverged")

        post_audit = _assembled_rhs_audit(assembly)
        tolerance = float(spec["execution"]["assembly_rhs_relative_tolerance"])
        coordinates_m = [value / 100.0 for value in assembly.coordinates_cm]
        potential = _float_values(
            assembly.devsim.get_node_model_values(
                device=assembly.device, region=assembly.region, name="Potential"
            )
        )
        electrons = [
            value * 1e6
            for value in _float_values(
                assembly.devsim.get_node_model_values(
                    device=assembly.device, region=assembly.region, name="Electrons"
                )
            )
        ]
        holes = [
            value * 1e6
            for value in _float_values(
                assembly.devsim.get_node_model_values(
                    device=assembly.device, region=assembly.region, name="Holes"
                )
            )
        ]
        electron_current = [
            value * 1e4
            for value in _float_values(
                assembly.devsim.get_edge_model_values(
                    device=assembly.device,
                    region=assembly.region,
                    name="ElectronCurrent",
                )
            )
        ]
        hole_current = [
            value * 1e4
            for value in _float_values(
                assembly.devsim.get_edge_model_values(
                    device=assembly.device, region=assembly.region, name="HoleCurrent"
                )
            )
        ]
        electron_map = _continuity_map(
            assembly, "ElectronCurrent", "ElectronNodeSource"
        )
        hole_map = _continuity_map(assembly, "HoleCurrent", "HoleNodeSource")
        _schema_validate(electron_map, RESIDUAL_SCHEMA)
        _schema_validate(hole_map, RESIDUAL_SCHEMA)
        electron_hash = write_json(
            output_dir / "electron-residual-map.json", electron_map
        )
        hole_hash = write_json(output_dir / "hole-residual-map.json", hole_map)
        iterations, final_relative = _solver_summary(info)
        result = {
            "$schema": "../../schemas/manufactured-devsim-level-result.schema.json",
            "schema_version": (
                "manufactured-devsim-level-result/v1"
                if spec["id"] == "semiconductor-manufactured-operators-v2"
                else "manufactured-devsim-level-result/v0"
            ),
            "status": "converged",
            "benchmark": {"id": spec["id"], "sha256": sha256_json(spec)},
            "input_sha256": input_hash,
            "level": dict(assembly.level),
            "solver": {
                "name": "DEVSIM",
                "version": "2.10.0",
                "solve_performed": True,
                "converged": True,
                "iteration_count": iterations,
                "final_relative_error": final_relative,
                "raw_info": info,
            },
            "mesh": {
                "node_count": len(coordinates_m),
                "coordinates_m": coordinates_m,
                "edges": assembly.edges,
            },
            "fields": {
                "potential": _field("node", "V", potential),
                "electron_density": _field("node", "m^-3", electrons),
                "hole_density": _field("node", "m^-3", holes),
                "electron_current_density": _field("edge", "A/m^2", electron_current),
                "hole_current_density": _field("edge", "A/m^2", hole_current),
            },
            "relative_l2_errors": {
                "potential": _relative_l2_node(
                    coordinates_m, potential, "potential_v", spec
                ),
                "electron_density": _relative_l2_node(
                    coordinates_m, electrons, "electron_density_per_m3", spec
                ),
                "hole_density": _relative_l2_node(
                    coordinates_m, holes, "hole_density_per_m3", spec
                ),
                "electron_current_density": _relative_l2_edge(
                    coordinates_m,
                    electron_current,
                    "electron_current_density_a_per_m2",
                    spec,
                ),
                "hole_current_density": _relative_l2_edge(
                    coordinates_m, hole_current, "hole_current_density_a_per_m2", spec
                ),
            },
            "assembly_audit": {
                "maximum_relative_difference": post_audit[
                    "maximum_relative_difference"
                ],
                "passed": post_audit["maximum_relative_difference"] <= tolerance,
            },
            "contact_rows": _contact_metrics(assembly),
            "continuity_residuals": {
                "source_rows": (
                    "bulk-pde-nodes-only-contact-node-source-omitted-because-"
                    "contact-row-replaces-bulk-row"
                ),
                "electron_map": {
                    "path": f"levels/{level_id}/electron-residual-map.json",
                    "sha256": electron_hash,
                    **{
                        key: electron_map["metrics"][key]
                        for key in ("maximum_local_relative", "global_relative")
                    },
                },
                "hole_map": {
                    "path": f"levels/{level_id}/hole-residual-map.json",
                    "sha256": hole_hash,
                    **{
                        key: hole_map["metrics"][key]
                        for key in ("maximum_local_relative", "global_relative")
                    },
                },
            },
        }
        validate_level_result(spec, result)
        write_json(output_dir / "level-result.json", result)
        return result
    finally:
        assembly.close()


def _failure(
    spec: dict[str, Any],
    *,
    stage: str,
    level_id: str | None,
    reason: str,
    returncode: int | None,
    command: list[str],
    completed: list[str],
    artifacts: dict[str, str] | None = None,
) -> dict[str, Any]:
    result = {
        "$schema": "../../schemas/manufactured-execution-failure.schema.json",
        "schema_version": "manufactured-execution-failure/v0",
        "status": "rejected",
        "benchmark": {"id": spec["id"], "sha256": sha256_json(spec)},
        "stage": stage,
        "level_id": level_id,
        "reason": reason,
        "returncode": returncode,
        "timeout_s": int(spec["execution"]["level_timeout_s"]),
        "command": command,
        "completed_level_ids": completed,
        "artifacts": artifacts or {},
    }
    _schema_validate(result, FAILURE_SCHEMA)
    return result


def _run_files(output_dir: Path) -> list[Path]:
    return sorted(
        (
            path
            for path in output_dir.rglob("*")
            if path.is_file() and path.name != "SHA256SUMS"
        ),
        key=lambda path: path.relative_to(output_dir).as_posix(),
    )


def _retained_artifacts(output_dir: Path) -> dict[str, str]:
    """Hash every retained file that predates the terminal failure record."""
    return {
        path.relative_to(output_dir).as_posix(): sha256_bytes(path.read_bytes())
        for path in _run_files(output_dir)
        if path.name != "execution-failure.json"
    }


def _write_run_inventory(output_dir: Path) -> None:
    """Write a complete sorted inventory, excluding only the inventory itself."""
    for path in output_dir.rglob("*"):
        if path.is_symlink():
            raise ManufacturedDevsimContractError(
                "run bundle cannot inventory symbolic links"
            )
    lines = [
        f"{sha256_bytes(path.read_bytes())}  "
        f"{path.relative_to(output_dir).as_posix()}\n"
        for path in _run_files(output_dir)
    ]
    (output_dir / "SHA256SUMS").write_text("".join(lines), encoding="utf-8")


def _verify_run_inventory(output_dir: Path) -> dict[str, str]:
    inventory_path = output_dir / "SHA256SUMS"
    if not inventory_path.is_file() or inventory_path.is_symlink():
        raise ManufacturedDevsimContractError("run bundle is missing SHA256SUMS")
    for path in output_dir.rglob("*"):
        if path.is_symlink():
            raise ManufacturedDevsimContractError(
                "run bundle inventory cannot contain symbolic links"
            )
    entries: dict[str, str] = {}
    for line in inventory_path.read_text(encoding="utf-8").splitlines():
        try:
            expected, name = line.split("  ", 1)
        except ValueError as error:
            raise ManufacturedDevsimContractError(
                "malformed SHA256SUMS line"
            ) from error
        relative = Path(name)
        path = (output_dir / relative).resolve()
        if (
            len(expected) != 64
            or any(character not in "0123456789abcdef" for character in expected)
            or not name
            or relative.is_absolute()
            or ".." in relative.parts
            or relative.as_posix() != name
            or not path.is_relative_to(output_dir.resolve())
            or name in entries
        ):
            raise ManufacturedDevsimContractError(
                "unsafe or duplicate SHA256SUMS entry"
            )
        entries[name] = expected
    actual = {
        path.relative_to(output_dir).as_posix() for path in _run_files(output_dir)
    }
    if set(entries) != actual:
        missing = sorted(actual - set(entries))
        stale = sorted(set(entries) - actual)
        raise ManufacturedDevsimContractError(
            f"SHA256SUMS inventory mismatch: unlisted={missing}, stale={stale}"
        )
    if list(entries) != sorted(entries):
        raise ManufacturedDevsimContractError("SHA256SUMS entries are not sorted")
    for name, expected in entries.items():
        if sha256_bytes((output_dir / name).read_bytes()) != expected:
            raise ManufacturedDevsimContractError(f"SHA256SUMS mismatch for {name}")
    return entries


def _snapshot_benchmark(
    spec_path: Path, output_dir: Path, spec: dict[str, Any]
) -> None:
    source_bytes = spec_path.read_bytes()
    if load_json(spec_path) != spec:
        raise ManufacturedDevsimContractError("benchmark changed while run was staged")
    (output_dir / "benchmark.json").write_bytes(source_bytes)


def _write_run_readme(
    output_dir: Path,
    spec: dict[str, Any],
    *,
    outcome: str,
    detail: str,
) -> None:
    text = (
        f"# {spec['id']}\n\n"
        "Question: do DEVSIM's manufactured Poisson and bipolar-continuity "
        "operators meet the frozen sign, unit, contact-current, conservation, "
        "accuracy, and refinement gates?\n\n"
        f"Result: **{outcome}** — {detail}\n\n"
        "`benchmark.json` is the exact admitted input. `solver-evidence.json` "
        "and `validation-report.json` carry the numerical result when all "
        "levels completed. `execution-failure.json`, when present, is the "
        "authoritative rejected terminal outcome. `SHA256SUMS` inventories "
        "every other retained file.\n"
    )
    (output_dir / "README.md").write_text(text, encoding="utf-8")


def _finish_failure(
    output_dir: Path, spec: dict[str, Any], **failure_options: Any
) -> int:
    _write_run_readme(
        output_dir,
        spec,
        outcome="rejected",
        detail=(
            f"stage `{failure_options['stage']}` ended with reason "
            f"`{failure_options['reason']}`"
        ),
    )
    failure = _failure(
        spec,
        artifacts=_retained_artifacts(output_dir),
        **failure_options,
    )
    write_json(output_dir / "execution-failure.json", failure)
    _write_run_inventory(output_dir)
    return 1


def run_study(spec_path: Path, output_dir: Path, admitted_hash: str) -> int:
    spec = load_json(spec_path)
    validate_specification(spec)
    benchmark_hash = sha256_json(spec)
    base_command = [
        sys.executable,
        "-m",
        "physics_visualisations.manufactured_devsim_adapter",
    ]
    if output_dir.exists() and any(output_dir.iterdir()):
        raise ManufacturedDevsimContractError(
            "output directory must be absent or empty"
        )
    output_dir.mkdir(parents=True, exist_ok=True)
    _snapshot_benchmark(spec_path, output_dir, spec)
    if admitted_hash != benchmark_hash:
        return _finish_failure(
            output_dir,
            spec,
            stage="admission",
            level_id=None,
            reason="benchmark-hash-mismatch",
            returncode=None,
            command=base_command + ["run"],
            completed=[],
        )
    completed_ids: list[str] = []
    results: list[dict[str, Any]] = []
    for level in spec["mesh_refinement"]["levels"]:
        level_dir = output_dir / "levels" / level["id"]
        command = base_command + [
            "run-level",
            "--spec",
            str(spec_path),
            "--level-id",
            level["id"],
            "--benchmark-sha256",
            benchmark_hash,
            "--output-dir",
            str(level_dir),
        ]
        try:
            completed = subprocess.run(
                command,
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=int(spec["execution"]["level_timeout_s"]),
                check=False,
            )
        except subprocess.TimeoutExpired as error:
            log_path = output_dir / f"{level['id']}.log"
            output = error.stdout or ""
            if isinstance(output, bytes):
                output = output.decode("utf-8", errors="replace")
            log_path.write_text(output, encoding="utf-8")
            return _finish_failure(
                output_dir,
                spec,
                stage="solve",
                level_id=level["id"],
                reason="timeout",
                returncode=None,
                command=command,
                completed=completed_ids,
            )
        log_path = output_dir / f"{level['id']}.log"
        log_path.write_text(completed.stdout, encoding="utf-8")
        if completed.returncode != 0:
            return _finish_failure(
                output_dir,
                spec,
                stage="solve",
                level_id=level["id"],
                reason="nonzero-exit",
                returncode=completed.returncode,
                command=command,
                completed=completed_ids,
            )
        try:
            result = load_json(level_dir / "level-result.json")
            validate_level_artifacts(spec, result, level_dir, output_dir)
        except Exception:
            return _finish_failure(
                output_dir,
                spec,
                stage="result-validation",
                level_id=level["id"],
                reason="malformed-result",
                returncode=completed.returncode,
                command=command,
                completed=completed_ids,
            )
        results.append(result)
        completed_ids.append(level["id"])

    evidence = {
        "$schema": "../../schemas/manufactured-solver-evidence.schema.json",
        "schema_version": "manufactured-solver-evidence/v0",
        "benchmark": {"id": spec["id"], "sha256": benchmark_hash},
        "solver": {
            "name": "DEVSIM",
            "version": "2.10.0",
            "converged": all(result["solver"]["converged"] for result in results),
            "all_levels_fresh": True,
        },
        "field_contracts": spec["field_contracts"],
        "levels": [
            {
                **result["level"],
                "node_count": result["mesh"]["node_count"],
                "input_sha256": result["input_sha256"],
                "result_sha256": sha256_bytes(
                    (
                        output_dir
                        / "levels"
                        / result["level"]["id"]
                        / "level-result.json"
                    ).read_bytes()
                ),
                "solver_final_relative_error": result["solver"]["final_relative_error"],
                "row_semantics": result["contact_rows"]["semantics"],
                "adapter_contract": {
                    "assembly_rhs_maximum_relative": result["assembly_audit"][
                        "maximum_relative_difference"
                    ],
                    "contact_potential_maximum_abs_v": result["contact_rows"][
                        "potential_maximum_abs_v"
                    ],
                    "contact_electron_maximum_relative": result["contact_rows"][
                        "electron_maximum_relative"
                    ],
                    "contact_hole_maximum_relative": result["contact_rows"][
                        "hole_maximum_relative"
                    ],
                    "terminal_current_mapping_maximum_relative": result["contact_rows"][
                        "terminal_current_mapping_maximum_relative"
                    ],
                },
                "relative_l2_errors": result["relative_l2_errors"],
                "continuity_residuals": {
                    "electron_maximum_local_relative": result["continuity_residuals"][
                        "electron_map"
                    ]["maximum_local_relative"],
                    "hole_maximum_local_relative": result["continuity_residuals"][
                        "hole_map"
                    ]["maximum_local_relative"],
                    "electron_global_relative": result["continuity_residuals"][
                        "electron_map"
                    ]["global_relative"],
                    "hole_global_relative": result["continuity_residuals"]["hole_map"][
                        "global_relative"
                    ],
                },
            }
            for result in results
        ],
    }
    write_json(output_dir / "solver-evidence.json", evidence)
    report = assess_solver_evidence(spec, evidence)
    report_path = output_dir / "validation-report.json"
    write_json(report_path, report)
    if report["status"] != "accepted":
        return _finish_failure(
            output_dir,
            spec,
            stage="study-validation",
            level_id=None,
            reason="rejected-result",
            returncode=0,
            command=base_command + ["run"],
            completed=completed_ids,
        )
    _write_run_readme(
        output_dir,
        spec,
        outcome="accepted",
        detail="all frozen adapter and scientific gates passed",
    )
    _write_run_inventory(output_dir)
    return 0


def _reopen_completed_levels(
    spec: dict[str, Any],
    output_dir: Path,
    completed_ids: list[str],
    evidence: dict[str, Any] | None,
) -> list[str]:
    expected_ids = [level["id"] for level in spec["mesh_refinement"]["levels"]]
    if completed_ids != expected_ids[: len(completed_ids)]:
        raise ManufacturedDevsimContractError(
            "completed manufactured levels are not the frozen prefix"
        )
    evidence_levels = (
        {level["id"]: level for level in evidence["levels"]}
        if evidence is not None
        else {}
    )
    for level_id in completed_ids:
        level_dir = output_dir / "levels" / level_id
        for required in (
            output_dir / f"{level_id}.log",
            level_dir / "solver.log",
            level_dir / "solver-input.json",
            level_dir / "level-result.json",
        ):
            if not required.is_file():
                raise ManufacturedDevsimContractError(
                    f"completed level is missing {required.relative_to(output_dir)}"
                )
        result_path = level_dir / "level-result.json"
        result = load_json(result_path)
        validate_level_artifacts(spec, result, level_dir, output_dir)
        if evidence is not None:
            summary = evidence_levels.get(level_id)
            if summary is None:
                raise ManufacturedDevsimContractError(
                    f"solver evidence is missing level {level_id}"
                )
            if summary["input_sha256"] != result["input_sha256"] or summary[
                "result_sha256"
            ] != sha256_bytes(result_path.read_bytes()):
                raise ManufacturedDevsimContractError(
                    f"solver evidence artifact hash mismatch for {level_id}"
                )
    if evidence is not None and set(evidence_levels) != set(completed_ids):
        raise ManufacturedDevsimContractError(
            "solver evidence level set differs from completed levels"
        )
    return completed_ids


def _reopen_failed_level(
    spec: dict[str, Any], output_dir: Path, failure: dict[str, Any]
) -> None:
    level_id = failure["level_id"]
    if level_id is None:
        return
    parent_log = output_dir / f"{level_id}.log"
    if not parent_log.is_file():
        raise ManufacturedDevsimContractError(
            f"failed level is missing parent log {parent_log.name}"
        )
    level_dir = output_dir / "levels" / level_id
    if not level_dir.exists():
        return
    solver_log = level_dir / "solver.log"
    input_path = level_dir / "solver-input.json"
    if not solver_log.is_file() or not input_path.is_file():
        raise ManufacturedDevsimContractError(
            "started failed level is missing its child log or solver input"
        )
    validate_input_record(spec, load_json(input_path))


def validate_run_bundle(spec_path: Path, output_dir: Path) -> dict[str, Any]:
    """Independently reopen one terminal accepted or rejected run package."""
    spec = load_json(spec_path)
    validate_specification(spec)
    benchmark_identity = {"id": spec["id"], "sha256": sha256_json(spec)}
    entries = _verify_run_inventory(output_dir)
    if (
        spec["id"] == "semiconductor-manufactured-operators-v2"
        and "README.md" not in entries
    ):
        raise ManufacturedDevsimContractError("v2 run bundle is missing README.md")
    benchmark_path = output_dir / "benchmark.json"
    if (
        not benchmark_path.is_file()
        or benchmark_path.read_bytes() != spec_path.read_bytes()
        or load_json(benchmark_path) != spec
    ):
        raise ManufacturedDevsimContractError(
            "run benchmark snapshot differs from the admitted source bytes"
        )

    failure_path = output_dir / "execution-failure.json"
    evidence_path = output_dir / "solver-evidence.json"
    report_path = output_dir / "validation-report.json"
    accepted_report_present = False

    if failure_path.is_file():
        failure = load_json(failure_path)
        _schema_validate(failure, FAILURE_SCHEMA)
        if failure["benchmark"] != benchmark_identity:
            raise ManufacturedDevsimContractError(
                "execution failure benchmark identity mismatch"
            )
        expected_artifacts = {
            name: digest
            for name, digest in entries.items()
            if name != "execution-failure.json"
        }
        if failure["artifacts"] != expected_artifacts:
            raise ManufacturedDevsimContractError(
                "execution failure artifact map is not the complete "
                "pre-terminal inventory"
            )
        completed_ids = list(failure["completed_level_ids"])
        evidence = load_json(evidence_path) if evidence_path.is_file() else None
        _reopen_completed_levels(spec, output_dir, completed_ids, evidence)
        _reopen_failed_level(spec, output_dir, failure)
        if evidence is None:
            if report_path.exists():
                raise ManufacturedDevsimContractError(
                    "rejected run has a validation report without solver evidence"
                )
        else:
            if not report_path.is_file():
                raise ManufacturedDevsimContractError(
                    "rejected solver evidence is missing its validation report"
                )
            report = load_json(report_path)
            recomputed = assess_solver_evidence(spec, evidence)
            if report != recomputed:
                raise ManufacturedDevsimContractError(
                    "stored rejected validation report differs on recomputation"
                )
            if report["status"] == "accepted":
                raise ManufacturedDevsimContractError(
                    "rejected run exposes an accepted validation report"
                )
        outcome = "rejected"
        checked_ids = completed_ids
    else:
        if not evidence_path.is_file() or not report_path.is_file():
            raise ManufacturedDevsimContractError(
                "run has neither terminal failure nor complete success evidence"
            )
        evidence = load_json(evidence_path)
        report = load_json(report_path)
        recomputed = assess_solver_evidence(spec, evidence)
        if report != recomputed or report["status"] != "accepted":
            raise ManufacturedDevsimContractError(
                "success report is not independently reproducible as accepted"
            )
        expected_ids = [level["id"] for level in spec["mesh_refinement"]["levels"]]
        checked_ids = _reopen_completed_levels(spec, output_dir, expected_ids, evidence)
        accepted_report_present = True
        outcome = "accepted"

    levels_root = output_dir / "levels"
    actual_level_ids = (
        sorted(path.name for path in levels_root.iterdir() if path.is_dir())
        if levels_root.is_dir()
        else []
    )
    allowed_level_ids = set(checked_ids)
    if failure_path.is_file() and failure["level_id"] is not None:
        allowed_level_ids.add(failure["level_id"])
    if set(actual_level_ids) != allowed_level_ids:
        raise ManufacturedDevsimContractError(
            "run contains an unexpected or missing level directory"
        )

    result = {
        "$schema": "../../schemas/manufactured-run-validation.schema.json",
        "schema_version": "manufactured-run-validation/v0",
        "status": "verified",
        "outcome": outcome,
        "benchmark": benchmark_identity,
        "inventory_path": "SHA256SUMS",
        "inventory_sha256": sha256_bytes((output_dir / "SHA256SUMS").read_bytes()),
        "file_count": len(entries),
        "checked_level_ids": checked_ids,
        "accepted_report_present": accepted_report_present,
    }
    _schema_validate(result, RUN_VALIDATION_SCHEMA)
    return result


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    for name in ("prepare", "assembly-probe"):
        child = sub.add_parser(name)
        child.add_argument("--spec", type=Path, default=DEFAULT_SPEC)
        child.add_argument(
            "--level-id", choices=("coarse", "medium", "fine"), default="coarse"
        )
        child.add_argument("--output", type=Path)
    level = sub.add_parser("run-level")
    level.add_argument("--spec", type=Path, required=True)
    level.add_argument(
        "--level-id", choices=("coarse", "medium", "fine"), required=True
    )
    level.add_argument("--benchmark-sha256", required=True)
    level.add_argument("--output-dir", type=Path, required=True)
    run = sub.add_parser("run")
    run.add_argument("--spec", type=Path, default=DEFAULT_SPEC)
    run.add_argument("--output-dir", type=Path, required=True)
    run.add_argument("--admit-benchmark-sha256", required=True)
    validate_run = sub.add_parser(
        "validate-run", help="reopen a terminal accepted or rejected run bundle"
    )
    validate_run.add_argument("--spec", type=Path, default=DEFAULT_SPEC)
    validate_run.add_argument("--run-dir", type=Path, required=True)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    if args.command in ("prepare", "assembly-probe"):
        captured = io.StringIO()
        with contextlib.redirect_stdout(captured), contextlib.redirect_stderr(captured):
            result = assembly_probe(load_json(args.spec), args.level_id)
        if args.output:
            write_json(args.output, result)
        print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
        return 0
    if args.command == "validate-run":
        result = validate_run_bundle(args.spec, args.run_dir)
        print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
        return 0
    if args.command == "run-level":
        spec = load_json(args.spec)
        if sha256_json(spec) != args.benchmark_sha256:
            raise ManufacturedDevsimContractError("benchmark hash admission failed")
        canonical_command = [
            sys.executable,
            "-m",
            "physics_visualisations.manufactured_devsim_adapter",
            "run-level",
            "--spec",
            str(args.spec),
            "--level-id",
            args.level_id,
            "--benchmark-sha256",
            args.benchmark_sha256,
            "--output-dir",
            str(args.output_dir),
        ]
        result = solve_level(
            spec,
            args.level_id,
            args.output_dir,
            canonical_command=canonical_command,
        )
        print(
            json.dumps(
                {"status": result["status"], "level_id": args.level_id}, sort_keys=True
            )
        )
        return 0 if result["status"] == "converged" else 1
    return run_study(args.spec, args.output_dir, args.admit_benchmark_sha256)


if __name__ == "__main__":
    raise SystemExit(main())
