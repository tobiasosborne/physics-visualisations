"""Thin DEVSIM adapter for the frozen 1D p-n junction benchmark.

The numerical equations, Scharfetter-Gummel fluxes, SRH model, nonlinear
solver, and mesh generator are DEVSIM 2.10 integrations. The project owns only
the explicit benchmark-to-API mapping, SI boundary conversion, diagnostics,
and field-bundle serialization. See ``docs/DEPENDENCIES.md#devsim``.
"""

from __future__ import annotations

import contextlib
import io
from pathlib import Path
from typing import Any

from .io import sha256_json

CM_PER_M = 100.0
PER_CM3_PER_PER_M3 = 1e-6
PER_M3_PER_PER_CM3 = 1e6
A_PER_M2_PER_A_PER_CM2 = 1e4
V_PER_M_PER_V_PER_CM = 100.0


class SolverContractError(RuntimeError):
    """Raised when the installed DEVSIM cannot satisfy the frozen contract."""


def _jsonable(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(key): _jsonable(item) for key, item in value.items()}
    if isinstance(value, (tuple, list)):
        return [_jsonable(item) for item in value]
    if isinstance(value, (str, int, float, bool)) or value is None:
        return value
    return float(value)


def _field(
    name: str,
    symbol: str,
    association: str,
    unit: str,
    values: list[float],
    display_transform: str = "linear",
) -> dict[str, Any]:
    return {
        "name": name,
        "symbol": symbol,
        "association": association,
        "unit": unit,
        "basis_order": 1 if association == "node" else 0,
        "value_type": "float64",
        "values": values,
        "min": min(values),
        "max": max(values),
        "display_transform": display_transform,
    }


def _solve(devsim: Any, settings: dict[str, Any]) -> dict[str, Any]:
    info = devsim.solve(type="dc", info=True, **settings)
    if not info.get("converged", False):
        raise SolverContractError("DEVSIM returned a nonconverged solve")
    return _jsonable(info)


def _solver_summary(info: dict[str, Any]) -> dict[str, Any]:
    iterations = info["iterations"]
    final_device = iterations[-1]["devices"][0]
    return {
        "converged": bool(info["converged"]),
        "iteration_count": len(iterations),
        "final_absolute_error": float(final_device["absolute_error"]),
        "final_relative_error": float(final_device["relative_error"]),
        "number_of_equations": int(info["number_of_equations"]),
        "iteration_history": iterations,
    }


def run_devsim(
    benchmark: dict[str, Any],
    benchmark_sha256: str,
    log_path: Path,
) -> dict[str, Any]:
    """Run the approved two-state benchmark and return a pending field bundle."""
    captured = io.StringIO()
    try:
        with contextlib.redirect_stdout(captured), contextlib.redirect_stderr(captured):
            import devsim
            from devsim.python_packages import model_create, simple_physics

            solver_info = devsim.get_parameter(name="info")
            required_version = benchmark["solver"]["required_version"]
            if solver_info["version"] != required_version:
                installed_version = solver_info["version"]
                raise SolverContractError(
                    f"DEVSIM {required_version} required; found {installed_version}"
                )
            if not solver_info.get("extended_precision", False):
                raise SolverContractError("DEVSIM extended precision is required")

            for parameter in (
                "extended_solver",
                "extended_model",
                "extended_equation",
            ):
                devsim.set_parameter(name=parameter, value=True)

            device = "pn_junction_1d_v0"
            region = "silicon"
            mesh_name = "pn_junction_1d_v0_mesh"
            _create_mesh(devsim, benchmark, device, region, mesh_name)
            _set_material_and_doping(
                devsim,
                model_create,
                simple_physics,
                benchmark,
                device,
                region,
            )
            _create_equations(
                devsim,
                model_create,
                simple_physics,
                benchmark,
                device,
                region,
            )

            potential_info = _solve(devsim, benchmark["solver"]["potential_solve"])
            _enable_drift_diffusion(
                devsim, model_create, simple_physics, device, region
            )

            states = []
            for state_spec in benchmark["states"]:
                devsim.set_parameter(
                    device=device,
                    name="anode_bias",
                    value=state_spec["anode_bias_v"],
                )
                devsim.set_parameter(
                    device=device,
                    name="cathode_bias",
                    value=state_spec["cathode_bias_v"],
                )
                state_info = _solve(
                    devsim, benchmark["solver"]["drift_diffusion_solve"]
                )
                states.append(
                    _extract_state(
                        devsim,
                        benchmark,
                        device,
                        region,
                        state_spec,
                        state_info,
                    )
                )

            mesh = _extract_mesh(devsim, benchmark, device, region)
            bundle = _build_bundle(
                benchmark,
                benchmark_sha256,
                _jsonable(solver_info),
                _solver_summary(potential_info),
                mesh,
                states,
            )
    except Exception:
        log_path.parent.mkdir(parents=True, exist_ok=True)
        log_path.write_text(captured.getvalue(), encoding="utf-8")
        raise

    log_path.parent.mkdir(parents=True, exist_ok=True)
    log_path.write_text(captured.getvalue(), encoding="utf-8")
    return bundle


def _create_mesh(
    devsim: Any,
    benchmark: dict[str, Any],
    device: str,
    region: str,
    mesh_name: str,
) -> None:
    geometry = benchmark["geometry"]
    mesh = benchmark["mesh"]
    devsim.create_1d_mesh(mesh=mesh_name)
    lines = (
        (0.0, mesh["contact_spacing_m"], "anode"),
        (
            geometry["junction_position_m"],
            mesh["junction_spacing_m"],
            "junction",
        ),
        (geometry["length_m"], mesh["contact_spacing_m"], "cathode"),
    )
    for position_m, spacing_m, tag in lines:
        devsim.add_1d_mesh_line(
            mesh=mesh_name,
            pos=position_m * CM_PER_M,
            ps=spacing_m * CM_PER_M,
            tag=tag,
        )
    for contact in ("anode", "cathode"):
        devsim.add_1d_contact(
            mesh=mesh_name,
            name=contact,
            tag=contact,
            material="metal",
        )
    devsim.add_1d_region(
        mesh=mesh_name,
        material="Si",
        region=region,
        tag1="anode",
        tag2="cathode",
    )
    devsim.finalize_mesh(mesh=mesh_name)
    devsim.create_device(mesh=mesh_name, device=device)


def _set_material_and_doping(
    devsim: Any,
    model_create: Any,
    simple_physics: Any,
    benchmark: dict[str, Any],
    device: str,
    region: str,
) -> None:
    material = benchmark["material"]
    simple_physics.SetSiliconParameters(device, region, material["temperature_k"])
    parameters = {
        "Permittivity": material["relative_permittivity"]
        * material["vacuum_permittivity_f_per_m"]
        / CM_PER_M,
        "ElectronCharge": material["elementary_charge_c"],
        "n_i": material["intrinsic_carrier_density_per_m3"] * PER_CM3_PER_PER_M3,
        "T": material["temperature_k"],
        "kT": material["boltzmann_constant_j_per_k"] * material["temperature_k"],
        "V_t": material["boltzmann_constant_j_per_k"]
        * material["temperature_k"]
        / material["elementary_charge_c"],
        "mu_n": material["electron_mobility_m2_per_v_s"] * 1e4,
        "mu_p": material["hole_mobility_m2_per_v_s"] * 1e4,
        "n1": material["intrinsic_carrier_density_per_m3"] * PER_CM3_PER_PER_M3,
        "p1": material["intrinsic_carrier_density_per_m3"] * PER_CM3_PER_PER_M3,
        "taun": material["electron_lifetime_s"],
        "taup": material["hole_lifetime_s"],
    }
    for name, value in parameters.items():
        devsim.set_parameter(device=device, region=region, name=name, value=value)

    junction_cm = benchmark["geometry"]["junction_position_m"] * CM_PER_M
    acceptors = benchmark["doping"]["acceptor_density_per_m3"] * PER_CM3_PER_PER_M3
    donors = benchmark["doping"]["donor_density_per_m3"] * PER_CM3_PER_PER_M3
    model_create.CreateNodeModel(
        device,
        region,
        "Acceptors",
        f"{acceptors:.17e}*step({junction_cm:.17e}-x)",
    )
    model_create.CreateNodeModel(
        device,
        region,
        "Donors",
        f"{donors:.17e}*step(x-{junction_cm:.17e})",
    )
    model_create.CreateNodeModel(device, region, "NetDoping", "Donors-Acceptors")


def _create_equations(
    devsim: Any,
    model_create: Any,
    simple_physics: Any,
    benchmark: dict[str, Any],
    device: str,
    region: str,
) -> None:
    model_create.CreateSolution(device, region, "Potential")
    simple_physics.CreateSiliconPotentialOnly(device, region)
    initial_state = benchmark["states"][0]
    for contact in ("anode", "cathode"):
        devsim.set_parameter(
            device=device,
            name=simple_physics.GetContactBiasName(contact),
            value=initial_state[f"{contact}_bias_v"],
        )
        simple_physics.CreateSiliconPotentialOnlyContact(device, region, contact)


def _enable_drift_diffusion(
    devsim: Any,
    model_create: Any,
    simple_physics: Any,
    device: str,
    region: str,
) -> None:
    model_create.CreateSolution(device, region, "Electrons")
    model_create.CreateSolution(device, region, "Holes")
    devsim.set_node_values(
        device=device,
        region=region,
        name="Electrons",
        init_from="IntrinsicElectrons",
    )
    devsim.set_node_values(
        device=device,
        region=region,
        name="Holes",
        init_from="IntrinsicHoles",
    )
    simple_physics.CreateSiliconDriftDiffusion(device, region)
    for contact in ("anode", "cathode"):
        simple_physics.CreateSiliconDriftDiffusionAtContact(device, region, contact)


def _values(devsim: Any, device: str, region: str, name: str) -> list[float]:
    return [
        float(value)
        for value in devsim.get_node_model_values(
            device=device, region=region, name=name
        )
    ]


def _edge_values(devsim: Any, device: str, region: str, name: str) -> list[float]:
    return [
        float(value)
        for value in devsim.get_edge_model_values(
            device=device, region=region, name=name
        )
    ]


def _extract_mesh(
    devsim: Any,
    benchmark: dict[str, Any],
    device: str,
    region: str,
) -> dict[str, Any]:
    x_m = [value / CM_PER_M for value in _values(devsim, device, region, "x")]
    elements = [
        [int(index) for index in element]
        for element in devsim.get_element_node_list(device=device, region=region)
    ]
    if len(elements) != len(x_m) - 1:
        raise SolverContractError("1D mesh is not a connected line")
    for index, (node_0, node_1) in enumerate(elements):
        if node_0 != index or node_1 != index + 1 or x_m[node_0] >= x_m[node_1]:
            raise SolverContractError(
                "DEVSIM edge ordering does not match the declared +x convention"
            )
    return {
        "dimension": 1,
        "coordinate_unit": "m",
        "nodes": [[x, 0.0, 0.0] for x in x_m],
        "elements": elements,
        "region": {"name": region, "material": benchmark["material"]["name"]},
        "contacts": {
            "anode": {"node": 0, "position": "x-min"},
            "cathode": {"node": len(x_m) - 1, "position": "x-max"},
        },
    }


def _extract_state(
    devsim: Any,
    benchmark: dict[str, Any],
    device: str,
    region: str,
    state_spec: dict[str, Any],
    solve_info: dict[str, Any],
) -> dict[str, Any]:
    q = benchmark["material"]["elementary_charge_c"]
    n = [v * PER_M3_PER_PER_CM3 for v in _values(devsim, device, region, "Electrons")]
    p = [v * PER_M3_PER_PER_CM3 for v in _values(devsim, device, region, "Holes")]
    net_doping = [
        v * PER_M3_PER_PER_CM3 for v in _values(devsim, device, region, "NetDoping")
    ]
    potential = _values(devsim, device, region, "Potential")
    electric_field = [
        v * V_PER_M_PER_V_PER_CM
        for v in _edge_values(devsim, device, region, "ElectricField")
    ]
    electron_current = [
        v * A_PER_M2_PER_A_PER_CM2
        for v in _edge_values(devsim, device, region, "ElectronCurrent")
    ]
    hole_current = [
        v * A_PER_M2_PER_A_PER_CM2
        for v in _edge_values(devsim, device, region, "HoleCurrent")
    ]
    total_current = [a + b for a, b in zip(electron_current, hole_current, strict=True)]
    charge_density = [
        q * (hole - electron + doping)
        for electron, hole, doping in zip(n, p, net_doping, strict=True)
    ]
    srh = [v * PER_M3_PER_PER_CM3 for v in _values(devsim, device, region, "USRH")]

    terminals = {}
    for contact, outward_normal_sign in (("anode", -1), ("cathode", 1)):
        jn = (
            float(
                devsim.get_contact_current(
                    device=device,
                    contact=contact,
                    equation="ElectronContinuityEquation",
                )
            )
            * A_PER_M2_PER_A_PER_CM2
        )
        jp = (
            float(
                devsim.get_contact_current(
                    device=device,
                    contact=contact,
                    equation="HoleContinuityEquation",
                )
            )
            * A_PER_M2_PER_A_PER_CM2
        )
        terminals[contact] = {
            "electron_current_density_a_per_m2": jn,
            "hole_current_density_a_per_m2": jp,
            "total_current_density_a_per_m2": jn + jp,
            "outward_normal_sign": outward_normal_sign,
        }

    return {
        "id": state_spec["id"],
        "bias": {
            "anode_v": state_spec["anode_bias_v"],
            "cathode_v": state_spec["cathode_bias_v"],
            "anode_minus_cathode_v": state_spec["anode_bias_v"]
            - state_spec["cathode_bias_v"],
        },
        "solver": _solver_summary(solve_info),
        "fields": {
            "electron_density": _field(
                "electron density", "n", "node", "m^-3", n, "log10"
            ),
            "hole_density": _field("hole density", "p", "node", "m^-3", p, "log10"),
            "net_doping": _field(
                "net doping", "N_D-N_A", "node", "m^-3", net_doping, "signed-log10"
            ),
            "charge_density": _field(
                "space charge density",
                "rho",
                "node",
                "C/m^3",
                charge_density,
                "signed-log10",
            ),
            "potential": _field(
                "electrostatic potential", "psi", "node", "V", potential
            ),
            "electric_field": _field(
                "electric field x component",
                "E_x",
                "edge",
                "V/m",
                electric_field,
                "signed-log10",
            ),
            "electron_current_density": _field(
                "conventional electron current density x component",
                "J_nx",
                "edge",
                "A/m^2",
                electron_current,
                "signed-log10",
            ),
            "hole_current_density": _field(
                "conventional hole current density x component",
                "J_px",
                "edge",
                "A/m^2",
                hole_current,
                "signed-log10",
            ),
            "total_current_density": _field(
                "total conventional current density x component",
                "J_x",
                "edge",
                "A/m^2",
                total_current,
                "signed-log10",
            ),
            "srh_recombination_rate": _field(
                "Shockley-Read-Hall recombination rate",
                "U_SRH",
                "node",
                "m^-3*s^-1",
                srh,
                "signed-log10",
            ),
        },
        "terminals": terminals,
    }


def _build_bundle(
    benchmark: dict[str, Any],
    benchmark_sha256: str,
    solver_info: dict[str, Any],
    potential_solve: dict[str, Any],
    mesh: dict[str, Any],
    states: list[dict[str, Any]],
) -> dict[str, Any]:
    material = benchmark["material"]
    return {
        "$schema": "../../schemas/field-bundle.schema.json",
        "schema_version": "field-bundle/v0",
        "benchmark": {
            "id": benchmark["id"],
            "schema_version": benchmark["schema_version"],
            "sha256": benchmark_sha256,
        },
        "provenance": {
            "producer": "physics-visualisations",
            "canonical_command": "make generate",
            "solver": {
                "name": "DEVSIM",
                "version": solver_info["version"],
                "license": solver_info["license"],
                "website": solver_info["website"],
                "direct_solver": solver_info["direct_solver"],
                "math_libraries": solver_info["math_libraries"],
                "numeric_precision": "extended",
                "export_value_type": "float64",
                "potential_solve": potential_solve,
            },
        },
        "model": {
            "temperature_k": material["temperature_k"],
            "statistics": benchmark["physics"]["statistics"],
            "transport": benchmark["physics"]["transport"],
            "recombination": benchmark["physics"]["recombination"],
            "material": material,
            "doping": benchmark["doping"],
            "contacts": benchmark["contacts"],
            "validity_envelope": benchmark["validity_envelope"],
        },
        "mesh": mesh,
        "states": states,
        "validation": {
            "status": "pending",
            "report_sha256": None,
            "gates": [],
            "warnings": [],
        },
        "display": {
            "geometry": "symmetry-extrusion",
            "label": "symmetry extrusion",
            "default_state": "equilibrium",
            "default_field": "electron_density",
            "extrusion_size_m": [
                benchmark["geometry"]["symmetry_extrusion"]["width_m"],
                benchmark["geometry"]["symmetry_extrusion"]["height_m"],
            ],
        },
        "hashes": {
            "mesh_sha256": sha256_json(mesh),
            "state_data_sha256": sha256_json(states),
        },
    }
