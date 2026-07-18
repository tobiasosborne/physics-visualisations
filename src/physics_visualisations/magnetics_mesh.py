"""Deterministic conforming Gmsh mesh for the MFEM annular-current benchmark."""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

from .io import sha256_bytes, write_json

GMSH_VERSION = "4.15.2"


def _points_on_boundaries(gmsh: Any, surfaces: set[int]) -> set[int]:
    curves = {
        abs(tag)
        for dimension, tag in gmsh.model.getBoundary(
            [(2, tag) for tag in sorted(surfaces)],
            combined=True,
            oriented=False,
            recursive=False,
        )
        if dimension == 1
    }
    return {
        abs(tag)
        for dimension, tag in gmsh.model.getBoundary(
            [(1, tag) for tag in sorted(curves)],
            combined=True,
            oriented=False,
            recursive=False,
        )
        if dimension == 0
    }


def generate_annular_loop_mesh(
    *,
    output_path: Path,
    air_radius_m: float,
    inner_radius_m: float,
    outer_radius_m: float,
    axial_min_m: float,
    axial_max_m: float,
    source_mesh_size_m: float,
    air_mesh_size_m: float,
    mesh_size_policy: str = "boundary-points",
) -> dict[str, Any]:
    """Generate one tetrahedral air/source mesh with a conforming interface."""
    import gmsh

    if gmsh.__version__ != GMSH_VERSION:
        raise RuntimeError(f"Gmsh {GMSH_VERSION} required; found {gmsh.__version__}")
    if not 0.0 < source_mesh_size_m <= air_mesh_size_m:
        raise ValueError(
            "source mesh size must be positive and no larger than air size"
        )
    if mesh_size_policy not in {
        "boundary-points",
        "source-volume-constant-background",
    }:
        raise ValueError("unsupported annular-loop mesh-size policy")

    output_path.parent.mkdir(parents=True, exist_ok=True)
    gmsh.initialize(["physics-vis-mfem-annular-loop"], readConfigFiles=False)
    messages: list[str] = []
    try:
        gmsh.logger.start()
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("General.NumThreads", 1)
        gmsh.option.setNumber("Mesh.MaxNumThreads1D", 1)
        gmsh.option.setNumber("Mesh.MaxNumThreads2D", 1)
        gmsh.option.setNumber("Mesh.MaxNumThreads3D", 1)
        gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
        gmsh.option.setNumber("Mesh.Binary", 0)
        gmsh.option.setNumber("Mesh.SaveAll", 0)
        gmsh.option.setNumber("Mesh.ElementOrder", 1)
        # Gmsh's Delaunay kernel needs a deterministic infinitesimal perturbation
        # at the periodic cylindrical/spherical seams to avoid duplicate points.
        gmsh.option.setNumber("Mesh.RandomFactor", 1e-12)
        gmsh.option.setNumber("Mesh.RandomSeed", 1)
        gmsh.option.setNumber("Mesh.Algorithm3D", 1)
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
        volumetric_size = mesh_size_policy == "source-volume-constant-background"
        gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0 if volumetric_size else 1)
        gmsh.option.setNumber(
            "Mesh.MeshSizeExtendFromBoundary", 0 if volumetric_size else 1
        )
        gmsh.option.setNumber("Mesh.MeshSizeMin", source_mesh_size_m)
        gmsh.option.setNumber("Mesh.MeshSizeMax", air_mesh_size_m)

        gmsh.model.add("mfem-annular-loop")
        sphere = gmsh.model.occ.addSphere(0.0, 0.0, 0.0, air_radius_m)
        source_outer = gmsh.model.occ.addCylinder(
            0.0,
            0.0,
            axial_min_m,
            0.0,
            0.0,
            axial_max_m - axial_min_m,
            outer_radius_m,
        )
        source_inner = gmsh.model.occ.addCylinder(
            0.0,
            0.0,
            axial_min_m,
            0.0,
            0.0,
            axial_max_m - axial_min_m,
            inner_radius_m,
        )
        cut_source, _ = gmsh.model.occ.cut([(3, source_outer)], [(3, source_inner)])
        source_volumes = [tag for dimension, tag in cut_source if dimension == 3]
        if len(source_volumes) != 1:
            raise RuntimeError("OCC cut did not create exactly one source volume")
        gmsh.model.occ.fragment([(3, sphere)], [(3, source_volumes[0])])
        gmsh.model.occ.removeAllDuplicates()
        gmsh.model.occ.synchronize()

        volumes = [tag for _, tag in gmsh.model.getEntities(3)]
        if len(volumes) != 2:
            raise RuntimeError(f"expected two conforming volumes, found {len(volumes)}")
        expected_source_volume = (
            math.pi
            * (outer_radius_m**2 - inner_radius_m**2)
            * (axial_max_m - axial_min_m)
        )
        volume_masses = {tag: gmsh.model.occ.getMass(3, tag) for tag in volumes}
        source_volume = min(
            volumes, key=lambda tag: abs(volume_masses[tag] - expected_source_volume)
        )
        air_volume = next(tag for tag in volumes if tag != source_volume)
        source_volume_relative_error = (
            abs(volume_masses[source_volume] - expected_source_volume)
            / expected_source_volume
        )
        if source_volume_relative_error > 1e-12:
            raise RuntimeError(
                "fragmented source volume does not match the analytic torus"
            )

        def boundary_surfaces(volume: int) -> set[int]:
            return {
                abs(tag)
                for dimension, tag in gmsh.model.getBoundary(
                    [(3, volume)], combined=False, oriented=False, recursive=False
                )
                if dimension == 2
            }

        source_surfaces = boundary_surfaces(source_volume)
        air_surfaces = boundary_surfaces(air_volume)
        interface_surfaces = source_surfaces & air_surfaces
        outer_surfaces = air_surfaces - interface_surfaces
        if not interface_surfaces or len(outer_surfaces) != 1:
            raise RuntimeError(
                "could not identify the source interface and outer sphere"
            )

        gmsh.model.addPhysicalGroup(3, [air_volume], tag=1, name="Air")
        gmsh.model.addPhysicalGroup(3, [source_volume], tag=2, name="Source")
        gmsh.model.addPhysicalGroup(2, sorted(outer_surfaces), tag=1, name="Outer")

        if volumetric_size:
            size_field = gmsh.model.mesh.field.add("Constant")
            gmsh.model.mesh.field.setNumbers(size_field, "VolumesList", [source_volume])
            gmsh.model.mesh.field.setNumber(size_field, "VIn", source_mesh_size_m)
            gmsh.model.mesh.field.setNumber(size_field, "VOut", air_mesh_size_m)
            gmsh.model.mesh.field.setNumber(size_field, "IncludeBoundary", 1)
            gmsh.model.mesh.field.setAsBackgroundMesh(size_field)
        else:
            all_points = [tag for _, tag in gmsh.model.getEntities(0)]
            gmsh.model.mesh.setSize([(0, tag) for tag in all_points], air_mesh_size_m)
            source_points = _points_on_boundaries(gmsh, source_surfaces)
            gmsh.model.mesh.setSize(
                [(0, tag) for tag in sorted(source_points)], source_mesh_size_m
            )

        gmsh.model.mesh.generate(3)
        gmsh.write(str(output_path))
        messages = list(gmsh.logger.get())

        element_types, element_tags, _ = gmsh.model.mesh.getElements(3)
        element_counts = {
            gmsh.model.mesh.getElementProperties(element_type)[0]: len(tags)
            for element_type, tags in zip(element_types, element_tags, strict=True)
        }
        node_tags, node_coordinates, _ = gmsh.model.mesh.getNodes()
        node_count = len(node_coordinates) // 3
        coordinates_by_tag = {
            int(tag): tuple(
                float(node_coordinates[3 * index + axis]) for axis in range(3)
            )
            for index, tag in enumerate(node_tags)
        }
        source_element_types, source_element_tags, source_element_nodes = (
            gmsh.model.mesh.getElements(3, source_volume)
        )
        source_element_count = sum(len(tags) for tags in source_element_tags)
        source_edge_lengths: list[float] = []
        for element_type, tags, nodes in zip(
            source_element_types,
            source_element_tags,
            source_element_nodes,
            strict=True,
        ):
            properties = gmsh.model.mesh.getElementProperties(element_type)
            if properties[0] != "Tetrahedron 4" or properties[3] != 4:
                raise RuntimeError("source mesh must contain first-order tetrahedra")
            for element_index in range(len(tags)):
                element_nodes = [
                    int(nodes[4 * element_index + local_node])
                    for local_node in range(4)
                ]
                for first, second in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)):
                    first_point = coordinates_by_tag[element_nodes[first]]
                    second_point = coordinates_by_tag[element_nodes[second]]
                    source_edge_lengths.append(
                        math.sqrt(
                            sum(
                                (first_point[axis] - second_point[axis]) ** 2
                                for axis in range(3)
                            )
                        )
                    )
        source_edge_lengths.sort()
        edge_count = len(source_edge_lengths)
        if edge_count == 0:
            raise RuntimeError("source volume contains no tetrahedron edges")
        edge_statistics = {
            "minimum_m": source_edge_lengths[0],
            "median_m": (
                source_edge_lengths[edge_count // 2]
                if edge_count % 2
                else 0.5
                * (
                    source_edge_lengths[edge_count // 2 - 1]
                    + source_edge_lengths[edge_count // 2]
                )
            ),
            "p95_m": source_edge_lengths[math.ceil(0.95 * edge_count) - 1],
            "maximum_m": source_edge_lengths[-1],
        }
        audit = {
            "schema_version": "magnetics-mesh-audit/v0",
            "generator": {
                "name": "Gmsh",
                "version": gmsh.__version__,
                "license": "GPL-2.0-or-later with Gmsh linking exception",
                "threads": 1,
                "algorithm_3d": 1,
                "random_factor": 1e-12,
                "random_seed": 1,
                "msh_format": "2.2 ASCII",
                "element_order": 1,
            },
            "geometry": {
                "air_radius_m": air_radius_m,
                "inner_radius_m": inner_radius_m,
                "outer_radius_m": outer_radius_m,
                "axial_min_m": axial_min_m,
                "axial_max_m": axial_max_m,
                "analytic_source_volume_m3": expected_source_volume,
                "occ_source_volume_m3": volume_masses[source_volume],
                "source_volume_relative_error": source_volume_relative_error,
            },
            "mesh_policy": {
                "mesh_size_policy": mesh_size_policy,
                "source_mesh_size_m": source_mesh_size_m,
                "air_mesh_size_m": air_mesh_size_m,
            },
            "topology": {
                "volume_count": len(volumes),
                "source_interface_surface_count": len(interface_surfaces),
                "outer_boundary_surface_count": len(outer_surfaces),
                "physical_volume_attributes": {"Air": 1, "Source": 2},
                "physical_boundary_attributes": {"Outer": 1},
            },
            "counts": {
                "nodes": node_count,
                "volume_elements": element_counts,
                "source_tetrahedra": source_element_count,
            },
            "source_edge_length_statistics": edge_statistics,
        }
    finally:
        if gmsh.isInitialized():
            try:
                gmsh.logger.stop()
            finally:
                gmsh.finalize()

    audit["mesh_sha256"] = sha256_bytes(output_path.read_bytes())
    write_json(output_path.with_suffix(".audit.json"), audit)
    output_path.with_suffix(".log").write_text(
        "\n".join(messages) + ("\n" if messages else ""), encoding="utf-8"
    )
    return audit
