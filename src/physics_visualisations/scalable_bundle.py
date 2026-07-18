"""Binary, content-addressed delivery primitives for direct 3D fields.

The module defines storage and presentation post-processing only.  It does not
discretise or solve a PDE.  Analysis arrays remain little-endian float64 (or
explicit integer topology); float32 data is always a derived render artifact
with a measured reconstruction error.
"""

from __future__ import annotations

import array
import hashlib
import math
import operator
import sys
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from functools import reduce
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator

from .io import load_json, sha256_bytes, write_json

ROOT = Path(__file__).resolve().parents[2]
INDEX_SCHEMA_PATH = ROOT / "schemas" / "field-bundle-index.schema.json"

DTYPES: dict[str, tuple[str, int]] = {
    "float64-le": ("d", 8),
    "float32-le": ("f", 4),
    "uint32-le": ("I", 4),
}

FIELD_CONTRACT: dict[str, tuple[str, str, int, tuple[str, ...]]] = {
    "electron_density": ("node", "m^-3", 1, ("value",)),
    "hole_density": ("node", "m^-3", 1, ("value",)),
    "net_doping": ("node", "m^-3", 1, ("value",)),
    "charge_density": ("node", "C/m^3", 1, ("value",)),
    "potential": ("node", "V", 1, ("value",)),
    "srh_recombination_rate": ("node", "m^-3*s^-1", 1, ("value",)),
    "electric_field_edge_projection": ("edge", "V/m", 0, ("tangent",)),
    "electron_current_density_edge_projection": (
        "edge",
        "A/m^2",
        0,
        ("tangent",),
    ),
    "hole_current_density_edge_projection": (
        "edge",
        "A/m^2",
        0,
        ("tangent",),
    ),
    "total_current_density_edge_projection": (
        "edge",
        "A/m^2",
        0,
        ("tangent",),
    ),
    "electric_field": ("element-edge", "V/m", 0, ("x", "y", "z")),
    "electron_current_density": (
        "element-edge",
        "A/m^2",
        0,
        ("x", "y", "z"),
    ),
    "hole_current_density": (
        "element-edge",
        "A/m^2",
        0,
        ("x", "y", "z"),
    ),
    "total_current_density": (
        "element-edge",
        "A/m^2",
        0,
        ("x", "y", "z"),
    ),
}


class ScalableBundleContractError(RuntimeError):
    """A chunk, field, or rendering artifact violates its declared contract."""


def _product(shape: Sequence[int]) -> int:
    if not shape or any(value <= 0 for value in shape):
        raise ScalableBundleContractError("array shape dimensions must be positive")
    return reduce(operator.mul, shape, 1)


def _array_bytes(typecode: str, values: Iterable[float | int]) -> bytes:
    if isinstance(values, array.array) and values.typecode == typecode:
        if sys.byteorder == "little":
            return values.tobytes()
        result = array.array(typecode, values)
        result.byteswap()
        return result.tobytes()
    result = array.array(typecode, values)
    if sys.byteorder != "little":
        result.byteswap()
    return result.tobytes()


class BinaryChunkBuilder:
    """Build one deterministic binary chunk and return range-addressable arrays."""

    def __init__(self) -> None:
        self._payload = bytearray()
        self._arrays: dict[str, dict[str, Any]] = {}

    def add(
        self,
        name: str,
        dtype: str,
        shape: Sequence[int],
        values: Iterable[float | int],
    ) -> dict[str, Any]:
        if name in self._arrays:
            raise ScalableBundleContractError(f"duplicate chunk array {name}")
        try:
            typecode, item_size = DTYPES[dtype]
        except KeyError as error:
            raise ScalableBundleContractError(f"unsupported dtype {dtype}") from error
        materialized = list(values)
        expected = _product(shape)
        if len(materialized) != expected:
            raise ScalableBundleContractError(
                f"array {name} has {len(materialized)} values; expected {expected}"
            )
        if dtype.startswith("float") and any(
            not math.isfinite(float(value)) for value in materialized
        ):
            raise ScalableBundleContractError(f"array {name} contains non-finite data")
        if dtype == "uint32-le" and any(
            int(value) != value or not 0 <= int(value) <= 0xFFFFFFFF
            for value in materialized
        ):
            raise ScalableBundleContractError(f"array {name} is not valid uint32")

        padding = (-len(self._payload)) % item_size
        self._payload.extend(b"\0" * padding)
        offset = len(self._payload)
        encoded = _array_bytes(typecode, materialized)
        self._payload.extend(encoded)
        descriptor = {
            "chunk_path": "",
            "byte_offset": offset,
            "byte_length": len(encoded),
            "dtype": dtype,
            "shape": list(shape),
            "order": "C",
        }
        self._arrays[name] = descriptor
        return descriptor

    def write(self, root: Path, relative_path: str) -> dict[str, Any]:
        path = _safe_chunk_path(root, relative_path)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(self._payload)
        for descriptor in self._arrays.values():
            descriptor["chunk_path"] = relative_path
        return {
            "path": relative_path,
            "sha256": sha256_bytes(bytes(self._payload)),
            "byte_length": len(self._payload),
            "media_type": "application/octet-stream",
        }


class StreamingBinaryChunkBuilder:
    """File-backed chunk builder for solver-sized state arrays."""

    def __init__(self, root: Path, relative_path: str) -> None:
        self._relative_path = relative_path
        self._path = _safe_chunk_path(root, relative_path)
        self._path.parent.mkdir(parents=True, exist_ok=True)
        self._stream = self._path.open("wb")
        self._byte_length = 0
        self._digest = hashlib.sha256()
        self._names: set[str] = set()
        self._closed = False

    def _write(self, payload: bytes) -> None:
        self._stream.write(payload)
        self._digest.update(payload)
        self._byte_length += len(payload)

    def add(
        self,
        name: str,
        dtype: str,
        shape: Sequence[int],
        values: Iterable[float | int],
    ) -> dict[str, Any]:
        if self._closed:
            raise ScalableBundleContractError("cannot add to a finalized chunk")
        if name in self._names:
            raise ScalableBundleContractError(f"duplicate chunk array {name}")
        self._names.add(name)
        try:
            typecode, item_size = DTYPES[dtype]
        except KeyError as error:
            raise ScalableBundleContractError(f"unsupported dtype {dtype}") from error
        materialized = (
            values
            if isinstance(values, Sequence) or hasattr(values, "__len__")
            else list(values)
        )
        expected = _product(shape)
        if len(materialized) != expected:
            raise ScalableBundleContractError(
                f"array {name} has {len(materialized)} values; expected {expected}"
            )
        if dtype.startswith("float") and any(
            not math.isfinite(float(value)) for value in materialized
        ):
            raise ScalableBundleContractError(f"array {name} contains non-finite data")
        if dtype == "uint32-le" and any(
            int(value) != value or not 0 <= int(value) <= 0xFFFFFFFF
            for value in materialized
        ):
            raise ScalableBundleContractError(f"array {name} is not valid uint32")
        padding = (-self._byte_length) % item_size
        self._write(b"\0" * padding)
        offset = self._byte_length
        encoded = _array_bytes(typecode, materialized)
        self._write(encoded)
        return {
            "chunk_path": self._relative_path,
            "byte_offset": offset,
            "byte_length": len(encoded),
            "dtype": dtype,
            "shape": list(shape),
            "order": "C",
        }

    def finalize(self) -> dict[str, Any]:
        if self._closed:
            raise ScalableBundleContractError("chunk was already finalized")
        self._stream.close()
        self._closed = True
        if self._byte_length == 0:
            raise ScalableBundleContractError("cannot finalize an empty chunk")
        return {
            "path": self._relative_path,
            "sha256": self._digest.hexdigest(),
            "byte_length": self._byte_length,
            "media_type": "application/octet-stream",
        }

    def __enter__(self) -> StreamingBinaryChunkBuilder:
        return self

    def __exit__(self, exc_type: Any, exc: Any, traceback: Any) -> None:
        if not self._closed:
            self._stream.close()
        if exc_type is not None:
            self._path.unlink(missing_ok=True)


def _safe_chunk_path(root: Path, relative_path: str) -> Path:
    candidate = (root / relative_path).resolve()
    root = root.resolve()
    if Path(relative_path).is_absolute() or not candidate.is_relative_to(root):
        raise ScalableBundleContractError(
            f"chunk path must remain below the bundle root: {relative_path}"
        )
    return candidate


def read_array(bundle_root: Path, descriptor: dict[str, Any]) -> list[float | int]:
    """Read one declared range; primarily for validation and exact probes."""
    try:
        typecode, item_size = DTYPES[descriptor["dtype"]]
    except KeyError as error:
        raise ScalableBundleContractError(
            "array descriptor has unknown dtype"
        ) from error
    expected = _product(descriptor["shape"]) * item_size
    if descriptor["byte_length"] != expected:
        raise ScalableBundleContractError(
            "array byte length does not match shape/dtype"
        )
    path = _safe_chunk_path(bundle_root, descriptor["chunk_path"])
    with path.open("rb") as stream:
        stream.seek(descriptor["byte_offset"])
        payload = stream.read(descriptor["byte_length"])
    if len(payload) != expected:
        raise ScalableBundleContractError("array range lies outside its chunk")
    result = array.array(typecode)
    result.frombytes(payload)
    if sys.byteorder != "little":
        result.byteswap()
    return list(result)


@dataclass(frozen=True)
class Float32Encoding:
    payload: bytes
    maximum_abs_error: float
    maximum_floor_relative_error: float


def encode_float32(values: Sequence[float], relative_floor: float) -> Float32Encoding:
    """Convert finite values once and measure reconstruction in source units."""
    if relative_floor <= 0.0:
        raise ScalableBundleContractError("float32 relative floor must be positive")
    if not values or any(not math.isfinite(value) for value in values):
        raise ScalableBundleContractError("float32 source values are empty/non-finite")
    encoded = array.array("f", values)
    reconstructed = [float(value) for value in encoded]
    absolute = max(
        abs(original - converted)
        for original, converted in zip(values, reconstructed, strict=True)
    )
    relative = max(
        abs(original - converted) / max(abs(original), relative_floor)
        for original, converted in zip(values, reconstructed, strict=True)
    )
    if sys.byteorder != "little":
        encoded.byteswap()
    return Float32Encoding(encoded.tobytes(), absolute, relative)


def encode_coordinates_float32(
    nodes: Sequence[Sequence[float]],
) -> tuple[list[float], list[float], list[float], float]:
    """Centre/scale 3D coordinates and report physical reconstruction error."""
    if not nodes or any(len(node) != 3 for node in nodes):
        raise ScalableBundleContractError("coordinate encoding requires 3D nodes")
    if any(not math.isfinite(value) for node in nodes for value in node):
        raise ScalableBundleContractError("coordinates contain non-finite data")
    bounds = [
        (
            min(node[axis] for node in nodes),
            max(node[axis] for node in nodes),
        )
        for axis in range(3)
    ]
    origin = [0.5 * (lower + upper) for lower, upper in bounds]
    scale = [max(0.5 * (upper - lower), 1e-300) for lower, upper in bounds]
    normalized = [
        (node[axis] - origin[axis]) / scale[axis] for node in nodes for axis in range(3)
    ]
    encoded = array.array("f", normalized)
    error = 0.0
    for index, converted in enumerate(encoded):
        node_index, axis = divmod(index, 3)
        reconstructed = origin[axis] + float(converted) * scale[axis]
        error = max(error, abs(nodes[node_index][axis] - reconstructed))
    return origin, scale, [float(value) for value in encoded], error


def exterior_surface(
    nodes: Sequence[Sequence[float]],
    tetrahedra: Sequence[Sequence[int]],
    boundary_ids: dict[tuple[int, int, int], int] | None = None,
) -> tuple[list[list[int]], list[int], list[int]]:
    """Extract oriented exterior faces while retaining owner and boundary id."""
    faces: dict[tuple[int, int, int], list[tuple[list[int], int, int]]] = {}
    for owner, tetrahedron in enumerate(tetrahedra):
        if len(tetrahedron) != 4 or len(set(tetrahedron)) != 4:
            raise ScalableBundleContractError("tetrahedron connectivity is malformed")
        for opposite in range(4):
            face = [tetrahedron[index] for index in range(4) if index != opposite]
            key = tuple(sorted(face))
            faces.setdefault(key, []).append((face, owner, tetrahedron[opposite]))
    if any(len(owners) > 2 for owners in faces.values()):
        raise ScalableBundleContractError("tetrahedral mesh has a non-manifold face")

    triangles: list[list[int]] = []
    owners: list[int] = []
    ids: list[int] = []
    for key in sorted(faces):
        members = faces[key]
        if len(members) == 2:
            continue
        face, owner, opposite = members[0]
        first, second, third = (nodes[index] for index in face)
        ab = [second[index] - first[index] for index in range(3)]
        ac = [third[index] - first[index] for index in range(3)]
        normal = [
            ab[1] * ac[2] - ab[2] * ac[1],
            ab[2] * ac[0] - ab[0] * ac[2],
            ab[0] * ac[1] - ab[1] * ac[0],
        ]
        toward_opposite = [nodes[opposite][i] - first[i] for i in range(3)]
        if sum(a * b for a, b in zip(normal, toward_opposite, strict=True)) > 0.0:
            face[1], face[2] = face[2], face[1]
        if boundary_ids is not None and key not in boundary_ids:
            raise ScalableBundleContractError(
                "an exterior tetrahedron face lacks a boundary identity"
            )
        triangles.append(face)
        owners.append(owner)
        ids.append(0 if boundary_ids is None else boundary_ids[key])
    if not triangles:
        raise ScalableBundleContractError("tetrahedral mesh has no exterior surface")
    return triangles, ids, owners


def conformal_cut_plane(
    nodes: Sequence[Sequence[float]],
    tetrahedra: Sequence[Sequence[int]],
    axis: int,
    position: float,
    tolerance: float,
) -> tuple[list[int], list[list[int]]]:
    """Select unique tetrahedron faces lying on a frozen conformal plane.

    This deliberately does not invent a general unstructured resampler.  The
    initial 3D symmetry meshes contain the centre plane as first-order mesh
    faces, so node fields can be sampled without interpolation or reassociation.
    """
    if axis not in (0, 1, 2) or tolerance <= 0.0:
        raise ScalableBundleContractError("cut plane axis/tolerance is invalid")
    faces: set[tuple[int, int, int]] = set()
    for tetrahedron in tetrahedra:
        for opposite in range(4):
            face = tuple(tetrahedron[index] for index in range(4) if index != opposite)
            if all(abs(nodes[index][axis] - position) <= tolerance for index in face):
                faces.add(tuple(sorted(face)))
    if not faces:
        raise ScalableBundleContractError(
            "requested cut is not a conformal tetrahedron-face plane"
        )
    global_nodes = sorted({index for face in faces for index in face})
    local = {global_index: index for index, global_index in enumerate(global_nodes)}
    triangles = [[local[index] for index in face] for face in sorted(faces)]
    return global_nodes, triangles


def compact_surface(
    triangles: Sequence[Sequence[int]],
) -> tuple[list[int], list[list[int]]]:
    global_nodes = sorted({index for triangle in triangles for index in triangle})
    local = {global_index: index for index, global_index in enumerate(global_nodes)}
    return global_nodes, [
        [local[index] for index in triangle] for triangle in triangles
    ]


def validate_field_contract(index: dict[str, Any]) -> None:
    counts = index["mesh"]["counts"]
    expected_shapes = {
        "node": [counts["nodes"]],
        "edge": [counts["edges"]],
        "element-edge": [counts["element_edges"], 3],
    }
    for state in index["states"]:
        fields = state["fields"]
        if set(fields) != set(FIELD_CONTRACT):
            missing = sorted(set(FIELD_CONTRACT) - set(fields))
            extra = sorted(set(fields) - set(FIELD_CONTRACT))
            raise ScalableBundleContractError(
                f"3D field set mismatch; missing={missing}, extra={extra}"
            )
        for key, (association, unit, basis_order, components) in FIELD_CONTRACT.items():
            field = fields[key]
            observed = (
                field["association"],
                field["unit"],
                field["basis_order"],
                tuple(field["component_names"]),
            )
            expected = (association, unit, basis_order, components)
            if observed != expected:
                raise ScalableBundleContractError(
                    f"field contract mismatch for {key}: {observed} != {expected}"
                )
            if field["analysis"]["dtype"] != "float64-le":
                raise ScalableBundleContractError(
                    f"analysis field {key} is not authoritative float64"
                )
            if field["analysis"]["shape"] != expected_shapes[association]:
                raise ScalableBundleContractError(
                    f"analysis field {key} shape does not match {association}"
                )
            render = field["render"]
            if association == "node" and render is None:
                raise ScalableBundleContractError(
                    f"node field {key} lacks surface/cut render artifacts"
                )
            if association != "node" and render is not None:
                raise ScalableBundleContractError(
                    f"non-node field {key} has an unvalidated render reassociation"
                )
            if render is not None:
                conversion = render["conversion"]
                if (
                    conversion["maximum_floor_relative_reconstruction_error"]
                    > conversion["relative_threshold"]
                ):
                    raise ScalableBundleContractError(
                        f"float32 render error exceeds its threshold for {key}"
                    )


def _iter_chunks(index: dict[str, Any]) -> Iterable[dict[str, Any]]:
    yield index["mesh"]["analysis_chunk"]
    yield index["mesh"]["render_geometry"]["chunk"]
    for state in index["states"]:
        yield state["analysis_chunk"]
        yield state["render_chunk"]


def _iter_arrays(value: Any) -> Iterable[dict[str, Any]]:
    if isinstance(value, dict):
        if set(("chunk_path", "byte_offset", "byte_length", "dtype", "shape")) <= set(
            value
        ):
            yield value
        else:
            for child in value.values():
                yield from _iter_arrays(child)
    elif isinstance(value, list):
        for child in value:
            yield from _iter_arrays(child)


def validate_bundle_index(
    index_path: Path, *, require_accepted: bool = False
) -> dict[str, Any]:
    index = load_json(index_path)
    Draft202012Validator(load_json(INDEX_SCHEMA_PATH)).validate(index)
    if require_accepted and index["validation"]["status"] != "accepted":
        raise ScalableBundleContractError("only an accepted bundle may render")
    validate_field_contract(index)

    counts = index["mesh"]["counts"]
    mesh_shapes = {
        "nodes": ([counts["nodes"], 3], "float64-le"),
        "edges": ([counts["edges"], 2], "uint32-le"),
        "tetrahedra": ([counts["tetrahedra"], 4], "uint32-le"),
        "element_edges": ([counts["tetrahedra"], 6], "uint32-le"),
        "surface_triangles": ([counts["surface_triangles"], 3], "uint32-le"),
        "surface_boundary_ids": ([counts["surface_triangles"]], "uint32-le"),
        "surface_owner_tetrahedra": (
            [counts["surface_triangles"]],
            "uint32-le",
        ),
        "interface_triangles": (
            [counts["interface_triangles"], 3],
            "uint32-le",
        ),
    }
    for name, (shape, dtype) in mesh_shapes.items():
        descriptor = index["mesh"]["arrays"][name]
        if descriptor["shape"] != shape or descriptor["dtype"] != dtype:
            raise ScalableBundleContractError(
                f"mesh array {name} shape/dtype violates its topology contract"
            )
    coordinate_encoding = index["mesh"]["render_geometry"]["coordinate_encoding"]
    if (
        coordinate_encoding["maximum_abs_reconstruction_error_m"]
        > coordinate_encoding["threshold_m"]
    ):
        raise ScalableBundleContractError(
            "float32 render coordinate error exceeds its threshold"
        )

    root = index_path.parent
    chunks = list(_iter_chunks(index))
    by_path: dict[str, dict[str, Any]] = {}
    for chunk in chunks:
        if chunk["path"] in by_path:
            raise ScalableBundleContractError(
                f"duplicate chunk descriptor for {chunk['path']}"
            )
        by_path[chunk["path"]] = chunk
        path = _safe_chunk_path(root, chunk["path"])
        if not path.is_file():
            raise ScalableBundleContractError(f"missing chunk {chunk['path']}")
        if path.stat().st_size != chunk["byte_length"]:
            raise ScalableBundleContractError(
                f"chunk byte length mismatch for {chunk['path']}"
            )
        digest = hashlib.sha256()
        with path.open("rb") as stream:
            for block in iter(lambda: stream.read(1024 * 1024), b""):
                digest.update(block)
        if digest.hexdigest() != chunk["sha256"]:
            raise ScalableBundleContractError(
                f"chunk hash mismatch for {chunk['path']}"
            )

    for descriptor in _iter_arrays(index):
        try:
            chunk = by_path[descriptor["chunk_path"]]
            _, item_size = DTYPES[descriptor["dtype"]]
        except KeyError as error:
            raise ScalableBundleContractError(
                "array refers to an undeclared chunk or dtype"
            ) from error
        expected = _product(descriptor["shape"]) * item_size
        if expected != descriptor["byte_length"]:
            raise ScalableBundleContractError(
                "array shape/dtype does not match its byte length"
            )
        if descriptor["byte_offset"] % item_size:
            raise ScalableBundleContractError("array range is not dtype-aligned")
        if descriptor["byte_offset"] + expected > chunk["byte_length"]:
            raise ScalableBundleContractError("array range lies outside its chunk")

    declared_count = index["content"]["chunk_count"]
    if declared_count != len(chunks):
        raise ScalableBundleContractError(
            f"declared chunk count {declared_count} != {len(chunks)}"
        )
    return index


def write_bundle_index(path: Path, index: dict[str, Any]) -> None:
    Draft202012Validator(load_json(INDEX_SCHEMA_PATH)).validate(index)
    validate_field_contract(index)
    write_json(path, index)
