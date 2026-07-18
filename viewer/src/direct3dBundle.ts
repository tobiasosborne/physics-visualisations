import {
  DIRECT_3D_NODE_FIELD_KEYS,
  DIRECT_3D_VECTOR_FIELD_KEYS,
  type BinaryArrayDescriptor,
  type BinaryChunkDescriptor,
  type Direct3DBundleIndex,
  type Direct3DDType,
  type Direct3DFieldDescriptor,
  type Direct3DFieldAssociation,
  type Direct3DNodeFieldKey,
  type Direct3DProbeResult,
  type Direct3DRenderGeometryDescriptor,
  type Direct3DStateDescriptor,
  type LoadedDirect3DGeometry,
  type LoadedDirect3DMesh,
  type LoadedDirect3DNodeField,
  type LoadedDirect3DState,
  type Direct3DVectorComponent,
  type Direct3DVectorFieldKey,
  type Direct3DVectorProbeResult,
  type LoadedDirect3DVectorField,
} from "./direct3dTypes";

type FetchLike = (input: RequestInfo | URL, init?: RequestInit) => Promise<Response>;

const SHA256 = /^[a-f0-9]{64}$/;
const SAFE_RELATIVE_PATH = /^[A-Za-z0-9][A-Za-z0-9._/-]*$/;
const DTYPES: Record<Direct3DDType, number> = {
  "float64-le": 8,
  "float32-le": 4,
  "uint32-le": 4,
};

const FIELD_CONTRACT: Record<
  string,
  {
    association: Direct3DFieldAssociation;
    unit: string;
    basisOrder: number;
    components: readonly string[];
    topologyReference: string;
  }
> = {
  electron_density: {
    association: "node",
    unit: "m^-3",
    basisOrder: 1,
    components: ["value"],
    topologyReference: "mesh.arrays.nodes",
  },
  hole_density: {
    association: "node",
    unit: "m^-3",
    basisOrder: 1,
    components: ["value"],
    topologyReference: "mesh.arrays.nodes",
  },
  net_doping: {
    association: "node",
    unit: "m^-3",
    basisOrder: 1,
    components: ["value"],
    topologyReference: "mesh.arrays.nodes",
  },
  charge_density: {
    association: "node",
    unit: "C/m^3",
    basisOrder: 1,
    components: ["value"],
    topologyReference: "mesh.arrays.nodes",
  },
  potential: {
    association: "node",
    unit: "V",
    basisOrder: 1,
    components: ["value"],
    topologyReference: "mesh.arrays.nodes",
  },
  srh_recombination_rate: {
    association: "node",
    unit: "m^-3*s^-1",
    basisOrder: 1,
    components: ["value"],
    topologyReference: "mesh.arrays.nodes",
  },
  electric_field_edge_projection: {
    association: "edge",
    unit: "V/m",
    basisOrder: 0,
    components: ["tangent"],
    topologyReference: "mesh.arrays.edges",
  },
  electron_current_density_edge_projection: {
    association: "edge",
    unit: "A/m^2",
    basisOrder: 0,
    components: ["tangent"],
    topologyReference: "mesh.arrays.edges",
  },
  hole_current_density_edge_projection: {
    association: "edge",
    unit: "A/m^2",
    basisOrder: 0,
    components: ["tangent"],
    topologyReference: "mesh.arrays.edges",
  },
  total_current_density_edge_projection: {
    association: "edge",
    unit: "A/m^2",
    basisOrder: 0,
    components: ["tangent"],
    topologyReference: "mesh.arrays.edges",
  },
  electric_field: {
    association: "element-edge",
    unit: "V/m",
    basisOrder: 0,
    components: ["x", "y", "z"],
    topologyReference: "mesh.arrays.element_edges",
  },
  electron_current_density: {
    association: "element-edge",
    unit: "A/m^2",
    basisOrder: 0,
    components: ["x", "y", "z"],
    topologyReference: "mesh.arrays.element_edges",
  },
  hole_current_density: {
    association: "element-edge",
    unit: "A/m^2",
    basisOrder: 0,
    components: ["x", "y", "z"],
    topologyReference: "mesh.arrays.element_edges",
  },
  total_current_density: {
    association: "element-edge",
    unit: "A/m^2",
    basisOrder: 0,
    components: ["x", "y", "z"],
    topologyReference: "mesh.arrays.element_edges",
  },
};

const MESH_ARRAY_CONTRACT = {
  nodes: ["float64-le", "nodes", 3],
  edges: ["uint32-le", "edges", 2],
  tetrahedra: ["uint32-le", "tetrahedra", 4],
  element_edges: ["uint32-le", "tetrahedra", 6],
  surface_triangles: ["uint32-le", "surface_triangles", 3],
  surface_boundary_ids: ["uint32-le", "surface_triangles", 1],
  surface_owner_tetrahedra: ["uint32-le", "surface_triangles", 1],
  interface_triangles: ["uint32-le", "interface_triangles", 3],
} as const;

function record(value: unknown, name: string): Record<string, unknown> {
  if (typeof value !== "object" || value === null || Array.isArray(value)) {
    throw new Error(`${name} must be an object`);
  }
  return value as Record<string, unknown>;
}

function finite(value: unknown, name: string): number {
  if (typeof value !== "number" || !Number.isFinite(value)) {
    throw new Error(`${name} must be a finite number`);
  }
  return value;
}

function positiveInteger(value: unknown, name: string): number {
  if (!Number.isSafeInteger(value) || (value as number) <= 0) {
    throw new Error(`${name} must be a positive safe integer`);
  }
  return value as number;
}

function nonNegativeInteger(value: unknown, name: string): number {
  if (!Number.isSafeInteger(value) || (value as number) < 0) {
    throw new Error(`${name} must be a non-negative safe integer`);
  }
  return value as number;
}

function sameNumbers(left: readonly number[], right: readonly number[]): boolean {
  return left.length === right.length && left.every((value, index) => value === right[index]);
}

function sameStrings(left: readonly string[], right: readonly string[]): boolean {
  return left.length === right.length && left.every((value, index) => value === right[index]);
}

function product(shape: readonly number[]): number {
  return shape.reduce((result, value) => result * value, 1);
}

export function assertSafeChunkPath(path: unknown): asserts path is string {
  if (
    typeof path !== "string" ||
    !SAFE_RELATIVE_PATH.test(path) ||
    path.includes("\\") ||
    path.split("/").some((part) => part === "" || part === "." || part === "..")
  ) {
    throw new Error(`unsafe bundle chunk path: ${String(path)}`);
  }
}

function assertChunk(value: unknown, name: string): BinaryChunkDescriptor {
  const chunk = record(value, name);
  assertSafeChunkPath(chunk.path);
  if (!SHA256.test(String(chunk.sha256))) throw new Error(`${name} has an invalid sha256`);
  positiveInteger(chunk.byte_length, `${name}.byte_length`);
  if (chunk.media_type !== "application/octet-stream") {
    throw new Error(`${name} has an unsupported media type`);
  }
  return chunk as unknown as BinaryChunkDescriptor;
}

function assertArray(
  value: unknown,
  name: string,
  owner: BinaryChunkDescriptor,
  expectedDtype?: Direct3DDType,
  expectedShape?: readonly number[],
): BinaryArrayDescriptor {
  const descriptor = record(value, name);
  assertSafeChunkPath(descriptor.chunk_path);
  if (descriptor.chunk_path !== owner.path) {
    throw new Error(`${name} refers to an undeclared owner chunk`);
  }
  if (!(typeof descriptor.dtype === "string" && descriptor.dtype in DTYPES)) {
    throw new Error(`${name} has an unsupported dtype`);
  }
  if (!Array.isArray(descriptor.shape) || descriptor.shape.length < 1 || descriptor.shape.length > 3) {
    throw new Error(`${name} has an invalid shape`);
  }
  const shape = descriptor.shape.map((value, index) => positiveInteger(value, `${name}.shape[${index}]`));
  const dtype = descriptor.dtype as Direct3DDType;
  const itemSize = DTYPES[dtype];
  const offset = nonNegativeInteger(descriptor.byte_offset, `${name}.byte_offset`);
  const byteLength = positiveInteger(descriptor.byte_length, `${name}.byte_length`);
  if (descriptor.order !== "C") throw new Error(`${name} is not C ordered`);
  if (offset % itemSize !== 0) throw new Error(`${name} is not dtype aligned`);
  if (product(shape) * itemSize !== byteLength) {
    throw new Error(`${name} byte length does not match its dtype/cardinality`);
  }
  if (offset + byteLength > owner.byte_length) {
    throw new Error(`${name} range lies outside its declared chunk`);
  }
  if (expectedDtype !== undefined && dtype !== expectedDtype) {
    throw new Error(`${name} dtype mismatch: ${dtype} != ${expectedDtype}`);
  }
  if (expectedShape !== undefined && !sameNumbers(shape, expectedShape)) {
    throw new Error(`${name} cardinality mismatch`);
  }
  return descriptor as unknown as BinaryArrayDescriptor;
}

function assertGeometry(
  value: unknown,
  name: string,
  owner: BinaryChunkDescriptor,
  expectedTriangles?: number,
): Direct3DRenderGeometryDescriptor {
  const geometry = record(value, name);
  if (typeof geometry.source !== "string" || geometry.source.length === 0) {
    throw new Error(`${name} has no topology source`);
  }
  const globalNodes = assertArray(
    geometry.global_node_indices,
    `${name}.global_node_indices`,
    owner,
    "uint32-le",
  );
  const nodeCount = globalNodes.shape[0]!;
  assertArray(
    geometry.coordinates,
    `${name}.coordinates`,
    owner,
    "float32-le",
    [nodeCount, 3],
  );
  const triangles = assertArray(
    geometry.triangles,
    `${name}.triangles`,
    owner,
    "uint32-le",
  );
  if (triangles.shape.length !== 2 || triangles.shape[1] !== 3) {
    throw new Error(`${name}.triangles must contain triangles`);
  }
  if (expectedTriangles !== undefined && triangles.shape[0] !== expectedTriangles) {
    throw new Error(`${name}.triangles cardinality mismatch`);
  }
  return geometry as unknown as Direct3DRenderGeometryDescriptor;
}

function assertField(
  value: unknown,
  key: string,
  state: Direct3DStateDescriptor,
  counts: Direct3DBundleIndex["mesh"]["counts"],
  surfaceNodeCount: number,
  cuts: ReadonlyMap<string, number>,
): Direct3DFieldDescriptor {
  const field = record(value, `${state.id}.${key}`);
  const contract = FIELD_CONTRACT[key];
  if (contract === undefined) throw new Error(`unsupported direct-3D field ${key}`);
  if (
    field.association !== contract.association ||
    field.unit !== contract.unit ||
    field.basis_order !== contract.basisOrder ||
    field.topology_reference !== contract.topologyReference ||
    !Array.isArray(field.component_names) ||
    !sameStrings(field.component_names as string[], contract.components)
  ) {
    throw new Error(`${key} unit/association/basis/component contract mismatch`);
  }
  for (const metadata of ["name", "symbol", "source_operation", "orientation"] as const) {
    if (typeof field[metadata] !== "string" || field[metadata].length === 0) {
      throw new Error(`${key} lacks ${metadata} provenance metadata`);
    }
  }
  if (
    !["linear", "log10", "signed-log10"].includes(String(field.display_transform)) ||
    !Array.isArray(field.component_min) ||
    !Array.isArray(field.component_max) ||
    field.component_min.length !== contract.components.length ||
    field.component_max.length !== contract.components.length
  ) {
    throw new Error(`${key} display/extrema metadata is malformed`);
  }
  field.component_min.forEach((item, index) => finite(item, `${key}.component_min[${index}]`));
  field.component_max.forEach((item, index) => finite(item, `${key}.component_max[${index}]`));

  const count =
    contract.association === "node"
      ? counts.nodes
      : contract.association === "edge"
        ? counts.edges
        : contract.association === "element-edge"
          ? counts.element_edges
          : undefined;
  if (count === undefined) throw new Error(`${key} has an unsupported association`);
  const shape = contract.components.length === 1 ? [count] : [count, contract.components.length];
  assertArray(field.analysis, `${state.id}.${key}.analysis`, state.analysis_chunk, "float64-le", shape);

  if (contract.association !== "node") {
    if (field.render !== null) {
      throw new Error(`${key} has unsupported vector/edge render reassociation`);
    }
    return field as unknown as Direct3DFieldDescriptor;
  }

  const render = record(field.render, `${state.id}.${key}.render`);
  if (render.chunk_path !== state.render_chunk.path) {
    throw new Error(`${key} render chunk does not match its selected state`);
  }
  assertArray(
    render.surface,
    `${state.id}.${key}.render.surface`,
    state.render_chunk,
    "float32-le",
    [surfaceNodeCount],
  );
  const cutPlanes = record(render.cut_planes, `${state.id}.${key}.render.cut_planes`);
  if (!sameStrings(Object.keys(cutPlanes).sort(), [...cuts.keys()].sort())) {
    throw new Error(`${key} render cuts do not match the mesh cut topology`);
  }
  for (const [cut, nodeCount] of cuts) {
    assertArray(
      cutPlanes[cut],
      `${state.id}.${key}.render.cut_planes.${cut}`,
      state.render_chunk,
      "float32-le",
      [nodeCount],
    );
  }
  const conversion = record(render.conversion, `${state.id}.${key}.render.conversion`);
  const maximumAbs = finite(conversion.maximum_abs_reconstruction_error, `${key} float32 absolute error`);
  const maximumRelative = finite(
    conversion.maximum_floor_relative_reconstruction_error,
    `${key} float32 relative error`,
  );
  const relativeFloor = finite(conversion.relative_floor, `${key} relative floor`);
  const relativeThreshold = finite(conversion.relative_threshold, `${key} relative threshold`);
  if (
    conversion.value_type !== "float32-le" ||
    conversion.analysis_values_authoritative !== true ||
    maximumAbs < 0 ||
    maximumRelative < 0 ||
    relativeFloor <= 0 ||
    relativeThreshold <= 0 ||
    maximumRelative > relativeThreshold
  ) {
    throw new Error(`${key} has invalid or exceeded float32 error metadata`);
  }
  return field as unknown as Direct3DFieldDescriptor;
}

export function parseDirect3DBundleIndex(input: unknown): Direct3DBundleIndex {
  const raw = record(input, "direct-3D bundle index");
  if (raw.schema_version !== "field-bundle-index/v0") {
    throw new Error("unsupported direct-3D field-bundle index schema");
  }
  const validation = record(raw.validation, "validation");
  if (validation.status !== "accepted") {
    throw new Error(`direct-3D bundle validation status is ${String(validation.status)}`);
  }
  if (validation.claim_level !== "mesh-refined-3d-symmetry") {
    throw new Error("direct-3D bundle lacks the mesh-refined direct-solve claim");
  }
  if (!SHA256.test(String(validation.report_sha256)) || typeof validation.report_path !== "string") {
    throw new Error("accepted direct-3D bundle lacks its validation report provenance");
  }
  if (
    !Array.isArray(validation.gates) ||
    validation.gates.length === 0 ||
    validation.gates.some((gate) => record(gate, "validation gate").passed !== true)
  ) {
    throw new Error("accepted direct-3D bundle contains no gates or a failed gate");
  }

  const mesh = record(raw.mesh, "mesh");
  if (
    mesh.dimension !== 3 ||
    mesh.coordinate_unit !== "m" ||
    !Array.isArray(mesh.axes) ||
    !sameStrings(mesh.axes as string[], ["x", "y", "z"])
  ) {
    throw new Error("direct-3D viewer requires a three-dimensional SI xyz mesh");
  }
  const countsRaw = record(mesh.counts, "mesh.counts");
  const counts = {
    nodes: positiveInteger(countsRaw.nodes, "mesh.counts.nodes"),
    edges: positiveInteger(countsRaw.edges, "mesh.counts.edges"),
    tetrahedra: positiveInteger(countsRaw.tetrahedra, "mesh.counts.tetrahedra"),
    element_edges: positiveInteger(countsRaw.element_edges, "mesh.counts.element_edges"),
    surface_triangles: positiveInteger(countsRaw.surface_triangles, "mesh.counts.surface_triangles"),
    interface_triangles: positiveInteger(countsRaw.interface_triangles, "mesh.counts.interface_triangles"),
  };
  if (counts.element_edges !== counts.tetrahedra * 6) {
    throw new Error("mesh element-edge cardinality must be six per tetrahedron");
  }
  const meshChunk = assertChunk(mesh.analysis_chunk, "mesh.analysis_chunk");
  const meshArrays = record(mesh.arrays, "mesh.arrays");
  if (!sameStrings(Object.keys(meshArrays).sort(), Object.keys(MESH_ARRAY_CONTRACT).sort())) {
    throw new Error("mesh array set does not match the direct-3D topology contract");
  }
  for (const [key, [dtype, countKey, width]] of Object.entries(MESH_ARRAY_CONTRACT)) {
    const count = counts[countKey];
    const shape = width === 1 ? [count] : [count, width];
    assertArray(meshArrays[key], `mesh.arrays.${key}`, meshChunk, dtype, shape);
  }
  for (const [collectionName, collection] of [
    ["regions", mesh.regions],
    ["boundaries", mesh.boundaries],
  ] as const) {
    if (!Array.isArray(collection) || collection.length === 0) {
      throw new Error(`mesh.${collectionName} must be a non-empty entity list`);
    }
    collection.forEach((value, entityIndex) => {
      const entity = record(value, `mesh.${collectionName}[${entityIndex}]`);
      if (typeof entity.topology_reference !== "string") {
        throw new Error(`mesh.${collectionName}[${entityIndex}] lacks a topology reference`);
      }
      assertArray(
        entity.indices,
        `mesh.${collectionName}[${entityIndex}].indices`,
        meshChunk,
        "uint32-le",
      );
    });
  }

  const renderGeometry = record(mesh.render_geometry, "mesh.render_geometry");
  if (renderGeometry.analysis_values_authoritative !== true) {
    throw new Error("direct-3D render geometry does not retain authoritative analysis values");
  }
  const renderChunk = assertChunk(renderGeometry.chunk, "mesh.render_geometry.chunk");
  const surface = assertGeometry(
    renderGeometry.surface,
    "mesh.render_geometry.surface",
    renderChunk,
    counts.surface_triangles,
  );
  if (!Array.isArray(renderGeometry.cut_planes) || renderGeometry.cut_planes.length === 0) {
    throw new Error("direct-3D bundle has no conformal cut plane");
  }
  const cuts = new Map<string, number>();
  for (const [index, value] of renderGeometry.cut_planes.entries()) {
    const cut = record(value, `mesh.render_geometry.cut_planes[${index}]`);
    if (
      typeof cut.id !== "string" ||
      cuts.has(cut.id) ||
      !["x", "y", "z"].includes(String(cut.axis)) ||
      cut.source !== "conformal-tetrahedron-faces-on-plane" ||
      cut.supported_association !== "node-first-order" ||
      finite(cut.tolerance_m, `${cut.id}.tolerance_m`) <= 0
    ) {
      throw new Error(`mesh cut plane ${index} is malformed or unsupported`);
    }
    finite(cut.position_m, `${cut.id}.position_m`);
    const cutGeometry = assertGeometry(
      cut,
      `mesh.render_geometry.cut_planes.${cut.id}`,
      renderChunk,
    );
    cuts.set(cut.id, cutGeometry.global_node_indices.shape[0]!);
  }
  const encoding = record(renderGeometry.coordinate_encoding, "mesh coordinate encoding");
  if (
    encoding.formula !== "encoded=(coordinate-origin_m)/scale_m" ||
    encoding.value_type !== "float32-le" ||
    !Array.isArray(encoding.origin_m) ||
    !Array.isArray(encoding.scale_m) ||
    encoding.origin_m.length !== 3 ||
    encoding.scale_m.length !== 3
  ) {
    throw new Error("mesh float32 coordinate encoding is unsupported");
  }
  encoding.origin_m.forEach((value, axis) => finite(value, `coordinate origin ${axis}`));
  encoding.scale_m.forEach((value, axis) => {
    if (finite(value, `coordinate scale ${axis}`) <= 0) throw new Error("coordinate scale must be positive");
  });
  const coordinateError = finite(
    encoding.maximum_abs_reconstruction_error_m,
    "coordinate reconstruction error",
  );
  const coordinateThreshold = finite(encoding.threshold_m, "coordinate error threshold");
  if (coordinateError < 0 || coordinateThreshold <= 0 || coordinateError > coordinateThreshold) {
    throw new Error("float32 render coordinate error exceeds its threshold");
  }

  if (!Array.isArray(raw.states) || raw.states.length < 2) {
    throw new Error("direct-3D viewer requires at least two solved states");
  }
  const index = raw as unknown as Direct3DBundleIndex;
  const stateIds = new Set<string>();
  for (const stateValue of raw.states) {
    const stateRaw = record(stateValue, "state");
    if (typeof stateRaw.id !== "string" || stateIds.has(stateRaw.id)) {
      throw new Error("direct-3D state identities must be unique strings");
    }
    stateIds.add(stateRaw.id);
    const analysisChunk = assertChunk(stateRaw.analysis_chunk, `${stateRaw.id}.analysis_chunk`);
    const stateRenderChunk = assertChunk(stateRaw.render_chunk, `${stateRaw.id}.render_chunk`);
    const bias = record(stateRaw.bias, `${stateRaw.id}.bias`);
    const anode = finite(bias.anode_v, `${stateRaw.id} anode bias`);
    const cathode = finite(bias.cathode_v, `${stateRaw.id} cathode bias`);
    const difference = finite(bias.anode_minus_cathode_v, `${stateRaw.id} terminal bias`);
    if (anode - cathode !== difference) throw new Error(`${stateRaw.id} terminal bias is inconsistent`);
    const solver = record(stateRaw.solver, `${stateRaw.id}.solver`);
    if (solver.status !== "converged" && solver.converged !== true) {
      throw new Error(`direct-3D state ${stateRaw.id} is not converged`);
    }
    const state = {
      ...stateRaw,
      analysis_chunk: analysisChunk,
      render_chunk: stateRenderChunk,
    } as unknown as Direct3DStateDescriptor;
    const fields = record(stateRaw.fields, `${stateRaw.id}.fields`);
    if (!sameStrings(Object.keys(fields).sort(), Object.keys(FIELD_CONTRACT).sort())) {
      throw new Error(`${stateRaw.id} field set does not match the direct-3D contract`);
    }
    for (const key of Object.keys(FIELD_CONTRACT)) {
      assertField(
        fields[key],
        key,
        state,
        counts,
        surface.global_node_indices.shape[0]!,
        cuts,
      );
    }
  }

  const chunks = [
    meshChunk,
    renderChunk,
    ...index.states.flatMap((state) => [state.analysis_chunk, state.render_chunk]),
  ];
  const chunkPaths = new Set(chunks.map((chunk) => chunk.path));
  if (chunkPaths.size !== chunks.length) throw new Error("bundle chunk paths are not unique");
  const content = record(raw.content, "content");
  if (
    content.hash_algorithm !== "sha256" ||
    content.range_requests_supported !== true ||
    content.index_contains_raw_arrays !== false ||
    content.chunk_count !== chunks.length
  ) {
    throw new Error("direct-3D content-addressed chunk contract is malformed");
  }
  return index;
}

function baseUrl(): string {
  return typeof window === "undefined" ? "http://127.0.0.1/" : window.location.href;
}

function chunkUrl(indexUrl: URL, path: string): URL {
  assertSafeChunkPath(path);
  const root = new URL("./", indexUrl);
  const result = new URL(path, root);
  if (result.origin !== root.origin || !result.pathname.startsWith(root.pathname)) {
    throw new Error(`unsafe resolved chunk URL: ${path}`);
  }
  return result;
}

async function sha256Hex(payload: ArrayBuffer): Promise<string> {
  const digest = await crypto.subtle.digest("SHA-256", payload);
  return [...new Uint8Array(digest)].map((value) => value.toString(16).padStart(2, "0")).join("");
}

async function fetchVerifiedChunk(
  indexUrl: URL,
  descriptor: BinaryChunkDescriptor,
  fetcher: FetchLike,
): Promise<ArrayBuffer> {
  const response = await fetcher(chunkUrl(indexUrl, descriptor.path), {
    headers: { Range: `bytes=0-${descriptor.byte_length - 1}` },
  });
  if (!response.ok || (response.status !== 200 && response.status !== 206)) {
    throw new Error(`chunk request failed for ${descriptor.path}: ${response.status}`);
  }
  if (
    response.status === 206 &&
    response.headers.get("Content-Range") !==
      `bytes 0-${descriptor.byte_length - 1}/${descriptor.byte_length}`
  ) {
    throw new Error(`chunk content range mismatch for ${descriptor.path}`);
  }
  const payload = await response.arrayBuffer();
  if (payload.byteLength !== descriptor.byte_length) {
    throw new Error(`chunk byte length mismatch for ${descriptor.path}`);
  }
  if ((await sha256Hex(payload)) !== descriptor.sha256) {
    throw new Error(`chunk hash mismatch for ${descriptor.path}`);
  }
  return payload;
}

function decodeArray(
  chunk: ArrayBuffer,
  descriptor: BinaryArrayDescriptor,
): Float64Array | Float32Array | Uint32Array {
  const payload = chunk.slice(
    descriptor.byte_offset,
    descriptor.byte_offset + descriptor.byte_length,
  );
  if (descriptor.dtype === "float64-le") return new Float64Array(payload);
  if (descriptor.dtype === "float32-le") return new Float32Array(payload);
  return new Uint32Array(payload);
}

function assertFiniteArray(values: Float64Array | Float32Array, name: string): void {
  for (const value of values) {
    if (!Number.isFinite(value)) throw new Error(`${name} contains non-finite values`);
  }
}

function assertIndices(values: Uint32Array, limit: number, name: string): void {
  for (const value of values) {
    if (value >= limit) throw new Error(`${name} contains an out-of-range index`);
  }
}

function assertTriangles(values: Uint32Array, nodeCount: number, name: string): void {
  assertIndices(values, nodeCount, name);
  for (let offset = 0; offset < values.length; offset += 3) {
    if (values[offset] === values[offset + 1] || values[offset] === values[offset + 2] || values[offset + 1] === values[offset + 2]) {
      throw new Error(`${name} contains a degenerate triangle`);
    }
  }
}

function loadedGeometry(
  id: string,
  label: string,
  descriptor: Direct3DRenderGeometryDescriptor,
  chunk: ArrayBuffer,
  nodeCount: number,
): LoadedDirect3DGeometry {
  const globalNodeIndices = decodeArray(chunk, descriptor.global_node_indices) as Uint32Array;
  const encodedCoordinates = decodeArray(chunk, descriptor.coordinates) as Float32Array;
  const triangles = decodeArray(chunk, descriptor.triangles) as Uint32Array;
  assertIndices(globalNodeIndices, nodeCount, `${id} global node indices`);
  assertFiniteArray(encodedCoordinates, `${id} encoded coordinates`);
  assertTriangles(triangles, globalNodeIndices.length, `${id} triangles`);
  return { id, label, source: descriptor.source, globalNodeIndices, encodedCoordinates, triangles };
}

function validateCoordinateError(mesh: LoadedDirect3DMesh): void {
  const encoding = mesh.coordinateEncoding;
  let maximum = 0;
  for (const geometry of [mesh.surface, ...mesh.cutPlanes]) {
    geometry.globalNodeIndices.forEach((globalNode, localNode) => {
      for (let axis = 0; axis < 3; axis += 1) {
        const source = mesh.nodes[globalNode * 3 + axis]!;
        const encoded = geometry.encodedCoordinates[localNode * 3 + axis]!;
        const reconstructed = encoding.origin_m[axis]! + encoded * encoding.scale_m[axis]!;
        maximum = Math.max(maximum, Math.abs(source - reconstructed));
      }
    });
  }
  const roundingAllowance = Number.EPSILON * Math.max(...encoding.scale_m, 1);
  if (
    maximum > encoding.maximum_abs_reconstruction_error_m + roundingAllowance ||
    maximum > encoding.threshold_m
  ) {
    throw new Error("decoded float32 coordinates exceed declared reconstruction error");
  }
}

function validateFieldExtrema(field: Direct3DFieldDescriptor, values: Float64Array): void {
  const components = field.component_names.length;
  const minima = Array<number>(components).fill(Infinity);
  const maxima = Array<number>(components).fill(-Infinity);
  values.forEach((value, index) => {
    const component = index % components;
    minima[component] = Math.min(minima[component]!, value);
    maxima[component] = Math.max(maxima[component]!, value);
  });
  if (!sameNumbers(minima, field.component_min) || !sameNumbers(maxima, field.component_max)) {
    throw new Error(`${field.symbol} extrema do not match authoritative float64 values`);
  }
  if (field.display_transform === "log10" && values.some((value) => value <= 0)) {
    throw new Error(`${field.symbol} contains non-positive values for log10 rendering`);
  }
}

function validateRenderError(
  field: LoadedDirect3DNodeField,
  mesh: LoadedDirect3DMesh,
): void {
  const render = field.descriptor.render!;
  let maximumAbs = 0;
  let maximumRelative = 0;
  const compare = (geometry: LoadedDirect3DGeometry, rendered: Float32Array): void => {
    geometry.globalNodeIndices.forEach((globalNode, index) => {
      const source = field.analysisValues[globalNode]!;
      const converted = rendered[index]!;
      maximumAbs = Math.max(maximumAbs, Math.abs(source - converted));
      maximumRelative = Math.max(
        maximumRelative,
        Math.abs(source - converted) / Math.max(Math.abs(source), render.conversion.relative_floor),
      );
    });
  };
  compare(mesh.surface, field.surfaceValues);
  for (const cut of mesh.cutPlanes) compare(cut, field.cutPlaneValues[cut.id]!);
  const absAllowance = Number.EPSILON * Math.max(maximumAbs, 1);
  const relativeAllowance = Number.EPSILON * Math.max(maximumRelative, 1);
  if (
    maximumAbs > render.conversion.maximum_abs_reconstruction_error + absAllowance ||
    maximumRelative > render.conversion.maximum_floor_relative_reconstruction_error + relativeAllowance ||
    maximumRelative > render.conversion.relative_threshold
  ) {
    throw new Error(`${field.key} decoded float32 values exceed declared reconstruction error`);
  }
}

export class Direct3DBundleLoader {
  readonly index: Direct3DBundleIndex;
  private readonly indexUrl: URL;
  private readonly fetcher: FetchLike;
  private meshPromise?: Promise<LoadedDirect3DMesh>;
  private readonly statePromises = new Map<string, Promise<LoadedDirect3DState>>();

  private constructor(index: Direct3DBundleIndex, indexUrl: URL, fetcher: FetchLike) {
    this.index = index;
    this.indexUrl = indexUrl;
    this.fetcher = fetcher;
  }

  static async open(
    indexPath: string | URL,
    fetcher: FetchLike = fetch,
    options: { allowSyntheticTestFixture?: boolean } = {},
  ): Promise<Direct3DBundleLoader> {
    if (options.allowSyntheticTestFixture === true && !import.meta.env.DEV) {
      throw new Error("synthetic direct-3D viewer fixtures are disabled in production builds");
    }
    const indexUrl = new URL(indexPath, baseUrl());
    const response = await fetcher(indexUrl, { headers: { Accept: "application/json" } });
    if (!response.ok) throw new Error(`direct-3D bundle index request failed: ${response.status}`);
    const index = parseDirect3DBundleIndex(await response.json());
    const synthetic =
      index.benchmark.schema_version.includes("fixture") ||
      index.benchmark.id.toLowerCase().includes("fixture") ||
      index.provenance.canonical_command.toLowerCase().includes("synthetic") ||
      index.provenance.canonical_command.toLowerCase().includes("test-only") ||
      index.limitations.some((limitation) =>
        /synthetic|test-only|no physics/i.test(limitation),
      );
    if (synthetic && options.allowSyntheticTestFixture !== true) {
      throw new Error("synthetic/test-only direct-3D artifacts are forbidden in production direct3d mode");
    }
    return new Direct3DBundleLoader(index, indexUrl, fetcher);
  }

  loadMesh(): Promise<LoadedDirect3DMesh> {
    this.meshPromise ??= this.loadMeshUncached();
    return this.meshPromise;
  }

  private async loadMeshUncached(): Promise<LoadedDirect3DMesh> {
    const mesh = this.index.mesh;
    const [analysisChunk, renderChunk] = await Promise.all([
      fetchVerifiedChunk(this.indexUrl, mesh.analysis_chunk, this.fetcher),
      fetchVerifiedChunk(this.indexUrl, mesh.render_geometry.chunk, this.fetcher),
    ]);
    const nodes = decodeArray(analysisChunk, mesh.arrays.nodes!) as Float64Array;
    assertFiniteArray(nodes, "authoritative mesh nodes");
    const edges = decodeArray(analysisChunk, mesh.arrays.edges!) as Uint32Array;
    const tetrahedra = decodeArray(analysisChunk, mesh.arrays.tetrahedra!) as Uint32Array;
    const elementEdges = decodeArray(analysisChunk, mesh.arrays.element_edges!) as Uint32Array;
    assertIndices(edges, mesh.counts.nodes, "mesh edges");
    assertIndices(tetrahedra, mesh.counts.nodes, "mesh tetrahedra");
    assertIndices(elementEdges, mesh.counts.edges, "mesh element edges");
    const surface = loadedGeometry(
      "surface",
      "Exterior surface",
      mesh.render_geometry.surface,
      renderChunk,
      mesh.counts.nodes,
    );
    const cutPlanes = mesh.render_geometry.cut_planes.map((cut) =>
      loadedGeometry(cut.id, `${cut.id} conformal cut`, cut, renderChunk, mesh.counts.nodes),
    );
    const result: LoadedDirect3DMesh = {
      nodes,
      edges,
      tetrahedra,
      elementEdges,
      surface,
      cutPlanes,
      coordinateEncoding: mesh.render_geometry.coordinate_encoding,
    };
    validateCoordinateError(result);
    return result;
  }

  loadState(stateId: string): Promise<LoadedDirect3DState> {
    const descriptor = this.index.states.find((state) => state.id === stateId);
    if (descriptor === undefined) throw new Error(`unknown direct-3D state ${stateId}`);
    let promise = this.statePromises.get(stateId);
    if (promise === undefined) {
      promise = this.loadStateUncached(descriptor);
      this.statePromises.set(stateId, promise);
    }
    return promise;
  }

  private async loadStateUncached(descriptor: Direct3DStateDescriptor): Promise<LoadedDirect3DState> {
    const mesh = await this.loadMesh();
    const [analysisChunk, renderChunk] = await Promise.all([
      fetchVerifiedChunk(this.indexUrl, descriptor.analysis_chunk, this.fetcher),
      fetchVerifiedChunk(this.indexUrl, descriptor.render_chunk, this.fetcher),
    ]);
    const decodedAnalysis = new Map<string, Float64Array>();
    for (const [key, field] of Object.entries(descriptor.fields)) {
      const values = decodeArray(analysisChunk, field.analysis) as Float64Array;
      assertFiniteArray(values, `${descriptor.id}.${key} authoritative analysis`);
      validateFieldExtrema(field, values);
      decodedAnalysis.set(key, values);
    }
    const nodeFields = {} as Record<Direct3DNodeFieldKey, LoadedDirect3DNodeField>;
    for (const key of DIRECT_3D_NODE_FIELD_KEYS) {
      const field = descriptor.fields[key]!;
      const render = field.render!;
      const surfaceValues = decodeArray(renderChunk, render.surface) as Float32Array;
      assertFiniteArray(surfaceValues, `${descriptor.id}.${key} surface render values`);
      if (surfaceValues.length !== mesh.surface.globalNodeIndices.length) {
        throw new Error(`${key} surface values do not match surface node topology`);
      }
      const cutPlaneValues: Record<string, Float32Array> = {};
      for (const cut of mesh.cutPlanes) {
        const values = decodeArray(renderChunk, render.cut_planes[cut.id]!) as Float32Array;
        assertFiniteArray(values, `${descriptor.id}.${key}.${cut.id} render values`);
        if (values.length !== cut.globalNodeIndices.length) {
          throw new Error(`${key} ${cut.id} values do not match cut node topology`);
        }
        cutPlaneValues[cut.id] = values;
      }
      const loaded: LoadedDirect3DNodeField = {
        key,
        descriptor: field,
        analysisValues: decodedAnalysis.get(key)!,
        surfaceValues,
        cutPlaneValues,
      };
      validateRenderError(loaded, mesh);
      nodeFields[key] = loaded;
    }
    const vectorFields = {} as Record<Direct3DVectorFieldKey, LoadedDirect3DVectorField>;
    for (const key of DIRECT_3D_VECTOR_FIELD_KEYS) {
      vectorFields[key] = {
        key,
        descriptor: descriptor.fields[key]!,
        analysisValues: decodedAnalysis.get(key)!,
      };
    }
    return { descriptor, nodeFields, vectorFields };
  }
}

export function probeDirect3DVector(
  mesh: LoadedDirect3DMesh,
  state: LoadedDirect3DState,
  fieldKey: Direct3DVectorFieldKey,
  elementEdgeIndex: number,
  component: Direct3DVectorComponent,
): Direct3DVectorProbeResult {
  if (
    !Number.isSafeInteger(elementEdgeIndex) ||
    elementEdgeIndex < 0 ||
    elementEdgeIndex >= mesh.elementEdges.length
  ) {
    throw new Error(`direct-3D element-edge probe ${elementEdgeIndex} is outside the mesh`);
  }
  const field = state.vectorFields[fieldKey];
  const tetrahedronIndex = Math.floor(elementEdgeIndex / 6);
  const localEdgeIndex = elementEdgeIndex % 6;
  const globalEdgeIndex = mesh.elementEdges[elementEdgeIndex]!;
  const firstNode = mesh.edges[globalEdgeIndex * 2]!;
  const secondNode = mesh.edges[globalEdgeIndex * 2 + 1]!;
  const vector: [number, number, number] = [
    field.analysisValues[elementEdgeIndex * 3]!,
    field.analysisValues[elementEdgeIndex * 3 + 1]!,
    field.analysisValues[elementEdgeIndex * 3 + 2]!,
  ];
  const value =
    component === "magnitude"
      ? Math.hypot(...vector)
      : vector[component === "x" ? 0 : component === "y" ? 1 : 2];
  return {
    stateId: state.descriptor.id,
    fieldKey,
    association: "element-edge",
    basisOrder: 0,
    elementEdgeIndex,
    tetrahedronIndex,
    localEdgeIndex,
    globalEdgeIndex,
    edgeNodeIndices: [firstNode, secondNode],
    coordinateM: [0, 1, 2].map(
      (axis) =>
        (mesh.nodes[firstNode * 3 + axis]! + mesh.nodes[secondNode * 3 + axis]!) / 2,
    ) as [number, number, number],
    vector,
    component,
    value,
    unit: field.descriptor.unit,
    sourceDtype: "float64-le",
    sourceOperation: field.descriptor.source_operation,
    orientation: field.descriptor.orientation,
  };
}

export function probeDirect3DNode(
  mesh: LoadedDirect3DMesh,
  state: LoadedDirect3DState,
  fieldKey: Direct3DNodeFieldKey,
  globalNodeIndex: number,
): Direct3DProbeResult {
  if (!Number.isInteger(globalNodeIndex) || globalNodeIndex < 0 || globalNodeIndex >= mesh.nodes.length / 3) {
    throw new Error(`direct-3D probe node ${globalNodeIndex} is outside the mesh`);
  }
  const field = state.nodeFields[fieldKey];
  return {
    stateId: state.descriptor.id,
    fieldKey,
    association: "node",
    basisOrder: 1,
    globalNodeIndex,
    coordinateM: [
      mesh.nodes[globalNodeIndex * 3]!,
      mesh.nodes[globalNodeIndex * 3 + 1]!,
      mesh.nodes[globalNodeIndex * 3 + 2]!,
    ],
    value: field.analysisValues[globalNodeIndex]!,
    unit: field.descriptor.unit,
    sourceDtype: "float64-le",
  };
}
