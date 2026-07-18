import type {
  BinaryArrayDescriptor,
  BinaryChunkDescriptor,
  Direct3DBundleIndex,
  Direct3DDType,
  Direct3DFieldAssociation,
} from "./direct3dTypes";

interface FixtureFieldContract {
  association: "node" | "edge" | "element-edge";
  unit: string;
  basisOrder: number;
  components: string[];
  topologyReference: string;
}

const FIELD_CONTRACT: Record<string, FixtureFieldContract> = {
  electron_density: { association: "node", unit: "m^-3", basisOrder: 1, components: ["value"], topologyReference: "mesh.arrays.nodes" },
  hole_density: { association: "node", unit: "m^-3", basisOrder: 1, components: ["value"], topologyReference: "mesh.arrays.nodes" },
  net_doping: { association: "node", unit: "m^-3", basisOrder: 1, components: ["value"], topologyReference: "mesh.arrays.nodes" },
  charge_density: { association: "node", unit: "C/m^3", basisOrder: 1, components: ["value"], topologyReference: "mesh.arrays.nodes" },
  potential: { association: "node", unit: "V", basisOrder: 1, components: ["value"], topologyReference: "mesh.arrays.nodes" },
  srh_recombination_rate: { association: "node", unit: "m^-3*s^-1", basisOrder: 1, components: ["value"], topologyReference: "mesh.arrays.nodes" },
  electric_field_edge_projection: { association: "edge", unit: "V/m", basisOrder: 0, components: ["tangent"], topologyReference: "mesh.arrays.edges" },
  electron_current_density_edge_projection: { association: "edge", unit: "A/m^2", basisOrder: 0, components: ["tangent"], topologyReference: "mesh.arrays.edges" },
  hole_current_density_edge_projection: { association: "edge", unit: "A/m^2", basisOrder: 0, components: ["tangent"], topologyReference: "mesh.arrays.edges" },
  total_current_density_edge_projection: { association: "edge", unit: "A/m^2", basisOrder: 0, components: ["tangent"], topologyReference: "mesh.arrays.edges" },
  electric_field: { association: "element-edge", unit: "V/m", basisOrder: 0, components: ["x", "y", "z"], topologyReference: "mesh.arrays.element_edges" },
  electron_current_density: { association: "element-edge", unit: "A/m^2", basisOrder: 0, components: ["x", "y", "z"], topologyReference: "mesh.arrays.element_edges" },
  hole_current_density: { association: "element-edge", unit: "A/m^2", basisOrder: 0, components: ["x", "y", "z"], topologyReference: "mesh.arrays.element_edges" },
  total_current_density: { association: "element-edge", unit: "A/m^2", basisOrder: 0, components: ["x", "y", "z"], topologyReference: "mesh.arrays.element_edges" },
};

const ITEM_SIZE: Record<Direct3DDType, number> = {
  "float64-le": 8,
  "float32-le": 4,
  "uint32-le": 4,
};

class TestChunkBuilder {
  private readonly bytes: number[] = [];
  readonly arrays: Record<string, BinaryArrayDescriptor> = {};

  add(name: string, dtype: Direct3DDType, shape: number[], values: number[]): BinaryArrayDescriptor {
    while (this.bytes.length % ITEM_SIZE[dtype] !== 0) this.bytes.push(0);
    const byteOffset = this.bytes.length;
    const buffer = new ArrayBuffer(values.length * ITEM_SIZE[dtype]);
    const view = new DataView(buffer);
    values.forEach((value, index) => {
      const offset = index * ITEM_SIZE[dtype];
      if (dtype === "float64-le") view.setFloat64(offset, value, true);
      else if (dtype === "float32-le") view.setFloat32(offset, value, true);
      else view.setUint32(offset, value, true);
    });
    this.bytes.push(...new Uint8Array(buffer));
    const descriptor: BinaryArrayDescriptor = {
      chunk_path: "",
      byte_offset: byteOffset,
      byte_length: buffer.byteLength,
      dtype,
      shape,
      order: "C",
    };
    this.arrays[name] = descriptor;
    return descriptor;
  }

  async finish(path: string): Promise<{ descriptor: BinaryChunkDescriptor; payload: Uint8Array }> {
    const payload = Uint8Array.from(this.bytes);
    Object.values(this.arrays).forEach((array) => {
      array.chunk_path = path;
    });
    return {
      descriptor: {
        path,
        sha256: await sha256(payload),
        byte_length: payload.byteLength,
        media_type: "application/octet-stream",
      },
      payload,
    };
  }
}

async function sha256(payload: Uint8Array): Promise<string> {
  const copy = Uint8Array.from(payload);
  const digest = await crypto.subtle.digest(
    "SHA-256",
    copy.buffer,
  );
  return [...new Uint8Array(digest)].map((value) => value.toString(16).padStart(2, "0")).join("");
}

function flatten(rows: number[][]): number[] {
  return rows.flatMap((row) => row);
}

function float32Error(source: number[]): {
  converted: number[];
  maximumAbs: number;
  maximumRelative: number;
} {
  const converted = source.map((value) => Math.fround(value));
  return {
    converted,
    maximumAbs: Math.max(...source.map((value, index) => Math.abs(value - converted[index]!))),
    maximumRelative: Math.max(
      ...source.map((value, index) => Math.abs(value - converted[index]!) / Math.max(Math.abs(value), 1e-30)),
    ),
  };
}

export interface Direct3DTestFixture {
  index: Direct3DBundleIndex;
  chunks: Map<string, Uint8Array>;
  analysisValues: Record<string, Record<string, number[]>>;
}

export async function buildDirect3DTestFixture(): Promise<Direct3DTestFixture> {
  const chunks = new Map<string, Uint8Array>();
  const nodes = [
    [0, 0, 0],
    [1e-6, 0, 0],
    [0, 1e-6, 0],
    [0, 0, 1e-6],
  ];
  const edges = [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]];
  const surface = [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]];
  const meshBuilder = new TestChunkBuilder();
  const meshArrays = {
    nodes: meshBuilder.add("nodes", "float64-le", [4, 3], flatten(nodes)),
    edges: meshBuilder.add("edges", "uint32-le", [6, 2], flatten(edges)),
    tetrahedra: meshBuilder.add("tetrahedra", "uint32-le", [1, 4], [0, 1, 2, 3]),
    element_edges: meshBuilder.add("element_edges", "uint32-le", [1, 6], [0, 1, 2, 3, 4, 5]),
    surface_triangles: meshBuilder.add("surface_triangles", "uint32-le", [4, 3], flatten(surface)),
    surface_boundary_ids: meshBuilder.add("surface_boundary_ids", "uint32-le", [4], [1, 2, 3, 4]),
    surface_owner_tetrahedra: meshBuilder.add("surface_owner_tetrahedra", "uint32-le", [4], [0, 0, 0, 0]),
    interface_triangles: meshBuilder.add("interface_triangles", "uint32-le", [1, 3], [0, 1, 2]),
  };
  const regionIndices = meshBuilder.add("region", "uint32-le", [1], [0]);
  const boundaryIndices = [0, 1, 2, 3].map((index) =>
    meshBuilder.add(`boundary-${index}`, "uint32-le", [1], [index]),
  );
  const meshFinished = await meshBuilder.finish("chunks/mesh-analysis.bin");
  chunks.set(meshFinished.descriptor.path, meshFinished.payload);

  const renderMeshBuilder = new TestChunkBuilder();
  const encoded = [
    -1, -1, -1,
    1, -1, -1,
    -1, 1, -1,
    -1, -1, 1,
  ];
  const surfaceGeometry = {
    source: "oriented exterior tetrahedron faces",
    global_node_indices: renderMeshBuilder.add("surface-global", "uint32-le", [4], [0, 1, 2, 3]),
    coordinates: renderMeshBuilder.add("surface-coordinates", "float32-le", [4, 3], encoded),
    triangles: renderMeshBuilder.add("surface-triangles", "uint32-le", [4, 3], flatten(surface)),
  };
  const cutGeometry = {
    id: "centre-y",
    axis: "y" as const,
    position_m: 0,
    tolerance_m: 1e-15,
    source: "conformal-tetrahedron-faces-on-plane" as const,
    global_node_indices: renderMeshBuilder.add("cut-global", "uint32-le", [3], [0, 1, 3]),
    coordinates: renderMeshBuilder.add("cut-coordinates", "float32-le", [3, 3], [-1, -1, -1, 1, -1, -1, -1, -1, 1]),
    triangles: renderMeshBuilder.add("cut-triangles", "uint32-le", [1, 3], [0, 1, 2]),
    supported_association: "node-first-order" as const,
  };
  const renderMeshFinished = await renderMeshBuilder.finish("chunks/mesh-render.bin");
  chunks.set(renderMeshFinished.descriptor.path, renderMeshFinished.payload);

  const states: Direct3DBundleIndex["states"] = [];
  const analysisValues: Record<string, Record<string, number[]>> = {};
  const stateContract: [string, number][] = [
    ["equilibrium", 0],
    ["forward-0p1V", 0.1],
  ];
  for (const [stateIndex, [id, bias]] of stateContract.entries()) {
    const analysisBuilder = new TestChunkBuilder();
    const renderBuilder = new TestChunkBuilder();
    const stateValues: Record<string, number[]> = {};
    const fields: Record<string, Direct3DBundleIndex["states"][number]["fields"][string]> = {};
    for (const [fieldIndex, [key, contract]] of Object.entries(FIELD_CONTRACT).entries()) {
      const count = contract.association === "node" ? 4 : 6;
      const shape = contract.components.length === 1 ? [count] : [count, 3];
      const values = Array.from(
        { length: shape.reduce((left, right) => left * right, 1) },
        (_, index) => stateIndex * 100 + fieldIndex * 10 + index * 0.1 + 1.123456789,
      );
      stateValues[key] = values;
      const analysis = analysisBuilder.add(key, "float64-le", shape, values);
      let render = null;
      if (contract.association === "node") {
        const combined = [...values, values[0]!, values[1]!, values[3]!];
        const error = float32Error(combined);
        const surfaceValues = error.converted.slice(0, 4);
        const cutValues = [error.converted[4]!, error.converted[5]!, error.converted[6]!];
        render = {
          chunk_path: "",
          surface: renderBuilder.add(`${key}-surface`, "float32-le", [4], surfaceValues),
          cut_planes: {
            "centre-y": renderBuilder.add(`${key}-cut`, "float32-le", [3], cutValues),
          },
          conversion: {
            value_type: "float32-le" as const,
            maximum_abs_reconstruction_error: error.maximumAbs,
            maximum_floor_relative_reconstruction_error: error.maximumRelative,
            relative_floor: 1e-30,
            relative_threshold: 2e-7,
            analysis_values_authoritative: true as const,
          },
        };
      }
      const componentValues = contract.components.map((_, component) =>
        values.filter((_value, index) => index % contract.components.length === component),
      );
      fields[key] = {
        name: key.replaceAll("_", " "),
        symbol: key,
        association: contract.association as Direct3DFieldAssociation,
        topology_reference: contract.topologyReference,
        component_names: contract.components,
        unit: contract.unit,
        basis_order: contract.basisOrder,
        analysis,
        component_min: componentValues.map((component) => Math.min(...component)),
        component_max: componentValues.map((component) => Math.max(...component)),
        source_operation: "synthetic browser contract fixture",
        orientation: contract.association === "node" ? "scalar" : "declared topology",
        display_transform: key === "electron_density" || key === "hole_density" ? "log10" : "linear",
        render,
      };
    }
    const analysisFinished = await analysisBuilder.finish(`states/${id}.analysis.bin`);
    const renderFinished = await renderBuilder.finish(`states/${id}.render.bin`);
    chunks.set(analysisFinished.descriptor.path, analysisFinished.payload);
    chunks.set(renderFinished.descriptor.path, renderFinished.payload);
    Object.values(fields).forEach((field) => {
      if (field.render !== null) field.render.chunk_path = renderFinished.descriptor.path;
    });
    states.push({
      id,
      bias: { anode_v: bias as number, cathode_v: 0, anode_minus_cathode_v: bias as number },
      solver: { status: "converged", precision: "extended" },
      analysis_chunk: analysisFinished.descriptor,
      render_chunk: renderFinished.descriptor,
      fields,
      terminals: { anode: {}, cathode: {} },
      diagnostics: {},
    });
    analysisValues[id] = stateValues;
  }

  const boundaries = [0, 1, 2, 3].map((boundary) => ({
    id: `boundary-${boundary}`,
    name: `Boundary ${boundary}`,
    dimension: 2,
    physical_tag: boundary + 1,
    topology: "triangles",
    topology_reference: "mesh.arrays.surface_triangles",
    indices: boundaryIndices[boundary]!,
    meaning: "synthetic boundary",
  }));
  const index: Direct3DBundleIndex = {
    schema_version: "field-bundle-index/v0",
    benchmark: { id: "direct-3d-viewer-fixture", schema_version: "fixture/v0", sha256: "0".repeat(64) },
    provenance: {
      producer: "physics-visualisations",
      canonical_command: "generated in direct3dTestFixture.ts",
      solver: { name: "synthetic fixture", version: "0" },
      mesh_generator: { name: "synthetic fixture" },
      sources: {},
      unit_conversions: [{}, {}, {}, {}],
    },
    model: { dimension: 3 },
    mesh: {
      dimension: 3,
      coordinate_unit: "m",
      axes: ["x", "y", "z"],
      counts: { nodes: 4, edges: 6, tetrahedra: 1, element_edges: 6, surface_triangles: 4, interface_triangles: 1 },
      analysis_chunk: meshFinished.descriptor,
      arrays: meshArrays,
      regions: [{ id: "bulk", name: "Bulk", dimension: 3, physical_tag: 1, topology: "tetrahedra", topology_reference: "mesh.arrays.tetrahedra", indices: regionIndices, meaning: "synthetic bulk" }],
      boundaries,
      contacts: [{ id: "anode" }, { id: "cathode" }],
      orientation: { tetrahedra: "positive" },
      source: { mesh: "synthetic fixture" },
      render_geometry: {
        chunk: renderMeshFinished.descriptor,
        surface: surfaceGeometry,
        cut_planes: [cutGeometry],
        coordinate_encoding: {
          formula: "encoded=(coordinate-origin_m)/scale_m",
          origin_m: [0.5e-6, 0.5e-6, 0.5e-6],
          scale_m: [0.5e-6, 0.5e-6, 0.5e-6],
          value_type: "float32-le",
          maximum_abs_reconstruction_error_m: 0,
          threshold_m: 1e-12,
        },
        analysis_values_authoritative: true,
      },
    },
    states,
    validation: {
      status: "accepted",
      claim_level: "mesh-refined-3d-symmetry",
      report_path: "validation-report.json",
      report_sha256: "1".repeat(64),
      gates: [{ id: "synthetic-browser-contract", passed: true }],
      warnings: [],
    },
    content: { hash_algorithm: "sha256", chunk_count: 6, range_requests_supported: true, index_contains_raw_arrays: false },
    limitations: ["tiny synthetic viewer contract fixture; not physics evidence"],
  };
  return { index, chunks, analysisValues };
}

export function fixtureFetcher(
  fixture: Direct3DTestFixture,
  requests: string[] = [],
): (input: RequestInfo | URL, init?: RequestInit) => Promise<Response> {
  return async (input, init) => {
    const url = new URL(input instanceof Request ? input.url : input.toString());
    requests.push(`${url.pathname}${url.search}`);
    if (url.pathname.endsWith("/index.json")) {
      return Response.json(fixture.index);
    }
    const entry = [...fixture.chunks.entries()].find(([path]) => url.pathname.endsWith(`/${path}`));
    if (entry === undefined) return new Response("not found", { status: 404 });
    const range = new Headers(init?.headers).get("Range");
    if (range !== `bytes=0-${entry[1].byteLength - 1}`) {
      return new Response("missing whole-chunk range", { status: 416 });
    }
    return new Response(entry[1].slice().buffer, {
      status: 206,
      headers: {
        "Content-Type": "application/octet-stream",
        "Content-Range": `bytes 0-${entry[1].byteLength - 1}/${entry[1].byteLength}`,
      },
    });
  };
}

export async function rehashChunk(
  fixture: Direct3DTestFixture,
  descriptor: BinaryChunkDescriptor,
): Promise<void> {
  descriptor.sha256 = await sha256(fixture.chunks.get(descriptor.path)!);
}
