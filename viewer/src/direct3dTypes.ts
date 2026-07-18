import type { DisplayTransform } from "./types";

export const DIRECT_3D_NODE_FIELD_KEYS = [
  "electron_density",
  "hole_density",
  "net_doping",
  "charge_density",
  "potential",
  "srh_recombination_rate",
] as const;

export const DIRECT_3D_VECTOR_FIELD_KEYS = [
  "electric_field",
  "total_current_density",
] as const;

export type Direct3DNodeFieldKey = (typeof DIRECT_3D_NODE_FIELD_KEYS)[number];
export type Direct3DVectorFieldKey = (typeof DIRECT_3D_VECTOR_FIELD_KEYS)[number];
export type Direct3DVectorComponent = "x" | "y" | "z" | "magnitude";
export type Direct3DFieldAssociation =
  | "node"
  | "edge"
  | "element-edge"
  | "face"
  | "cell";
export type Direct3DDType = "float64-le" | "float32-le" | "uint32-le";

export interface BinaryChunkDescriptor {
  path: string;
  sha256: string;
  byte_length: number;
  media_type: "application/octet-stream";
}

export interface BinaryArrayDescriptor {
  chunk_path: string;
  byte_offset: number;
  byte_length: number;
  dtype: Direct3DDType;
  shape: number[];
  order: "C";
}

export interface Direct3DRenderGeometryDescriptor {
  source: string;
  global_node_indices: BinaryArrayDescriptor;
  coordinates: BinaryArrayDescriptor;
  triangles: BinaryArrayDescriptor;
}

export interface Direct3DCutGeometryDescriptor
  extends Direct3DRenderGeometryDescriptor {
  id: string;
  axis: "x" | "y" | "z";
  position_m: number;
  tolerance_m: number;
  source: "conformal-tetrahedron-faces-on-plane";
  supported_association: "node-first-order";
}

export interface Direct3DRenderConversion {
  value_type: "float32-le";
  maximum_abs_reconstruction_error: number;
  maximum_floor_relative_reconstruction_error: number;
  relative_floor: number;
  relative_threshold: number;
  analysis_values_authoritative: true;
}

export interface Direct3DFieldDescriptor {
  name: string;
  symbol: string;
  association: Direct3DFieldAssociation;
  topology_reference: string;
  component_names: string[];
  unit: string;
  basis_order: number;
  analysis: BinaryArrayDescriptor;
  component_min: number[];
  component_max: number[];
  source_operation: string;
  orientation: string;
  display_transform: DisplayTransform;
  render: {
    chunk_path: string;
    surface: BinaryArrayDescriptor;
    cut_planes: Record<string, BinaryArrayDescriptor>;
    conversion: Direct3DRenderConversion;
  } | null;
}

export interface Direct3DStateDescriptor {
  id: string;
  bias: {
    anode_v: number;
    cathode_v: number;
    anode_minus_cathode_v: number;
  };
  solver: Record<string, unknown>;
  analysis_chunk: BinaryChunkDescriptor;
  render_chunk: BinaryChunkDescriptor;
  fields: Record<string, Direct3DFieldDescriptor>;
  terminals: Record<string, unknown>;
  diagnostics: Record<string, unknown>;
}

export interface Direct3DBundleIndex {
  schema_version: "field-bundle-index/v0";
  benchmark: { id: string; schema_version: string; sha256: string };
  provenance: {
    producer: "physics-visualisations";
    canonical_command: string;
    solver: Record<string, unknown>;
    mesh_generator: Record<string, unknown>;
    sources: Record<string, unknown>;
    unit_conversions: Record<string, unknown>[];
  };
  model: Record<string, unknown>;
  mesh: {
    dimension: 3;
    coordinate_unit: "m";
    axes: ["x", "y", "z"];
    counts: {
      nodes: number;
      edges: number;
      tetrahedra: number;
      element_edges: number;
      surface_triangles: number;
      interface_triangles: number;
    };
    analysis_chunk: BinaryChunkDescriptor;
    arrays: Record<string, BinaryArrayDescriptor>;
    regions: Record<string, unknown>[];
    boundaries: Record<string, unknown>[];
    contacts: Record<string, unknown>[];
    orientation: Record<string, unknown>;
    source: Record<string, unknown>;
    render_geometry: {
      chunk: BinaryChunkDescriptor;
      surface: Direct3DRenderGeometryDescriptor;
      cut_planes: Direct3DCutGeometryDescriptor[];
      coordinate_encoding: {
        formula: "encoded=(coordinate-origin_m)/scale_m";
        origin_m: [number, number, number];
        scale_m: [number, number, number];
        value_type: "float32-le";
        maximum_abs_reconstruction_error_m: number;
        threshold_m: number;
      };
      analysis_values_authoritative: true;
    };
  };
  states: Direct3DStateDescriptor[];
  validation: {
    status: "accepted";
    claim_level: "mesh-refined-3d-symmetry";
    report_path: string;
    report_sha256: string;
    gates: { id?: string; passed: true; [key: string]: unknown }[];
    warnings: string[];
  };
  content: {
    hash_algorithm: "sha256";
    chunk_count: number;
    range_requests_supported: true;
    index_contains_raw_arrays: false;
  };
  limitations: string[];
}

export interface LoadedDirect3DGeometry {
  id: "surface" | string;
  label: string;
  source: string;
  globalNodeIndices: Uint32Array;
  encodedCoordinates: Float32Array;
  triangles: Uint32Array;
}

export interface LoadedDirect3DMesh {
  nodes: Float64Array;
  edges: Uint32Array;
  tetrahedra: Uint32Array;
  elementEdges: Uint32Array;
  surface: LoadedDirect3DGeometry;
  cutPlanes: LoadedDirect3DGeometry[];
  coordinateEncoding: Direct3DBundleIndex["mesh"]["render_geometry"]["coordinate_encoding"];
}

export interface LoadedDirect3DNodeField {
  key: Direct3DNodeFieldKey;
  descriptor: Direct3DFieldDescriptor;
  analysisValues: Float64Array;
  surfaceValues: Float32Array;
  cutPlaneValues: Record<string, Float32Array>;
}

export interface LoadedDirect3DVectorField {
  key: Direct3DVectorFieldKey;
  descriptor: Direct3DFieldDescriptor;
  analysisValues: Float64Array;
}

export interface LoadedDirect3DState {
  descriptor: Direct3DStateDescriptor;
  nodeFields: Record<Direct3DNodeFieldKey, LoadedDirect3DNodeField>;
  vectorFields: Record<Direct3DVectorFieldKey, LoadedDirect3DVectorField>;
}

export interface Direct3DProbeResult {
  stateId: string;
  fieldKey: Direct3DNodeFieldKey;
  association: "node";
  basisOrder: 1;
  globalNodeIndex: number;
  coordinateM: [number, number, number];
  value: number;
  unit: string;
  sourceDtype: "float64-le";
}

export interface Direct3DVectorProbeResult {
  stateId: string;
  fieldKey: Direct3DVectorFieldKey;
  association: "element-edge";
  basisOrder: 0;
  elementEdgeIndex: number;
  tetrahedronIndex: number;
  localEdgeIndex: number;
  globalEdgeIndex: number;
  edgeNodeIndices: [number, number];
  coordinateM: [number, number, number];
  vector: [number, number, number];
  component: Direct3DVectorComponent;
  value: number;
  unit: string;
  sourceDtype: "float64-le";
  sourceOperation: string;
  orientation: string;
}
