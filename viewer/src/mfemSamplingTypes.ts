export type SamplingDType = "float64" | "float32" | "uint32";

export interface SamplingArtifact {
  path: string;
  sha256: string;
  byte_length: number;
  media_type: string;
}

export interface SamplingArrayArtifact extends SamplingArtifact {
  media_type: "application/octet-stream";
  dtype: SamplingDType;
  byte_order: "little-endian";
  shape: number[];
  association: "node" | "cell";
  unit: "m" | "1" | "T*m" | "T";
}

export interface SamplingSourceField {
  artifact: SamplingArtifact;
  unit: "T*m" | "T";
  association: "Nedelec-Hcurl-grid-function" | "Raviart-Thomas-Hdiv-grid-function";
  basis_family: "Nedelec" | "Raviart-Thomas";
  basis_order: number;
  value_type: "float64";
  component_names: ["x", "y", "z"];
  topology_sha256: string;
}

export interface SamplingDerivedField {
  name: "magnetic_vector_potential" | "magnetic_flux_density";
  meaning: string;
  unit: "T*m" | "T";
  source_association: SamplingSourceField["association"];
  source_basis_family: SamplingSourceField["basis_family"];
  source_basis_order: number;
  browser_association: "cell";
  component_names: ["x", "y", "z"];
  sample_operation: "MFEM-GridFunction-GetVectorValue-at-reference-tetrahedron-barycentre";
  analysis: SamplingArrayArtifact;
  render: SamplingArrayArtifact;
  render_error: {
    metric: "max-abs-error-over-global-max-abs-analysis";
    observed: number;
    threshold: number;
    passed: true;
  };
  topology_sha256: string;
}

export interface MFEMViewerSamplingIndex {
  $schema: string;
  schema_version: "mfem-viewer-sampling-bundle/v0";
  id: string;
  status: "accepted-derived-browser-samples" | "synthetic-control-only";
  claim_level:
    | "sampling-and-float-conversion-integrity-only"
    | "no-physics-synthetic-sampling-control";
  contract: SamplingArtifact;
  source: {
    request: SamplingArtifact;
    combined_index: SamplingArtifact;
    magnetics_index: SamplingArtifact;
    magnetics_validation_report_sha256: string;
    current_transfer_report_sha256: string;
    current_field_sha256: string;
    state_id: string;
    topology_sha256: string;
  };
  state: {
    id: string;
    semiconductor_state_id: string;
    bias: { anode_v: number; cathode_v: number; anode_minus_cathode_v: number };
  };
  coordinate_frame: {
    id: "closed-circuit-cartesian";
    handedness: "right-handed";
    axes: ["x", "y", "z"];
    origin_m: [0, 0, 0];
    coordinate_unit: "m";
  };
  runtime: Record<string, unknown>;
  authoritative: {
    mesh: SamplingArtifact;
    magnetic_vector_potential: SamplingSourceField;
    magnetic_flux_density: SamplingSourceField;
    policy: "native-MFEM-mesh-and-GridFunctions-remain-authoritative";
  };
  browser_mesh: {
    dimension: 3;
    element: "tetrahedron";
    node_count: number;
    cell_count: number;
    positions_analysis: SamplingArrayArtifact;
    positions_render: SamplingArrayArtifact;
    tetrahedra: SamplingArrayArtifact;
    cell_attributes: SamplingArrayArtifact;
    cell_centers_analysis: SamplingArrayArtifact;
    render_error: {
      metric: "max-abs-m";
      observed: number;
      threshold: number;
      passed: true;
    };
  };
  fields: {
    magnetic_vector_potential: SamplingDerivedField;
    magnetic_flux_density: SamplingDerivedField;
  };
  loading_policy: Record<string, unknown>;
  rendering_policy: Record<string, unknown>;
  validation: {
    status: "accepted-derived" | "characterized-control";
    gates: { id: string; passed: true }[];
    observables: SamplingArtifact;
  };
  limitations: string[];
}

export interface LoadedMFEMViewerSampling {
  index: MFEMViewerSamplingIndex;
  positionsAnalysis: Float64Array;
  positionsRender: Float32Array;
  tetrahedra: Uint32Array;
  cellAttributes: Uint32Array;
  cellCentersAnalysis: Float64Array;
  vectorPotentialAnalysis: Float64Array;
  vectorPotentialRender: Float32Array;
  fluxDensityAnalysis: Float64Array;
  fluxDensityRender: Float32Array;
}

export type MagneticFieldKey = "magnetic_vector_potential" | "magnetic_flux_density";
export type MagneticComponent = "x" | "y" | "z" | "magnitude";
