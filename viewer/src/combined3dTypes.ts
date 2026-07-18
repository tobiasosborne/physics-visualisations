import type {
  Direct3DBundleIndex,
  LoadedDirect3DMesh,
  LoadedDirect3DState,
} from "./direct3dTypes";

export interface CombinedArtifactReference {
  path: string;
  sha256: string;
  byte_length: number;
  media_type: "application/json";
  schema_version: string;
  artifact_id: string;
  validation_status: "accepted";
  claim_level: string;
}

export interface CombinedStateMapping {
  id: string;
  bias: {
    anode_v: number;
    cathode_v: number;
    anode_minus_cathode_v: number;
  };
  semiconductor_state_id: string;
  transfer_selected_state_id: string;
  magnetics_state_id: string;
}

export interface CombinedFieldCatalogEntry {
  key: string;
  domain: "semiconductor" | "current-transfer" | "magnetics";
  source_artifact: "semiconductor" | "current_transfer" | "magnetics";
  source_state_id: string;
  source_metadata_pointer: string;
  meaning: string;
  association: string;
  topology_reference: string;
  topology_sha256: string;
  component_names: string[];
  unit: string;
  basis_family: string | null;
  basis_order: number;
  value_type: string;
  data_sha256: string;
}

export interface CombinedFieldBundleIndex {
  $schema: string;
  schema_version: "combined-field-bundle-index/v0";
  id: string;
  composition: {
    producer: "physics-visualisations";
    canonical_command: string;
    hash_algorithm: "sha256";
    operation: "content-addressed-reference-composition-only";
  };
  artifacts: {
    semiconductor: CombinedArtifactReference;
    current_transfer: CombinedArtifactReference;
    magnetics: CombinedArtifactReference;
  };
  coordinate_frames: Record<string, unknown>;
  states: CombinedStateMapping[];
  field_catalog: CombinedFieldCatalogEntry[];
  loading_policy: {
    load_indexes_before_binary_data: true;
    verify_sha256_before_use: true;
    state_data_lazy: true;
    analysis_values_authoritative: true;
    renderer_may_repair_data: false;
  };
  validation: {
    status: "accepted";
    claim_level: "content-integrity-and-state-linkage";
    gates: { id: string; passed: true }[];
    warnings: string[];
  };
  limitations: string[];
}

export interface JsonArtifactReference {
  path: string;
  sha256: string;
}

export interface MagneticsFieldDescriptor {
  name: string;
  meaning: string;
  association:
    | "Nedelec-Hcurl-grid-function"
    | "Raviart-Thomas-Hdiv-grid-function";
  topology_reference: string;
  component_names: ["x", "y", "z"];
  unit: "T*m" | "T";
  basis_family: "Nedelec" | "Raviart-Thomas";
  basis_order: number;
  value_type: "float64";
  analysis: JsonArtifactReference;
  source_operation: string;
  orientation: string;
}

export interface MagneticsStateDescriptor {
  id: string;
  semiconductor_state_id: string;
  bias: CombinedStateMapping["bias"];
  fields: {
    magnetic_vector_potential: MagneticsFieldDescriptor;
    magnetic_flux_density: MagneticsFieldDescriptor;
  };
}

export interface MagneticsBundleIndex {
  $schema: string;
  schema_version: "magnetics-field-bundle-index/v0";
  benchmark: { id: string; path: string; sha256: string };
  provenance: {
    producer: "physics-visualisations";
    canonical_command: string;
    solver: {
      name: "MFEM";
      version: "4.9";
      source_revision: string;
      finite_element_library: "MFEM/Hypre";
    };
    environment: JsonArtifactReference;
    hash_algorithm: "sha256";
  };
  source: Record<string, unknown>;
  coordinate_frame: Record<string, unknown>;
  mesh: {
    coordinate_unit: "m";
    artifact: JsonArtifactReference;
    topology: string;
    dimension: 3;
  };
  states: MagneticsStateDescriptor[];
  validation: {
    status: "accepted";
    claim_level: "closed-circuit-diode-self-field";
    report: JsonArtifactReference;
    gates: { id: string; passed: true; [key: string]: unknown }[];
    warnings: string[];
  };
  limitations: string[];
}

export interface LoadedCombinedState {
  mapping: CombinedStateMapping;
  semiconductorMesh: LoadedDirect3DMesh;
  semiconductorState: LoadedDirect3DState;
}

export interface LoadedCombinedIndexes {
  combined: CombinedFieldBundleIndex;
  semiconductor: Direct3DBundleIndex;
  transfer: Record<string, unknown>;
  magnetics: MagneticsBundleIndex;
}
