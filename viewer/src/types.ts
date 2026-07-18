export type FieldAssociation = "node" | "edge";
export type DisplayTransform = "linear" | "log10" | "signed-log10";

export const FIELD_KEYS = [
  "electron_density",
  "hole_density",
  "net_doping",
  "charge_density",
  "potential",
  "srh_recombination_rate",
  "electric_field",
  "electron_current_density",
  "hole_current_density",
  "total_current_density",
] as const;

export type FieldKey = (typeof FIELD_KEYS)[number];

export interface Field {
  name: string;
  symbol: string;
  association: FieldAssociation;
  unit: string;
  basis_order: number;
  value_type: "float64";
  values: number[];
  min: number;
  max: number;
  display_transform: DisplayTransform;
}

export interface Terminal {
  electron_current_density_a_per_m2: number;
  hole_current_density_a_per_m2: number;
  total_current_density_a_per_m2: number;
  outward_normal_sign: -1 | 1;
}

export interface SolverState {
  id: string;
  bias: {
    anode_v: number;
    cathode_v: number;
    anode_minus_cathode_v: number;
  };
  solver: {
    converged: boolean;
    final_relative_error: number;
    iteration_count: number;
  };
  fields: Record<FieldKey, Field>;
  terminals: {
    anode: Terminal;
    cathode: Terminal;
  };
}

export interface FieldBundle {
  schema_version: "field-bundle/v0" | "field-bundle-sweep/v0";
  benchmark: { id: string; schema_version?: string; sha256: string };
  provenance: {
    solver: { name: "DEVSIM"; version: string; numeric_precision: "extended" };
    accepted_study?: {
      id: string;
      sha256: string;
      result_sha256: string;
      report_sha256: string;
      mesh_level: string;
      mesh_sha256: string;
    };
  };
  mesh: {
    dimension: 1;
    coordinate_unit: "m";
    nodes: [number, number, number][];
    elements: [number, number][];
  };
  states: SolverState[];
  validation: {
    status: "pending" | "accepted" | "rejected";
    gates: { id: string; passed: boolean }[];
    warnings: string[];
  };
  display: {
    geometry: "symmetry-extrusion";
    label: "symmetry extrusion";
    default_state: string;
    default_field: "electron_density";
    extrusion_size_m: [number, number];
  };
}

export interface ProbeResult {
  association: FieldAssociation;
  value: number;
  sampleIndex: number;
  xM: number;
  intervalM: [number, number];
}

export interface ProfileSample {
  xM: number;
  value: number;
}

export interface TerminalSample {
  stateId: string;
  biasV: number;
  anodeCurrentDensity: number;
  cathodeCurrentDensity: number;
}
