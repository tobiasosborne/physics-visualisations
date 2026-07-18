import type {
  DisplayTransform,
  Field,
  FieldAssociation,
  FieldBundle,
  FieldKey,
  ProbeResult,
  ProfileSample,
  SolverState,
  TerminalSample,
} from "./types";
import { FIELD_KEYS } from "./types";

interface FieldContract {
  association: FieldAssociation;
  unit: string;
  basisOrder: 0 | 1;
  transform: DisplayTransform;
  positive?: boolean;
}

export const SWEEP_STATE_CONTRACT = [
  ["reverse-0p5V", -0.5],
  ["reverse-0p4V", -0.4],
  ["reverse-0p3V", -0.3],
  ["reverse-0p2V", -0.2],
  ["reverse-0p1V", -0.1],
  ["equilibrium", 0.0],
  ["forward-0p1V", 0.1],
  ["forward-0p2V", 0.2],
  ["forward-0p3V", 0.3],
  ["forward-0p4V", 0.4],
  ["forward-0p5V", 0.5],
] as const;

export const FIELD_CONTRACTS: Record<FieldKey, FieldContract> = {
  electron_density: {
    association: "node",
    unit: "m^-3",
    basisOrder: 1,
    transform: "log10",
    positive: true,
  },
  hole_density: {
    association: "node",
    unit: "m^-3",
    basisOrder: 1,
    transform: "log10",
    positive: true,
  },
  net_doping: {
    association: "node",
    unit: "m^-3",
    basisOrder: 1,
    transform: "signed-log10",
  },
  charge_density: {
    association: "node",
    unit: "C/m^3",
    basisOrder: 1,
    transform: "signed-log10",
  },
  potential: {
    association: "node",
    unit: "V",
    basisOrder: 1,
    transform: "linear",
  },
  srh_recombination_rate: {
    association: "node",
    unit: "m^-3*s^-1",
    basisOrder: 1,
    transform: "signed-log10",
  },
  electric_field: {
    association: "edge",
    unit: "V/m",
    basisOrder: 0,
    transform: "signed-log10",
  },
  electron_current_density: {
    association: "edge",
    unit: "A/m^2",
    basisOrder: 0,
    transform: "signed-log10",
  },
  hole_current_density: {
    association: "edge",
    unit: "A/m^2",
    basisOrder: 0,
    transform: "signed-log10",
  },
  total_current_density: {
    association: "edge",
    unit: "A/m^2",
    basisOrder: 0,
    transform: "signed-log10",
  },
};

function object(value: unknown, name: string): Record<string, unknown> {
  if (typeof value !== "object" || value === null || Array.isArray(value)) {
    throw new Error(`${name} must be an object`);
  }
  return value as Record<string, unknown>;
}

function finiteNumber(value: unknown, name: string): number {
  if (typeof value !== "number" || !Number.isFinite(value)) {
    throw new Error(`${name} must be a finite number`);
  }
  return value;
}

function assertMesh(mesh: Record<string, unknown>): void {
  if (
    mesh.dimension !== 1 ||
    mesh.coordinate_unit !== "m" ||
    !Array.isArray(mesh.nodes) ||
    !Array.isArray(mesh.elements) ||
    mesh.nodes.length < 3 ||
    mesh.elements.length !== mesh.nodes.length - 1
  ) {
    throw new Error("viewer requires a contiguous one-dimensional SI mesh");
  }

  let previousX = -Infinity;
  mesh.nodes.forEach((rawNode, index) => {
    if (!Array.isArray(rawNode) || rawNode.length !== 3) {
      throw new Error(`mesh node ${index} is not a three-component coordinate`);
    }
    const x = finiteNumber(rawNode[0], `mesh node ${index} x`);
    finiteNumber(rawNode[1], `mesh node ${index} y`);
    finiteNumber(rawNode[2], `mesh node ${index} z`);
    if (x <= previousX) throw new Error("mesh x coordinates are not strictly increasing");
    previousX = x;
  });

  mesh.elements.forEach((rawElement, index) => {
    if (
      !Array.isArray(rawElement) ||
      rawElement.length !== 2 ||
      rawElement[0] !== index ||
      rawElement[1] !== index + 1
    ) {
      throw new Error("viewer requires ordered +x line elements");
    }
  });
}

function assertField(
  field: Field,
  key: FieldKey,
  nodeCount: number,
  edgeCount: number,
): void {
  const contract = FIELD_CONTRACTS[key];
  if (
    field.association !== contract.association ||
    field.unit !== contract.unit ||
    field.basis_order !== contract.basisOrder ||
    field.value_type !== "float64" ||
    field.display_transform !== contract.transform
  ) {
    throw new Error(`${key} metadata violates the viewer contract`);
  }
  const expectedCount = field.association === "node" ? nodeCount : edgeCount;
  if (!Array.isArray(field.values) || field.values.length !== expectedCount) {
    throw new Error(`${key} does not match its ${field.association} association`);
  }
  if (!field.values.every((value) => Number.isFinite(value))) {
    throw new Error(`${key} contains non-finite values`);
  }
  if (contract.positive && !field.values.every((value) => value > 0)) {
    throw new Error(`${key} contains non-positive values for a log10 field`);
  }
  const actualMin = Math.min(...field.values);
  const actualMax = Math.max(...field.values);
  if (field.min !== actualMin || field.max !== actualMax) {
    throw new Error(`${key} extrema do not match its raw values`);
  }
}

function assertTerminal(state: SolverState, contact: "anode" | "cathode"): void {
  const terminal = state.terminals[contact];
  finiteNumber(
    terminal.electron_current_density_a_per_m2,
    `${state.id} ${contact} electron current`,
  );
  finiteNumber(
    terminal.hole_current_density_a_per_m2,
    `${state.id} ${contact} hole current`,
  );
  finiteNumber(
    terminal.total_current_density_a_per_m2,
    `${state.id} ${contact} total current`,
  );
  if (terminal.outward_normal_sign !== -1 && terminal.outward_normal_sign !== 1) {
    throw new Error(`${state.id} ${contact} has an invalid outward-normal sign`);
  }
}

export function parseFieldBundle(input: unknown): FieldBundle {
  const bundle = object(input, "bundle");
  if (
    bundle.schema_version !== "field-bundle/v0" &&
    bundle.schema_version !== "field-bundle-sweep/v0"
  ) {
    throw new Error("unsupported field-bundle schema");
  }

  const validation = object(bundle.validation, "validation");
  if (validation.status !== "accepted") {
    throw new Error(`bundle validation status is ${String(validation.status)}`);
  }
  if (!Array.isArray(validation.gates) || validation.gates.length === 0) {
    throw new Error("accepted bundle has no numeric gates");
  }
  if (validation.gates.some((gate) => object(gate, "gate").passed !== true)) {
    throw new Error("accepted bundle contains a failed numeric gate");
  }

  const mesh = object(bundle.mesh, "mesh");
  assertMesh(mesh);
  if (!Array.isArray(bundle.states) || bundle.states.length < 2) {
    throw new Error("viewer requires at least two approved solved states");
  }

  const parsed = input as FieldBundle;
  const stateIds = new Set<string>();
  for (const state of parsed.states) {
    if (typeof state.id !== "string" || stateIds.has(state.id)) {
      throw new Error("bundle state identities must be unique strings");
    }
    stateIds.add(state.id);
    if (!state.solver.converged) {
      throw new Error(`state ${state.id} is not converged`);
    }
    finiteNumber(state.bias.anode_v, `${state.id} anode bias`);
    finiteNumber(state.bias.cathode_v, `${state.id} cathode bias`);
    finiteNumber(state.bias.anode_minus_cathode_v, `${state.id} terminal bias`);
    if (
      state.bias.anode_v - state.bias.cathode_v !==
      state.bias.anode_minus_cathode_v
    ) {
      throw new Error(`state ${state.id} has inconsistent terminal bias`);
    }
    for (const key of FIELD_KEYS) {
      const field = state.fields[key];
      if (field === undefined) throw new Error(`state ${state.id} is missing ${key}`);
      assertField(field, key, parsed.mesh.nodes.length, parsed.mesh.elements.length);
    }
    assertTerminal(state, "anode");
    assertTerminal(state, "cathode");
  }
  if (parsed.schema_version === "field-bundle-sweep/v0") {
    if (
      parsed.benchmark.id !== "pn-junction-1d-dc-sweep-v0" ||
      parsed.benchmark.schema_version !== "dc-sweep-spec/v0"
    ) {
      throw new Error("sweep benchmark identity violates the viewer contract");
    }
    const observed = parsed.states.map(
      (state) => [state.id, state.bias.anode_minus_cathode_v] as const,
    );
    if (
      observed.length !== SWEEP_STATE_CONTRACT.length ||
      observed.some(
        (state, index) =>
          state[0] !== SWEEP_STATE_CONTRACT[index]![0] ||
          state[1] !== SWEEP_STATE_CONTRACT[index]![1],
      )
    ) {
      throw new Error("sweep state contract excludes missing or out-of-envelope bias");
    }
    const study = parsed.provenance.accepted_study;
    if (
      study?.id !== "pn-junction-1d-dc-study-v1" ||
      study.mesh_level !== "fine" ||
      !/^[a-f0-9]{64}$/.test(study.mesh_sha256)
    ) {
      throw new Error("sweep accepted-study provenance is missing or malformed");
    }
  }
  if (!stateIds.has(parsed.display.default_state)) {
    throw new Error("display default state is not present in the solved states");
  }
  if (
    parsed.display.geometry !== "symmetry-extrusion" ||
    parsed.display.label !== "symmetry extrusion"
  ) {
    throw new Error("derived geometry is not truthfully labelled");
  }
  return parsed;
}

export function stateById(bundle: FieldBundle, stateId: string): SolverState {
  const state = bundle.states.find((candidate) => candidate.id === stateId);
  if (state === undefined) throw new Error(`unknown state ${stateId}`);
  return state;
}

function fieldByKey(
  bundle: FieldBundle,
  stateId: string,
  fieldKey: FieldKey,
): Field {
  return stateById(bundle, stateId).fields[fieldKey];
}

function containingElement(bundle: FieldBundle, xM: number): number {
  const x = bundle.mesh.nodes.map((node) => node[0]);
  if (xM <= x[0]!) return 0;
  if (xM >= x[x.length - 1]!) return bundle.mesh.elements.length - 1;
  let low = 0;
  let high = x.length - 1;
  while (high - low > 1) {
    const middle = Math.floor((low + high) / 2);
    if (x[middle]! <= xM) low = middle;
    else high = middle;
  }
  return low;
}

export function probeField(
  bundle: FieldBundle,
  stateId: string,
  fieldKey: FieldKey,
  requestedXM: number,
): ProbeResult {
  const field = fieldByKey(bundle, stateId, fieldKey);
  const firstX = bundle.mesh.nodes[0]![0];
  const lastX = bundle.mesh.nodes[bundle.mesh.nodes.length - 1]![0];
  const xM = Math.min(lastX, Math.max(firstX, requestedXM));
  const elementIndex = containingElement(bundle, xM);
  const [node0, node1] = bundle.mesh.elements[elementIndex]!;
  const x0 = bundle.mesh.nodes[node0]![0];
  const x1 = bundle.mesh.nodes[node1]![0];

  if (field.association === "edge") {
    return {
      association: "edge",
      value: field.values[elementIndex]!,
      sampleIndex: elementIndex,
      xM,
      intervalM: [x0, x1],
    };
  }

  if (xM <= firstX) {
    return {
      association: "node",
      value: field.values[0]!,
      sampleIndex: 0,
      xM,
      intervalM: [firstX, firstX],
    };
  }
  if (xM >= lastX) {
    const lastIndex = field.values.length - 1;
    return {
      association: "node",
      value: field.values[lastIndex]!,
      sampleIndex: lastIndex,
      xM,
      intervalM: [lastX, lastX],
    };
  }
  const fraction = (xM - x0) / (x1 - x0);
  return {
    association: "node",
    value: field.values[node0]! * (1 - fraction) + field.values[node1]! * fraction,
    sampleIndex: node0,
    xM,
    intervalM: [x0, x1],
  };
}

export function interpolateNodeField(
  bundle: FieldBundle,
  stateId: string,
  fieldName: string,
  xM: number,
): number {
  if (!FIELD_KEYS.includes(fieldName as FieldKey)) {
    throw new Error(`unknown field ${fieldName}`);
  }
  const key = fieldName as FieldKey;
  if (fieldByKey(bundle, stateId, key).association !== "node") {
    throw new Error(`${fieldName} is not a node-associated field`);
  }
  return probeField(bundle, stateId, key, xM).value;
}

export function profileSamples(
  bundle: FieldBundle,
  stateId: string,
  fieldKey: FieldKey,
): ProfileSample[] {
  const field = fieldByKey(bundle, stateId, fieldKey);
  if (field.association === "node") {
    return field.values.map((value, index) => ({
      xM: bundle.mesh.nodes[index]![0],
      value,
    }));
  }
  return field.values.map((value, index) => {
    const [node0, node1] = bundle.mesh.elements[index]!;
    return {
      xM: (bundle.mesh.nodes[node0]![0] + bundle.mesh.nodes[node1]![0]) / 2,
      value,
    };
  });
}

export function terminalSamples(bundle: FieldBundle): TerminalSample[] {
  return bundle.states.map((state) => ({
    stateId: state.id,
    biasV: state.bias.anode_minus_cathode_v,
    anodeCurrentDensity: state.terminals.anode.total_current_density_a_per_m2,
    cathodeCurrentDensity: state.terminals.cathode.total_current_density_a_per_m2,
  }));
}

export function formatScientific(value: number, unit: string): string {
  return `${value.toExponential(6)} ${unit}`;
}
