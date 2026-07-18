import type {
  LoadedMFEMViewerSampling,
  MagneticComponent,
  MagneticFieldKey,
  MFEMViewerSamplingIndex,
  SamplingArrayArtifact,
  SamplingArtifact,
  SamplingDerivedField,
  SamplingDType,
  SamplingSourceField,
} from "./mfemSamplingTypes";

type FetchLike = (input: RequestInfo | URL, init?: RequestInit) => Promise<Response>;

export interface MFEMSamplingExpectedSource {
  combinedIndexSha256: string;
  combinedIndexByteLength: number;
  magneticsIndexSha256: string;
  magneticsIndexByteLength: number;
  magneticsValidationReportSha256: string;
  currentTransferReportSha256: string;
  currentFieldSha256: string;
  topologySha256: string;
  stateId: string;
  semiconductorStateId: string;
  bias: { anode_v: number; cathode_v: number; anode_minus_cathode_v: number };
  vectorPotential: {
    artifact: { path: string; sha256: string };
    unit: "T*m";
    association: "Nedelec-Hcurl-grid-function";
    basis_family: "Nedelec";
    basis_order: number;
    value_type: "float64";
    component_names: ["x", "y", "z"];
    topology_sha256: string;
  };
  fluxDensity: {
    artifact: { path: string; sha256: string };
    unit: "T";
    association: "Raviart-Thomas-Hdiv-grid-function";
    basis_family: "Raviart-Thomas";
    basis_order: number;
    value_type: "float64";
    component_names: ["x", "y", "z"];
    topology_sha256: string;
  };
}

const SHA256 = /^[a-f0-9]{64}$/;
const SAFE_RELATIVE_PATH = /^[A-Za-z0-9][A-Za-z0-9._/-]*$/;
const WIDTH: Record<SamplingDType, number> = { float64: 8, float32: 4, uint32: 4 };
const MFEM_COMMIT = "d9d6526cc1749980a2ba1da16e2c1ca1e07d82ec";
const BASE_IMAGE_ID = "sha256:2255cb24d160aa61ade1e305a3ba1cba965a86c3ae044169e154c09d4130c5f5";
const ADAPTER_SOURCE_SHA256 = "61ffeae0a469d0602bb883e62ed6e341575a8db3f82e32cfb2a6612f44253e67";
const RUNNER_SOURCE_SHA256 = "ac76524b561cad8c033ebe83dc3b978006b07a0130eb722775219182d077d5cc";

function record(value: unknown, name: string): Record<string, unknown> {
  if (typeof value !== "object" || value === null || Array.isArray(value)) {
    throw new Error(`${name} must be an object`);
  }
  return value as Record<string, unknown>;
}

function exactKeys(value: Record<string, unknown>, expected: readonly string[], name: string): void {
  const actual = Object.keys(value).sort();
  const wanted = [...expected].sort();
  if (actual.length !== wanted.length || actual.some((key, index) => key !== wanted[index])) {
    throw new Error(`${name} property set does not match its schema`);
  }
}

function finite(value: unknown, name: string): number {
  if (typeof value !== "number" || !Number.isFinite(value)) throw new Error(`${name} must be finite`);
  return value;
}

function positiveInteger(value: unknown, name: string): number {
  if (!Number.isSafeInteger(value) || (value as number) <= 0) throw new Error(`${name} must be a positive integer`);
  return value as number;
}

function sha256(value: unknown, name: string): asserts value is string {
  if (typeof value !== "string" || !SHA256.test(value)) throw new Error(`${name} must be a lowercase SHA-256`);
}

function safePath(value: unknown, name: string): asserts value is string {
  if (
    typeof value !== "string" ||
    !SAFE_RELATIVE_PATH.test(value) ||
    value.includes("\\") ||
    value.split("/").some((part) => part === "" || part === "." || part === "..")
  ) {
    throw new Error(`${name} has an unsafe relative path`);
  }
}

function artifact(value: unknown, name: string): SamplingArtifact {
  const item = record(value, name);
  exactKeys(item, ["path", "sha256", "byte_length", "media_type"], name);
  safePath(item.path, name);
  sha256(item.sha256, `${name}.sha256`);
  positiveInteger(item.byte_length, `${name}.byte_length`);
  if (typeof item.media_type !== "string" || item.media_type.length === 0) {
    throw new Error(`${name} has no media type`);
  }
  return item as unknown as SamplingArtifact;
}

function sameNumbers(left: unknown, right: readonly number[]): boolean {
  return Array.isArray(left) && left.length === right.length && left.every((value, index) => value === right[index]);
}

function sameStrings(left: unknown, right: readonly string[]): boolean {
  return Array.isArray(left) && left.length === right.length && left.every((value, index) => value === right[index]);
}

function arrayArtifact(
  value: unknown,
  name: string,
  dtype: SamplingDType,
  shape: readonly number[],
  association: "node" | "cell",
  unit: "m" | "1" | "T*m" | "T",
): SamplingArrayArtifact {
  const item = record(value, name);
  exactKeys(
    item,
    ["path", "sha256", "byte_length", "media_type", "dtype", "byte_order", "shape", "association", "unit"],
    name,
  );
  safePath(item.path, name);
  sha256(item.sha256, `${name}.sha256`);
  if (
    item.media_type !== "application/octet-stream" ||
    item.dtype !== dtype ||
    item.byte_order !== "little-endian" ||
    item.association !== association ||
    item.unit !== unit ||
    !sameNumbers(item.shape, shape)
  ) {
    throw new Error(`${name} dtype/shape/association/unit contract mismatch`);
  }
  const expectedBytes = shape.reduce((product, size) => product * positiveInteger(size, `${name}.shape`), 1) * WIDTH[dtype];
  if (item.byte_length !== expectedBytes) throw new Error(`${name} byte length does not match its shape`);
  return item as unknown as SamplingArrayArtifact;
}

function sourceField(
  value: unknown,
  name: MagneticFieldKey,
): SamplingSourceField {
  const field = record(value, `authoritative.${name}`);
  exactKeys(
    field,
    ["artifact", "unit", "association", "basis_family", "basis_order", "value_type", "component_names", "topology_sha256"],
    `authoritative.${name}`,
  );
  const expected = name === "magnetic_vector_potential"
    ? { unit: "T*m", association: "Nedelec-Hcurl-grid-function", family: "Nedelec" }
    : { unit: "T", association: "Raviart-Thomas-Hdiv-grid-function", family: "Raviart-Thomas" };
  if (
    field.unit !== expected.unit ||
    field.association !== expected.association ||
    field.basis_family !== expected.family ||
    field.value_type !== "float64" ||
    !sameStrings(field.component_names, ["x", "y", "z"])
  ) throw new Error(`${name} authoritative association/basis/unit contract mismatch`);
  positiveInteger(field.basis_order, `${name}.basis_order`);
  artifact(field.artifact, `${name}.artifact`);
  sha256(field.topology_sha256, `${name}.topology_sha256`);
  return field as unknown as SamplingSourceField;
}

function sourceFieldMatches(
  actual: SamplingSourceField,
  expected: MFEMSamplingExpectedSource["vectorPotential"] | MFEMSamplingExpectedSource["fluxDensity"],
): boolean {
  return actual.artifact.path === expected.artifact.path &&
    actual.artifact.sha256 === expected.artifact.sha256 &&
    actual.unit === expected.unit &&
    actual.association === expected.association &&
    actual.basis_family === expected.basis_family &&
    actual.basis_order === expected.basis_order &&
    actual.value_type === expected.value_type &&
    sameStrings(actual.component_names, expected.component_names) &&
    actual.topology_sha256 === expected.topology_sha256;
}

function errorRecord(
  value: unknown,
  name: string,
  metric: string,
  exactThreshold: number,
): void {
  const error = record(value, name);
  exactKeys(error, ["metric", "observed", "threshold", "passed"], name);
  const observed = finite(error.observed, `${name}.observed`);
  if (
    error.metric !== metric ||
    error.threshold !== exactThreshold ||
    error.passed !== true ||
    observed < 0 ||
    observed > exactThreshold
  ) throw new Error(`${name} is invalid or exceeds the frozen threshold`);
}

function derivedField(
  value: unknown,
  name: MagneticFieldKey,
  cells: number,
  topologySha: string,
  source: SamplingSourceField,
): SamplingDerivedField {
  const field = record(value, `fields.${name}`);
  exactKeys(
    field,
    ["name", "meaning", "unit", "source_association", "source_basis_family", "source_basis_order", "browser_association", "component_names", "sample_operation", "analysis", "render", "render_error", "topology_sha256"],
    `fields.${name}`,
  );
  if (
    field.name !== name ||
    typeof field.meaning !== "string" || field.meaning.length === 0 ||
    field.unit !== source.unit ||
    field.source_association !== source.association ||
    field.source_basis_family !== source.basis_family ||
    field.source_basis_order !== source.basis_order ||
    field.browser_association !== "cell" ||
    !sameStrings(field.component_names, ["x", "y", "z"]) ||
    field.sample_operation !== "MFEM-GridFunction-GetVectorValue-at-reference-tetrahedron-barycentre" ||
    field.topology_sha256 !== topologySha
  ) throw new Error(`${name} derived association/basis/topology/provenance contract mismatch`);
  arrayArtifact(field.analysis, `${name}.analysis`, "float64", [cells, 3], "cell", source.unit);
  arrayArtifact(field.render, `${name}.render`, "float32", [cells, 3], "cell", source.unit);
  errorRecord(field.render_error, `${name}.render_error`, "max-abs-error-over-global-max-abs-analysis", 1e-6);
  return field as unknown as SamplingDerivedField;
}

function bias(input: unknown, name: string): { anode_v: number; cathode_v: number; anode_minus_cathode_v: number } {
  const value = record(input, name);
  exactKeys(value, ["anode_v", "cathode_v", "anode_minus_cathode_v"], name);
  const anode = finite(value.anode_v, `${name}.anode_v`);
  const cathode = finite(value.cathode_v, `${name}.cathode_v`);
  const difference = finite(value.anode_minus_cathode_v, `${name}.anode_minus_cathode_v`);
  if (anode - cathode !== difference) throw new Error(`${name} is inconsistent`);
  return value as unknown as { anode_v: number; cathode_v: number; anode_minus_cathode_v: number };
}

export function parseMFEMViewerSamplingIndex(
  input: unknown,
  expected: MFEMSamplingExpectedSource,
  allowSyntheticTestFixture: boolean,
): MFEMViewerSamplingIndex {
  const raw = record(input, "MFEM viewer-sampling index");
  exactKeys(raw, ["$schema", "schema_version", "id", "status", "claim_level", "contract", "source", "state", "coordinate_frame", "runtime", "authoritative", "browser_mesh", "fields", "loading_policy", "rendering_policy", "validation", "limitations"], "MFEM viewer-sampling index");
  if (raw.schema_version !== "mfem-viewer-sampling-bundle/v0" || typeof raw.id !== "string" || raw.id.length === 0) {
    throw new Error("unsupported or unidentified MFEM viewer-sampling index");
  }
  const production = raw.status === "accepted-derived-browser-samples" && raw.claim_level === "sampling-and-float-conversion-integrity-only";
  const synthetic = raw.status === "synthetic-control-only" && raw.claim_level === "no-physics-synthetic-sampling-control";
  if (!production && !(allowSyntheticTestFixture && synthetic)) {
    throw new Error("MFEM viewer-sampling bundle is absent, unaccepted, or synthetic on the production path");
  }
  artifact(raw.contract, "sampling contract");
  const source = record(raw.source, "sampling source");
  exactKeys(source, ["request", "combined_index", "magnetics_index", "magnetics_validation_report_sha256", "current_transfer_report_sha256", "current_field_sha256", "state_id", "topology_sha256"], "sampling source");
  artifact(source.request, "sampling request");
  const combined = artifact(source.combined_index, "sampling combined index");
  const magnetics = artifact(source.magnetics_index, "sampling magnetics index");
  for (const [key, actual, wanted] of [
    ["combined index sha256", combined.sha256, expected.combinedIndexSha256],
    ["combined index byte length", combined.byte_length, expected.combinedIndexByteLength],
    ["magnetics index sha256", magnetics.sha256, expected.magneticsIndexSha256],
    ["magnetics index byte length", magnetics.byte_length, expected.magneticsIndexByteLength],
    ["magnetics validation report sha256", source.magnetics_validation_report_sha256, expected.magneticsValidationReportSha256],
    ["current-transfer report sha256", source.current_transfer_report_sha256, expected.currentTransferReportSha256],
    ["current field sha256", source.current_field_sha256, expected.currentFieldSha256],
    ["topology sha256", source.topology_sha256, expected.topologySha256],
    ["state id", source.state_id, expected.stateId],
  ] as const) {
    if (actual !== wanted) throw new Error(`MFEM viewer-sampling ${key} is detached from the combined chain`);
  }
  const state = record(raw.state, "sampling state");
  exactKeys(state, ["id", "semiconductor_state_id", "bias"], "sampling state");
  const stateBias = bias(state.bias, "sampling state bias");
  if (
    state.id !== expected.stateId ||
    state.semiconductor_state_id !== expected.semiconductorStateId ||
    JSON.stringify(stateBias) !== JSON.stringify(expected.bias)
  ) throw new Error("MFEM viewer-sampling state/bias is detached from the combined state");
  const frame = record(raw.coordinate_frame, "sampling coordinate frame");
  exactKeys(frame, ["id", "handedness", "axes", "origin_m", "coordinate_unit"], "sampling coordinate frame");
  if (
    frame.id !== "closed-circuit-cartesian" || frame.handedness !== "right-handed" ||
    !sameStrings(frame.axes, ["x", "y", "z"]) || !sameNumbers(frame.origin_m, [0, 0, 0]) ||
    frame.coordinate_unit !== "m"
  ) throw new Error("MFEM viewer-sampling coordinate frame is not right-handed Cartesian SI");
  const runtime = record(raw.runtime, "sampling runtime");
  exactKeys(runtime, ["owner", "version", "commit", "base_image_id", "sampler_image_id", "executable_sha256", "adapter_source_sha256", "runner_source_sha256", "mpi_ranks", "threads"], "sampling runtime");
  if (
    runtime.owner !== "MFEM" || runtime.version !== "4.9" || runtime.commit !== MFEM_COMMIT ||
    runtime.base_image_id !== BASE_IMAGE_ID || runtime.adapter_source_sha256 !== ADAPTER_SOURCE_SHA256 ||
    runtime.runner_source_sha256 !== RUNNER_SOURCE_SHA256 || runtime.mpi_ranks !== 1 || runtime.threads !== 1 ||
    typeof runtime.sampler_image_id !== "string" || !/^sha256:[a-f0-9]{64}$/.test(runtime.sampler_image_id) ||
    typeof runtime.executable_sha256 !== "string" || !SHA256.test(runtime.executable_sha256)
  ) throw new Error("MFEM viewer-sampling runtime provenance is not the frozen serial MFEM 4.9 contract");
  const authoritative = record(raw.authoritative, "authoritative MFEM fields");
  exactKeys(authoritative, ["mesh", "magnetic_vector_potential", "magnetic_flux_density", "policy"], "authoritative MFEM fields");
  const authoritativeMesh = artifact(authoritative.mesh, "authoritative MFEM mesh");
  const aSource = sourceField(authoritative.magnetic_vector_potential, "magnetic_vector_potential");
  const bSource = sourceField(authoritative.magnetic_flux_density, "magnetic_flux_density");
  if (
    authoritative.policy !== "native-MFEM-mesh-and-GridFunctions-remain-authoritative" ||
    authoritativeMesh.sha256 !== expected.topologySha256 ||
    !sourceFieldMatches(aSource, expected.vectorPotential) ||
    !sourceFieldMatches(bSource, expected.fluxDensity)
  ) throw new Error("MFEM viewer-sampling authoritative fields are detached from the magnetics index");
  const mesh = record(raw.browser_mesh, "sampling browser mesh");
  exactKeys(mesh, ["dimension", "element", "node_count", "cell_count", "positions_analysis", "positions_render", "tetrahedra", "cell_attributes", "cell_centers_analysis", "render_error"], "sampling browser mesh");
  const nodes = positiveInteger(mesh.node_count, "sampling node count");
  const cells = positiveInteger(mesh.cell_count, "sampling cell count");
  if (mesh.dimension !== 3 || mesh.element !== "tetrahedron") throw new Error("sampling browser mesh is not tetrahedral 3D");
  arrayArtifact(mesh.positions_analysis, "mesh.positions_analysis", "float64", [nodes, 3], "node", "m");
  arrayArtifact(mesh.positions_render, "mesh.positions_render", "float32", [nodes, 3], "node", "m");
  arrayArtifact(mesh.tetrahedra, "mesh.tetrahedra", "uint32", [cells, 4], "cell", "1");
  arrayArtifact(mesh.cell_attributes, "mesh.cell_attributes", "uint32", [cells], "cell", "1");
  arrayArtifact(mesh.cell_centers_analysis, "mesh.cell_centers_analysis", "float64", [cells, 3], "cell", "m");
  errorRecord(mesh.render_error, "mesh.render_error", "max-abs-m", 1e-7);
  const fields = record(raw.fields, "sampling fields");
  exactKeys(fields, ["magnetic_vector_potential", "magnetic_flux_density"], "sampling fields");
  derivedField(fields.magnetic_vector_potential, "magnetic_vector_potential", cells, expected.topologySha256, aSource);
  derivedField(fields.magnetic_flux_density, "magnetic_flux_density", cells, expected.topologySha256, bSource);
  const loading = record(raw.loading_policy, "sampling loading policy");
  exactKeys(loading, ["verify_sha256_before_use", "load_index_before_binary_data", "analysis_probes_float64", "render_values_float32", "analysis_values_authoritative_over_render_values"], "sampling loading policy");
  if (
    loading.verify_sha256_before_use !== true || loading.load_index_before_binary_data !== true ||
    loading.analysis_probes_float64 !== true || loading.render_values_float32 !== true ||
    loading.analysis_values_authoritative_over_render_values !== true
  ) throw new Error("sampling loading policy does not preserve authoritative float64 probes");
  const rendering = record(raw.rendering_policy, "sampling rendering policy");
  exactKeys(rendering, ["mesh_faithful_cell_samples", "renderer_may_repair", "field_lines_available", "streamline_generation"], "sampling rendering policy");
  if (
    rendering.mesh_faithful_cell_samples !== true || rendering.renderer_may_repair !== false ||
    rendering.field_lines_available !== false ||
    rendering.streamline_generation !== "forbidden-no-validated-integrator"
  ) throw new Error("sampling rendering policy permits repair or unvalidated field lines");
  const validation = record(raw.validation, "sampling validation");
  exactKeys(validation, ["status", "gates", "observables"], "sampling validation");
  const wantedValidation = production ? "accepted-derived" : "characterized-control";
  if (
    validation.status !== wantedValidation || !Array.isArray(validation.gates) || validation.gates.length !== 10 ||
    validation.gates.some((gate) => {
      const item = record(gate, "sampling gate");
      exactKeys(item, ["id", "passed"], "sampling gate");
      return typeof item.id !== "string" || item.id.length === 0 || item.passed !== true;
    })
  ) throw new Error("MFEM viewer-sampling validation is incomplete or rejected");
  artifact(validation.observables, "sampling observables");
  if (
    typeof raw.$schema !== "string" || raw.$schema.length === 0 ||
    !Array.isArray(raw.limitations) || raw.limitations.length < 4 ||
    raw.limitations.some((limitation) => typeof limitation !== "string" || limitation.length === 0)
  ) throw new Error("sampling schema identity or limitations are incomplete");
  return raw as unknown as MFEMViewerSamplingIndex;
}

function baseUrl(): string {
  return typeof window === "undefined" ? "http://127.0.0.1/" : window.location.href;
}

function childUrl(root: URL, path: string): URL {
  safePath(path, "sampling payload");
  const result = new URL(path, root);
  if (result.origin !== root.origin || !result.pathname.startsWith(root.pathname)) {
    throw new Error(`unsafe resolved sampling payload URL: ${path}`);
  }
  return result;
}

async function digest(payload: ArrayBuffer): Promise<string> {
  const value = await crypto.subtle.digest("SHA-256", payload);
  return [...new Uint8Array(value)].map((byte) => byte.toString(16).padStart(2, "0")).join("");
}

async function verifiedPayload(root: URL, reference: SamplingArtifact, fetcher: FetchLike): Promise<ArrayBuffer> {
  const response = await fetcher(childUrl(root, reference.path), {
    headers: { Range: `bytes=0-${reference.byte_length - 1}` },
  });
  if (!response.ok || (response.status !== 200 && response.status !== 206)) {
    throw new Error(`MFEM viewer-sampling payload request failed for ${reference.path}: ${response.status}`);
  }
  if (
    response.status === 206 &&
    response.headers.get("Content-Range") !== `bytes 0-${reference.byte_length - 1}/${reference.byte_length}`
  ) throw new Error(`MFEM viewer-sampling content range mismatch for ${reference.path}`);
  const payload = await response.arrayBuffer();
  if (payload.byteLength !== reference.byte_length) throw new Error(`MFEM viewer-sampling byte length mismatch for ${reference.path}`);
  if ((await digest(payload)) !== reference.sha256) throw new Error(`MFEM viewer-sampling hash mismatch for ${reference.path}`);
  return payload;
}

function float64(payload: ArrayBuffer): Float64Array { return new Float64Array(payload.slice(0)); }
function float32(payload: ArrayBuffer): Float32Array { return new Float32Array(payload.slice(0)); }
function uint32(payload: ArrayBuffer): Uint32Array { return new Uint32Array(payload.slice(0)); }

function finiteArray(values: Float64Array | Float32Array, name: string): void {
  for (const value of values) if (!Number.isFinite(value)) throw new Error(`${name} contains non-finite data`);
}

function validateExactFloat32(
  analysis: Float64Array,
  render: Float32Array,
  observed: number,
  threshold: number,
  metric: "absolute" | "relative",
  name: string,
): void {
  let maximumError = 0;
  let maximumScale = 0;
  const expectedBuffer = new ArrayBuffer(4);
  const expectedView = new DataView(expectedBuffer);
  const renderView = new DataView(render.buffer, render.byteOffset, render.byteLength);
  for (let index = 0; index < analysis.length; index += 1) {
    expectedView.setFloat32(0, analysis[index]!, true);
    if (expectedView.getUint32(0, true) !== renderView.getUint32(index * 4, true)) {
      throw new Error(`${name} render is not the exact float32 cast`);
    }
    maximumError = Math.max(maximumError, Math.abs(analysis[index]! - render[index]!));
    maximumScale = Math.max(maximumScale, Math.abs(analysis[index]!));
  }
  const measured = metric === "absolute" ? maximumError : maximumError / Math.max(maximumScale, 1e-300);
  const allowance = Number.EPSILON * Math.max(1, measured, observed);
  if (Math.abs(measured - observed) > allowance || measured > threshold) {
    throw new Error(`${name} decoded float32 error differs from or exceeds its declaration`);
  }
}

export class MFEMViewerSamplingLoader {
  readonly index: MFEMViewerSamplingIndex;
  private readonly root: URL;
  private readonly fetcher: FetchLike;
  private payloadPromise?: Promise<LoadedMFEMViewerSampling>;

  private constructor(index: MFEMViewerSamplingIndex, root: URL, fetcher: FetchLike) {
    this.index = index;
    this.root = root;
    this.fetcher = fetcher;
  }

  static async open(
    indexPath: string | URL,
    expected: MFEMSamplingExpectedSource,
    fetcher: FetchLike = fetch,
    allowSyntheticTestFixture = false,
  ): Promise<MFEMViewerSamplingLoader> {
    if (allowSyntheticTestFixture && !import.meta.env.DEV) {
      throw new Error("synthetic MFEM viewer-sampling fixtures are disabled in production builds");
    }
    const indexUrl = new URL(indexPath, baseUrl());
    const response = await fetcher(indexUrl, { headers: { Accept: "application/json" } });
    if (!response.ok) throw new Error(`MFEM viewer-sampling index request failed: ${response.status}`);
    const index = parseMFEMViewerSamplingIndex(await response.json(), expected, allowSyntheticTestFixture);
    return new MFEMViewerSamplingLoader(index, new URL("./", indexUrl), fetcher);
  }

  load(): Promise<LoadedMFEMViewerSampling> {
    this.payloadPromise ??= this.loadUncached();
    return this.payloadPromise;
  }

  private async loadUncached(): Promise<LoadedMFEMViewerSampling> {
    if (new Uint8Array(new Uint32Array([1]).buffer)[0] !== 1) {
      throw new Error("MFEM viewer-sampling little-endian payloads are unsupported on this host");
    }
    const mesh = this.index.browser_mesh;
    const a = this.index.fields.magnetic_vector_potential;
    const b = this.index.fields.magnetic_flux_density;
    const payloads = await Promise.all([
      verifiedPayload(this.root, mesh.positions_analysis, this.fetcher),
      verifiedPayload(this.root, mesh.positions_render, this.fetcher),
      verifiedPayload(this.root, mesh.tetrahedra, this.fetcher),
      verifiedPayload(this.root, mesh.cell_attributes, this.fetcher),
      verifiedPayload(this.root, mesh.cell_centers_analysis, this.fetcher),
      verifiedPayload(this.root, a.analysis, this.fetcher),
      verifiedPayload(this.root, a.render, this.fetcher),
      verifiedPayload(this.root, b.analysis, this.fetcher),
      verifiedPayload(this.root, b.render, this.fetcher),
    ]);
    const result: LoadedMFEMViewerSampling = {
      index: this.index,
      positionsAnalysis: float64(payloads[0]),
      positionsRender: float32(payloads[1]),
      tetrahedra: uint32(payloads[2]),
      cellAttributes: uint32(payloads[3]),
      cellCentersAnalysis: float64(payloads[4]),
      vectorPotentialAnalysis: float64(payloads[5]),
      vectorPotentialRender: float32(payloads[6]),
      fluxDensityAnalysis: float64(payloads[7]),
      fluxDensityRender: float32(payloads[8]),
    };
    for (const [values, name] of [
      [result.positionsAnalysis, "analysis positions"], [result.positionsRender, "render positions"],
      [result.cellCentersAnalysis, "analysis cell centres"], [result.vectorPotentialAnalysis, "analysis A"],
      [result.vectorPotentialRender, "render A"], [result.fluxDensityAnalysis, "analysis B"],
      [result.fluxDensityRender, "render B"],
    ] as const) finiteArray(values, name);
    for (const node of result.tetrahedra) if (node >= mesh.node_count) throw new Error("sampling tetrahedra contain an out-of-range node");
    for (let cell = 0; cell < mesh.cell_count; cell += 1) {
      const nodes = [...result.tetrahedra.slice(cell * 4, cell * 4 + 4)];
      if (new Set(nodes).size !== 4) throw new Error(`sampling tetrahedron ${cell} is degenerate`);
      if (result.cellAttributes[cell] === 0) throw new Error(`sampling cell ${cell} has no physical attribute`);
      for (let axis = 0; axis < 3; axis += 1) {
        const expected = nodes.reduce((sum, node) => sum + result.positionsAnalysis[node * 3 + axis]! / 4, 0);
        if (Math.abs(expected - result.cellCentersAnalysis[cell * 3 + axis]!) > 1e-15) {
          throw new Error(`sampling cell ${cell} centre is not the tetrahedron barycentre`);
        }
      }
    }
    validateExactFloat32(result.positionsAnalysis, result.positionsRender, mesh.render_error.observed, mesh.render_error.threshold, "absolute", "sampling positions");
    validateExactFloat32(result.vectorPotentialAnalysis, result.vectorPotentialRender, a.render_error.observed, a.render_error.threshold, "relative", "sampling A");
    validateExactFloat32(result.fluxDensityAnalysis, result.fluxDensityRender, b.render_error.observed, b.render_error.threshold, "relative", "sampling B");
    return result;
  }
}

export function probeMFEMSample(
  loaded: LoadedMFEMViewerSampling,
  field: MagneticFieldKey,
  component: MagneticComponent,
  cellIndex: number,
): {
  field: MagneticFieldKey;
  component: MagneticComponent;
  cellIndex: number;
  coordinateM: [number, number, number];
  vector: [number, number, number];
  value: number;
  unit: "T*m" | "T";
  sourceAssociation: SamplingSourceField["association"];
  sourceBasisFamily: SamplingSourceField["basis_family"];
  sourceBasisOrder: number;
  sourceDtype: "float64";
  browserAssociation: "cell";
} {
  const cells = loaded.index.browser_mesh.cell_count;
  if (!Number.isSafeInteger(cellIndex) || cellIndex < 0 || cellIndex >= cells) {
    throw new Error(`MFEM viewer-sampling cell probe ${cellIndex} is outside the mesh`);
  }
  const descriptor = loaded.index.fields[field];
  const values = field === "magnetic_vector_potential" ? loaded.vectorPotentialAnalysis : loaded.fluxDensityAnalysis;
  const vector: [number, number, number] = [values[cellIndex * 3]!, values[cellIndex * 3 + 1]!, values[cellIndex * 3 + 2]!];
  return {
    field,
    component,
    cellIndex,
    coordinateM: [loaded.cellCentersAnalysis[cellIndex * 3]!, loaded.cellCentersAnalysis[cellIndex * 3 + 1]!, loaded.cellCentersAnalysis[cellIndex * 3 + 2]!],
    vector,
    value: component === "magnitude" ? Math.hypot(...vector) : vector[component === "x" ? 0 : component === "y" ? 1 : 2],
    unit: descriptor.unit,
    sourceAssociation: descriptor.source_association,
    sourceBasisFamily: descriptor.source_basis_family,
    sourceBasisOrder: descriptor.source_basis_order,
    sourceDtype: "float64",
    browserAssociation: "cell",
  };
}
