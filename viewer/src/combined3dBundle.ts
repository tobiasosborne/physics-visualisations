import { Direct3DBundleLoader, parseDirect3DBundleIndex } from "./direct3dBundle";
import type { Direct3DNodeFieldKey } from "./direct3dTypes";
import {
  MFEMViewerSamplingLoader,
  type MFEMSamplingExpectedSource,
} from "./mfemSamplingBundle";
import type { LoadedMFEMViewerSampling } from "./mfemSamplingTypes";
import type {
  CombinedArtifactReference,
  CombinedFieldBundleIndex,
  CombinedFieldCatalogEntry,
  CombinedStateMapping,
  JsonArtifactReference,
  LoadedCombinedIndexes,
  LoadedCombinedState,
  MagneticsBundleIndex,
  MagneticsFieldDescriptor,
  MagneticsStateDescriptor,
} from "./combined3dTypes";

type FetchLike = (input: RequestInfo | URL, init?: RequestInit) => Promise<Response>;

const SHA256 = /^[a-f0-9]{64}$/;
const SAFE_RELATIVE_PATH = /^[A-Za-z0-9][A-Za-z0-9._/-]*$/;
const IDENTITY_4X4 = [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1];
const SEMICONDUCTOR_CLAIM = "mesh-refined-3d-symmetry";
const TRANSFER_CLAIM = "closed-circuit-current-transfer";
const MAGNETICS_CLAIM = "closed-circuit-diode-self-field";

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

function stringsEqual(left: unknown, right: readonly string[]): boolean {
  return Array.isArray(left) && left.length === right.length && left.every((value, index) => value === right[index]);
}

function numbersEqual(left: unknown, right: readonly number[]): boolean {
  return Array.isArray(left) && left.length === right.length && left.every((value, index) => value === right[index]);
}

function assertSha256(value: unknown, name: string): asserts value is string {
  if (typeof value !== "string" || !SHA256.test(value)) {
    throw new Error(`${name} must be a lowercase SHA-256`);
  }
}

export function assertSafeCombinedPath(path: unknown): asserts path is string {
  if (
    typeof path !== "string" ||
    !SAFE_RELATIVE_PATH.test(path) ||
    path.includes("\\") ||
    path.split("/").some((part) => part === "" || part === "." || part === "..")
  ) {
    throw new Error(`unsafe combined artifact path: ${String(path)}`);
  }
}

function assertBias(value: unknown, name: string): CombinedStateMapping["bias"] {
  const bias = record(value, name);
  const anode = finite(bias.anode_v, `${name}.anode_v`);
  const cathode = finite(bias.cathode_v, `${name}.cathode_v`);
  const difference = finite(bias.anode_minus_cathode_v, `${name}.anode_minus_cathode_v`);
  if (anode - cathode !== difference) throw new Error(`${name} is inconsistent`);
  return bias as unknown as CombinedStateMapping["bias"];
}

function assertArtifactReference(
  value: unknown,
  name: string,
  schema: string,
  claim: string,
): CombinedArtifactReference {
  const reference = record(value, name);
  assertSafeCombinedPath(reference.path);
  assertSha256(reference.sha256, `${name}.sha256`);
  positiveInteger(reference.byte_length, `${name}.byte_length`);
  if (
    reference.media_type !== "application/json" ||
    reference.schema_version !== schema ||
    reference.validation_status !== "accepted" ||
    reference.claim_level !== claim ||
    typeof reference.artifact_id !== "string" || reference.artifact_id.length === 0
  ) {
    throw new Error(`${name} status/claim/schema/media contract mismatch`);
  }
  return reference as unknown as CombinedArtifactReference;
}

function assertFrame(value: unknown, name: string, id: string): void {
  const frame = record(value, name);
  if (
    frame.id !== id ||
    frame.handedness !== "right-handed" ||
    !stringsEqual(frame.axes, ["x", "y", "z"]) ||
    !numbersEqual(frame.origin_m, [0, 0, 0]) ||
    frame.coordinate_unit !== "m"
  ) {
    throw new Error(`${name} is not the frozen right-handed SI xyz frame`);
  }
}

function assertFieldCatalogEntry(value: unknown, index: number): CombinedFieldCatalogEntry {
  const field = record(value, `field_catalog[${index}]`);
  const strings = [
    "key", "source_state_id", "source_metadata_pointer", "meaning", "association",
    "topology_reference", "value_type",
  ];
  for (const key of strings) {
    if (typeof field[key] !== "string" || (field[key] as string).length === 0) {
      throw new Error(`field_catalog[${index}].${key} must be a non-empty string`);
    }
  }
  if (!(field.source_metadata_pointer as string).startsWith("/")) {
    throw new Error(`field_catalog[${index}] has an invalid metadata pointer`);
  }
  if (!field.unit || typeof field.unit !== "string") throw new Error(`field_catalog[${index}] has no SI unit`);
  if (!Array.isArray(field.component_names) || field.component_names.length < 1 || field.component_names.length > 3) {
    throw new Error(`field_catalog[${index}] has invalid components`);
  }
  nonNegativeInteger(field.basis_order, `field_catalog[${index}].basis_order`);
  assertSha256(field.topology_sha256, `field_catalog[${index}].topology_sha256`);
  assertSha256(field.data_sha256, `field_catalog[${index}].data_sha256`);
  if (![
    "semiconductor", "current-transfer", "magnetics",
  ].includes(String(field.domain))) throw new Error(`field_catalog[${index}] has an unsupported domain`);
  if (![
    "semiconductor", "current_transfer", "magnetics",
  ].includes(String(field.source_artifact))) throw new Error(`field_catalog[${index}] has an unsupported source`);
  return field as unknown as CombinedFieldCatalogEntry;
}

export function parseCombinedFieldBundleIndex(input: unknown): CombinedFieldBundleIndex {
  const raw = record(input, "combined field-bundle index");
  if (raw.schema_version !== "combined-field-bundle-index/v0") {
    throw new Error("unsupported combined field-bundle index schema");
  }
  if (typeof raw.id !== "string" || raw.id.length === 0) throw new Error("combined index has no identity");
  const composition = record(raw.composition, "composition");
  if (
    composition.producer !== "physics-visualisations" ||
    composition.hash_algorithm !== "sha256" ||
    composition.operation !== "content-addressed-reference-composition-only" ||
    typeof composition.canonical_command !== "string" || composition.canonical_command.length === 0
  ) throw new Error("combined composition provenance is malformed");

  const artifacts = record(raw.artifacts, "artifacts");
  assertArtifactReference(artifacts.semiconductor, "semiconductor reference", "field-bundle-index/v0", SEMICONDUCTOR_CLAIM);
  assertArtifactReference(artifacts.current_transfer, "current-transfer reference", "current-transfer-report/v0", TRANSFER_CLAIM);
  assertArtifactReference(artifacts.magnetics, "magnetics reference", "magnetics-field-bundle-index/v0", MAGNETICS_CLAIM);

  const frames = record(raw.coordinate_frames, "coordinate_frames");
  assertFrame(frames.semiconductor, "semiconductor frame", "semiconductor-device-cartesian");
  assertFrame(frames.closed_circuit, "closed-circuit frame", "closed-circuit-cartesian");
  assertFrame(frames.magnetics, "magnetics frame", "closed-circuit-cartesian");
  const transform = record(frames.semiconductor_to_closed_circuit, "semiconductor transform");
  assertSha256(transform.source_contract_sha256, "semiconductor transform source contract");
  if (transform.kind !== "identity-embedding" || !numbersEqual(transform.matrix_row_major, IDENTITY_4X4)) {
    throw new Error("semiconductor-to-closed-circuit transform is not the frozen identity embedding");
  }

  if (!Array.isArray(raw.states) || raw.states.length !== 1) {
    throw new Error("combined v0 requires exactly one solved state");
  }
  const mapping = record(raw.states[0], "combined state mapping");
  if (
    typeof mapping.id !== "string" || mapping.id.length === 0 ||
    mapping.semiconductor_state_id !== mapping.id ||
    mapping.transfer_selected_state_id !== mapping.id ||
    mapping.magnetics_state_id !== mapping.id
  ) throw new Error("combined state identities do not map exactly");
  assertBias(mapping.bias, "combined state bias");

  if (!Array.isArray(raw.field_catalog) || raw.field_catalog.length < 3) {
    throw new Error("combined field catalog is incomplete");
  }
  const fields = raw.field_catalog.map(assertFieldCatalogEntry);
  if (new Set(fields.map((field) => `${field.domain}:${field.key}`)).size !== fields.length) {
    throw new Error("combined field catalog contains duplicate keys");
  }
  if (fields.some((field) => field.source_state_id !== mapping.id)) {
    throw new Error("combined field catalog contains another state");
  }

  const policy = record(raw.loading_policy, "loading_policy");
  if (
    policy.load_indexes_before_binary_data !== true ||
    policy.verify_sha256_before_use !== true ||
    policy.state_data_lazy !== true ||
    policy.analysis_values_authoritative !== true ||
    policy.renderer_may_repair_data !== false
  ) throw new Error("combined loading policy permits unsafe or eager interpretation");
  const validation = record(raw.validation, "validation");
  if (validation.status !== "accepted" || validation.claim_level !== "content-integrity-and-state-linkage") {
    throw new Error(`combined index validation status/claim is ${String(validation.status)}/${String(validation.claim_level)}`);
  }
  if (!Array.isArray(validation.gates) || validation.gates.length < 8 || validation.gates.some((gate) => record(gate, "combined gate").passed !== true)) {
    throw new Error("combined index contains too few gates or a failed gate");
  }
  if (!Array.isArray(raw.limitations) || raw.limitations.length < 3) throw new Error("combined index limitations are incomplete");
  return raw as unknown as CombinedFieldBundleIndex;
}

function assertNestedArtifact(value: unknown, name: string): JsonArtifactReference {
  const artifact = record(value, name);
  assertSafeCombinedPath(artifact.path);
  assertSha256(artifact.sha256, `${name}.sha256`);
  return artifact as unknown as JsonArtifactReference;
}

function assertMagneticField(value: unknown, key: string): MagneticsFieldDescriptor {
  const field = record(value, key);
  const expected = key === "magnetic_vector_potential"
    ? { association: "Nedelec-Hcurl-grid-function", family: "Nedelec", unit: "T*m" }
    : { association: "Raviart-Thomas-Hdiv-grid-function", family: "Raviart-Thomas", unit: "T" };
  if (
    field.association !== expected.association || field.basis_family !== expected.family || field.unit !== expected.unit ||
    !stringsEqual(field.component_names, ["x", "y", "z"]) || field.value_type !== "float64" ||
    !Number.isSafeInteger(field.basis_order) || (field.basis_order as number) < 1 ||
    typeof field.topology_reference !== "string" || typeof field.meaning !== "string" ||
    typeof field.source_operation !== "string" || typeof field.orientation !== "string"
  ) throw new Error(`${key} MFEM association/basis/unit/provenance contract mismatch`);
  assertNestedArtifact(field.analysis, `${key}.analysis`);
  return field as unknown as MagneticsFieldDescriptor;
}

export function parseMagneticsBundleIndex(input: unknown): MagneticsBundleIndex {
  const raw = record(input, "magnetics field-bundle index");
  if (raw.schema_version !== "magnetics-field-bundle-index/v0") throw new Error("unsupported magnetics field-bundle schema");
  const benchmark = record(raw.benchmark, "magnetics benchmark");
  assertSafeCombinedPath(benchmark.path);
  assertSha256(benchmark.sha256, "magnetics benchmark sha256");
  if (benchmark.id !== "pn-junction-closed-circuit-magnetics-v0") throw new Error("wrong magnetics benchmark identity");
  const provenance = record(raw.provenance, "magnetics provenance");
  const solver = record(provenance.solver, "magnetics solver");
  if (
    provenance.producer !== "physics-visualisations" || provenance.hash_algorithm !== "sha256" ||
    solver.name !== "MFEM" || solver.version !== "4.9" || solver.finite_element_library !== "MFEM/Hypre" ||
    typeof solver.source_revision !== "string" || !/^[a-f0-9]{40}(?:[a-f0-9]{24})?$/.test(solver.source_revision)
  ) throw new Error("magnetics solver provenance is not pinned MFEM 4.9");
  assertNestedArtifact(provenance.environment, "magnetics environment");
  const frame = record(raw.coordinate_frame, "magnetics coordinate frame");
  assertFrame(frame, "magnetics coordinate frame", "closed-circuit-cartesian");
  const mesh = record(raw.mesh, "magnetics mesh");
  if (mesh.dimension !== 3 || mesh.coordinate_unit !== "m" || typeof mesh.topology !== "string") {
    throw new Error("magnetics mesh is not three-dimensional SI topology");
  }
  assertNestedArtifact(mesh.artifact, "magnetics mesh artifact");
  const source = record(raw.source, "magnetics source");
  if (
    source.kind !== "accepted-closed-circuit-current-transfer" ||
    source.current_field_topology_reference !== "mesh.artifact" ||
    source.current_field_topology_sha256 !== (mesh.artifact as Record<string, unknown>).sha256
  ) throw new Error("magnetics source is detached from its accepted transfer mesh");
  assertNestedArtifact(source.current_transfer_report, "magnetics transfer report");
  assertNestedArtifact(source.current_field, "magnetics current field");
  assertNestedArtifact(source.current_mesh, "magnetics current mesh");
  if ((source.current_mesh as Record<string, unknown>).sha256 !== (mesh.artifact as Record<string, unknown>).sha256) {
    throw new Error("magnetics solve mesh differs from the current-transfer mesh");
  }
  finite(source.cycle_current_a, "magnetics cycle current");
  if (!Array.isArray(raw.states) || raw.states.length < 1) throw new Error("magnetics index has no states");
  const stateIds = new Set<string>();
  for (const [stateIndex, value] of raw.states.entries()) {
    const state = record(value, `magnetics state ${stateIndex}`);
    if (typeof state.id !== "string" || state.id.length === 0 || stateIds.has(state.id)) throw new Error("magnetics state ids are malformed/duplicate");
    stateIds.add(state.id);
    if (state.semiconductor_state_id !== state.id) throw new Error("magnetics state is detached from the semiconductor state");
    assertBias(state.bias, `magnetics state ${state.id} bias`);
    const fields = record(state.fields, `magnetics state ${state.id} fields`);
    if (!stringsEqual(Object.keys(fields).sort(), ["magnetic_flux_density", "magnetic_vector_potential"])) {
      throw new Error("magnetics state field set is incomplete");
    }
    assertMagneticField(fields.magnetic_vector_potential, "magnetic_vector_potential");
    assertMagneticField(fields.magnetic_flux_density, "magnetic_flux_density");
  }
  const validation = record(raw.validation, "magnetics validation");
  if (validation.status !== "accepted" || validation.claim_level !== MAGNETICS_CLAIM) {
    throw new Error("magnetics index is not an accepted diode self-field");
  }
  assertNestedArtifact(validation.report, "magnetics validation report");
  if (!Array.isArray(validation.gates) || validation.gates.length < 1 || validation.gates.some((gate) => record(gate, "magnetics gate").passed !== true)) {
    throw new Error("magnetics index contains no gates or a failed gate");
  }
  return raw as unknown as MagneticsBundleIndex;
}

function baseUrl(): string {
  return typeof window === "undefined" ? "http://127.0.0.1/" : window.location.href;
}

function artifactUrl(root: URL, path: string): URL {
  assertSafeCombinedPath(path);
  const result = new URL(path, root);
  if (result.origin !== root.origin || !result.pathname.startsWith(root.pathname)) {
    throw new Error(`unsafe resolved combined artifact URL: ${path}`);
  }
  return result;
}

async function sha256Hex(payload: ArrayBuffer): Promise<string> {
  const digest = await crypto.subtle.digest("SHA-256", payload);
  return [...new Uint8Array(digest)].map((value) => value.toString(16).padStart(2, "0")).join("");
}

async function fetchBytes(url: URL, fetcher: FetchLike): Promise<ArrayBuffer> {
  const response = await fetcher(url);
  if (!response.ok) throw new Error(`combined artifact request failed for ${url.pathname}: ${response.status}`);
  return response.arrayBuffer();
}

async function verifiedBytes(
  root: URL,
  reference: JsonArtifactReference & { byte_length?: number },
  fetcher: FetchLike,
): Promise<{ url: URL; bytes: ArrayBuffer }> {
  const url = artifactUrl(root, reference.path);
  const bytes = await fetchBytes(url, fetcher);
  if (reference.byte_length !== undefined && bytes.byteLength !== reference.byte_length) {
    throw new Error(`combined artifact byte length mismatch for ${reference.path}`);
  }
  if ((await sha256Hex(bytes)) !== reference.sha256) throw new Error(`combined artifact hash mismatch for ${reference.path}`);
  return { url, bytes };
}

function parseJson(bytes: ArrayBuffer, name: string): unknown {
  try {
    return JSON.parse(new TextDecoder().decode(bytes));
  } catch {
    throw new Error(`${name} is not valid JSON`);
  }
}

function catalogMatches(
  catalog: CombinedFieldCatalogEntry,
  field: Record<string, unknown>,
  topologySha: string,
  dataSha: string,
): boolean {
  const analysis = field.analysis === undefined ? {} : record(field.analysis, `${catalog.key}.analysis`);
  return (catalog.meaning === field.name || catalog.meaning === field.meaning) &&
    catalog.association === field.association &&
    catalog.topology_reference === field.topology_reference &&
    catalog.topology_sha256 === topologySha &&
    stringsEqual(catalog.component_names, field.component_names as string[]) &&
    catalog.unit === field.unit &&
    catalog.basis_family === (field.basis_family ?? null) &&
    catalog.basis_order === field.basis_order &&
    catalog.value_type === (analysis.dtype ?? field.value_type) &&
    catalog.data_sha256 === dataSha;
}

function assertExactLinkage(indexes: LoadedCombinedIndexes): void {
  const { combined, semiconductor, transfer, magnetics } = indexes;
  const mapping = combined.states[0]!;
  if (semiconductor.benchmark.id !== "pn-junction-3d-symmetry-study-v0") throw new Error("wrong direct-3D semiconductor benchmark identity");
  const semiconductorStateIndex = semiconductor.states.findIndex((state) => state.id === mapping.id);
  if (semiconductorStateIndex < 0) throw new Error("selected combined state is absent from semiconductor index");
  const semiconductorState = semiconductor.states[semiconductorStateIndex]!;
  if (JSON.stringify(semiconductorState.bias) !== JSON.stringify(mapping.bias)) throw new Error("combined/semiconductor bias mapping changed");
  if (transfer.schema_version !== "current-transfer-report/v0" || transfer.status !== "accepted" || transfer.claim_level !== TRANSFER_CLAIM) {
    throw new Error("current-transfer artifact is not an accepted physical transfer report");
  }
  const transferSource = record(transfer.source, "current-transfer source");
  if (transferSource.kind !== "accepted-direct-3d-semiconductor" || transferSource.selected_state_id !== mapping.id) {
    throw new Error("current transfer is detached from the selected semiconductor state");
  }
  const transferField = record(transfer.current_field, "current-transfer field");
  const transferMesh = record(transfer.mesh, "current-transfer mesh");
  const transferMeshArtifact = assertNestedArtifact(transferMesh.artifact, "current-transfer mesh artifact");
  const transferFieldArtifact = assertNestedArtifact(transferField.artifact, "current-transfer field artifact");
  if (
    transferField.association !== "Raviart-Thomas-Hdiv-grid-function" || transferField.basis_family !== "Raviart-Thomas" ||
    transferField.unit !== "A/m^2" || transferField.topology_reference !== "mesh.artifact" ||
    transferField.topology_sha256 !== transferMeshArtifact.sha256 || transferField.post_solve_rescaled !== false
  ) throw new Error("current-transfer field metadata is not the frozen non-rescaled H(div) contract");
  const magneticsStateIndex = magnetics.states.findIndex((state) => state.id === mapping.id);
  if (magneticsStateIndex < 0) throw new Error("selected combined state is absent from magnetics index");
  const magneticsState = magnetics.states[magneticsStateIndex]!;
  if (JSON.stringify(magneticsState.bias) !== JSON.stringify(mapping.bias)) throw new Error("combined/magnetics bias mapping changed");
  const magneticsSource = record(magnetics.source, "magnetics source");
  if (
    magneticsSource.selected_semiconductor_state_id !== mapping.id ||
    record(magneticsSource.current_transfer_report, "magnetics transfer reference").sha256 !== combined.artifacts.current_transfer.sha256 ||
    record(magneticsSource.current_field, "magnetics current field").sha256 !== transferFieldArtifact.sha256 ||
    record(magneticsSource.current_mesh, "magnetics current mesh").sha256 !== transferMeshArtifact.sha256
  ) throw new Error("magnetics source hash chain is detached from current transfer");

  const catalog = combined.field_catalog;
  for (const [key, field] of Object.entries(semiconductorState.fields)) {
    const entry = catalog.find((candidate) => candidate.domain === "semiconductor" && candidate.key === key);
    if (entry === undefined || entry.source_metadata_pointer !== `/states/${semiconductorStateIndex}/fields/${key}` ||
      !catalogMatches(entry, field as unknown as Record<string, unknown>, semiconductor.mesh.analysis_chunk.sha256, semiconductorState.analysis_chunk.sha256)) {
      throw new Error(`combined semiconductor field metadata changed for ${key}`);
    }
  }
  const transferEntry = catalog.find((candidate) => candidate.domain === "current-transfer");
  if (transferEntry === undefined || transferEntry.key !== transferField.name || transferEntry.source_metadata_pointer !== "/current_field" ||
    !catalogMatches(transferEntry, transferField, transferMeshArtifact.sha256, transferFieldArtifact.sha256)) {
    throw new Error("combined current-transfer field metadata changed");
  }
  for (const [key, field] of Object.entries(magneticsState.fields)) {
    const entry = catalog.find((candidate) => candidate.domain === "magnetics" && candidate.key === key);
    if (entry === undefined || entry.source_metadata_pointer !== `/states/${magneticsStateIndex}/fields/${key}` ||
      !catalogMatches(entry, field as unknown as Record<string, unknown>, magnetics.mesh.artifact.sha256, field.analysis.sha256)) {
      throw new Error(`combined magnetics field metadata changed for ${key}`);
    }
  }
}

function assertNotSynthetic(indexes: LoadedCombinedIndexes): void {
  const serialized = JSON.stringify(indexes).toLowerCase();
  if (serialized.includes("synthetic") || serialized.includes("test-only") || serialized.includes("test only") || serialized.includes("no physics")) {
    throw new Error("synthetic/test-only combined artifacts are forbidden in production combined3d mode");
  }
}

export class Combined3DBundleLoader {
  readonly indexes: LoadedCombinedIndexes;
  readonly direct3D: Direct3DBundleLoader;
  readonly testOnlySynthetic: boolean;
  private readonly sampling?: MFEMViewerSamplingLoader;

  private constructor(
    indexes: LoadedCombinedIndexes,
    direct3D: Direct3DBundleLoader,
    testOnlySynthetic: boolean,
    sampling?: MFEMViewerSamplingLoader,
  ) {
    this.indexes = indexes;
    this.direct3D = direct3D;
    this.testOnlySynthetic = testOnlySynthetic;
    this.sampling = sampling;
  }

  get hasMagneticSampling(): boolean {
    return this.sampling !== undefined;
  }

  static async open(
    indexPath: string | URL,
    fetcher: FetchLike = fetch,
    options: { allowSyntheticTestFixture?: boolean; samplingIndexPath?: string | URL } = {},
  ): Promise<Combined3DBundleLoader> {
    if (options.allowSyntheticTestFixture === true && !import.meta.env.DEV) {
      throw new Error("synthetic combined viewer fixtures are disabled in production builds");
    }
    const indexUrl = new URL(indexPath, baseUrl());
    const rootUrl = new URL("./", indexUrl);
    const response = await fetcher(indexUrl, { headers: { Accept: "application/json" } });
    if (!response.ok) throw new Error(`combined field-bundle index request failed: ${response.status}`);
    const combinedBytes = await response.arrayBuffer();
    const combined = parseCombinedFieldBundleIndex(parseJson(combinedBytes, "combined index"));
    const combinedSha256 = await sha256Hex(combinedBytes);
    const [semiconductorFile, transferFile, magneticsFile] = await Promise.all([
      verifiedBytes(rootUrl, combined.artifacts.semiconductor, fetcher),
      verifiedBytes(rootUrl, combined.artifacts.current_transfer, fetcher),
      verifiedBytes(rootUrl, combined.artifacts.magnetics, fetcher),
    ]);
    const semiconductorRaw = parseJson(semiconductorFile.bytes, "semiconductor index");
    const semiconductor = parseDirect3DBundleIndex(semiconductorRaw);
    const transfer = record(parseJson(transferFile.bytes, "current-transfer report"), "current-transfer report");
    const magnetics = parseMagneticsBundleIndex(parseJson(magneticsFile.bytes, "magnetics index"));
    if (
      combined.artifacts.semiconductor.artifact_id !== semiconductor.benchmark.id ||
      combined.artifacts.current_transfer.artifact_id !== record(transfer.benchmark, "current-transfer benchmark").id ||
      combined.artifacts.magnetics.artifact_id !== magnetics.benchmark.id
    ) throw new Error("combined artifact identity differs from its authoritative source");
    const indexes = { combined, semiconductor, transfer, magnetics };
    assertExactLinkage(indexes);
    if (!options.allowSyntheticTestFixture) assertNotSynthetic(indexes);

    const cachedIndexFetcher: FetchLike = async (input, init) => {
      const requested = new URL(input instanceof Request ? input.url : input.toString());
      if (requested.href === semiconductorFile.url.href) {
        return new Response(semiconductorFile.bytes.slice(0), { status: 200, headers: { "Content-Type": "application/json" } });
      }
      return fetcher(input, init);
    };
    const direct3D = await Direct3DBundleLoader.open(
      semiconductorFile.url,
      cachedIndexFetcher,
      { allowSyntheticTestFixture: options.allowSyntheticTestFixture === true },
    );
    let sampling: MFEMViewerSamplingLoader | undefined;
    if (options.samplingIndexPath !== undefined) {
      const transferField = record(transfer.current_field, "current-transfer field");
      const transferArtifact = record(transferField.artifact, "current-transfer field artifact");
      const magneticsState = magnetics.states.find((state) => state.id === combined.states[0]!.id)!;
      const samplingSource = (
        field: MagneticsFieldDescriptor,
        topologySha256: string,
      ): MFEMSamplingExpectedSource["vectorPotential"] | MFEMSamplingExpectedSource["fluxDensity"] => ({
        artifact: { path: field.analysis.path, sha256: field.analysis.sha256 },
        unit: field.unit,
        association: field.association,
        basis_family: field.basis_family,
        basis_order: field.basis_order,
        value_type: field.value_type,
        component_names: field.component_names,
        topology_sha256: topologySha256,
      }) as MFEMSamplingExpectedSource["vectorPotential"] | MFEMSamplingExpectedSource["fluxDensity"];
      const expected: MFEMSamplingExpectedSource = {
        combinedIndexSha256: combinedSha256,
        combinedIndexByteLength: combinedBytes.byteLength,
        magneticsIndexSha256: combined.artifacts.magnetics.sha256,
        magneticsIndexByteLength: combined.artifacts.magnetics.byte_length,
        magneticsValidationReportSha256: magnetics.validation.report.sha256,
        currentTransferReportSha256: combined.artifacts.current_transfer.sha256,
        currentFieldSha256: String(transferArtifact.sha256),
        topologySha256: magnetics.mesh.artifact.sha256,
        stateId: combined.states[0]!.id,
        semiconductorStateId: combined.states[0]!.semiconductor_state_id,
        bias: combined.states[0]!.bias,
        vectorPotential: samplingSource(
          magneticsState.fields.magnetic_vector_potential,
          magnetics.mesh.artifact.sha256,
        ) as MFEMSamplingExpectedSource["vectorPotential"],
        fluxDensity: samplingSource(
          magneticsState.fields.magnetic_flux_density,
          magnetics.mesh.artifact.sha256,
        ) as MFEMSamplingExpectedSource["fluxDensity"],
      };
      sampling = await MFEMViewerSamplingLoader.open(
        options.samplingIndexPath,
        expected,
        fetcher,
        options.allowSyntheticTestFixture === true,
      );
    }
    return new Combined3DBundleLoader(
      indexes,
      direct3D,
      options.allowSyntheticTestFixture === true,
      sampling,
    );
  }

  async loadState(stateId: string): Promise<LoadedCombinedState> {
    const mapping = this.indexes.combined.states.find((state) => state.id === stateId);
    if (mapping === undefined) throw new Error(`unknown combined state ${stateId}`);
    const [semiconductorMesh, semiconductorState] = await Promise.all([
      this.direct3D.loadMesh(),
      this.direct3D.loadState(mapping.semiconductor_state_id),
    ]);
    return { mapping, semiconductorMesh, semiconductorState };
  }

  async loadMagnetics(stateId: string): Promise<LoadedMFEMViewerSampling> {
    if (stateId !== this.indexes.combined.states[0]!.id) {
      throw new Error(`unknown magnetics state ${stateId}`);
    }
    if (this.sampling === undefined) {
      throw new Error(
        "production A/B rendering is blocked: an accepted, hash-linked mfem-viewer-sampling-bundle/v0 index was not supplied",
      );
    }
    return this.sampling.load();
  }
}

export function semiconductorCatalogKeys(index: CombinedFieldBundleIndex): Direct3DNodeFieldKey[] {
  return index.field_catalog
    .filter((field) => field.domain === "semiconductor" && field.association === "node" && field.basis_order === 1)
    .map((field) => field.key as Direct3DNodeFieldKey);
}
