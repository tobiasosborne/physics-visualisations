import { buildDirect3DTestFixture } from "./direct3dTestFixture";
import type {
  CombinedFieldCatalogEntry,
  CombinedFieldBundleIndex,
  MagneticsBundleIndex,
} from "./combined3dTypes";
import type { MFEMViewerSamplingIndex } from "./mfemSamplingTypes";

export interface Combined3DTestFixture {
  index: CombinedFieldBundleIndex;
  samplingIndex: MFEMViewerSamplingIndex;
  files: Map<string, Uint8Array>;
  magneticA: number[][];
  magneticB: number[][];
}

const encoder = new TextEncoder();

async function sha256(payload: Uint8Array): Promise<string> {
  const digest = await crypto.subtle.digest("SHA-256", Uint8Array.from(payload).buffer);
  return [...new Uint8Array(digest)].map((value) => value.toString(16).padStart(2, "0")).join("");
}

function jsonBytes(value: unknown): Uint8Array {
  return encoder.encode(JSON.stringify(value));
}

async function addJson(files: Map<string, Uint8Array>, path: string, value: unknown): Promise<{ path: string; sha256: string; byte_length: number }> {
  const bytes = jsonBytes(value);
  files.set(path, bytes);
  return { path, sha256: await sha256(bytes), byte_length: bytes.byteLength };
}

function numericBytes(dtype: "float64" | "float32" | "uint32", values: number[]): Uint8Array {
  const width = dtype === "float64" ? 8 : 4;
  const buffer = new ArrayBuffer(values.length * width);
  const view = new DataView(buffer);
  values.forEach((value, index) => {
    if (dtype === "float64") view.setFloat64(index * width, value, true);
    else if (dtype === "float32") view.setFloat32(index * width, value, true);
    else view.setUint32(index * width, value, true);
  });
  return new Uint8Array(buffer);
}

async function addBinary(
  files: Map<string, Uint8Array>,
  path: string,
  dtype: "float64" | "float32" | "uint32",
  values: number[],
): Promise<{ path: string; sha256: string; byte_length: number; media_type: "application/octet-stream" }> {
  const bytes = numericBytes(dtype, values);
  files.set(path, bytes);
  return {
    path,
    sha256: await sha256(bytes),
    byte_length: bytes.byteLength,
    media_type: "application/octet-stream",
  };
}

export async function buildCombined3DTestFixture(): Promise<Combined3DTestFixture> {
  const files = new Map<string, Uint8Array>();
  const direct = await buildDirect3DTestFixture();
  direct.index.benchmark.id = "pn-junction-3d-symmetry-study-v0";
  direct.index.provenance.canonical_command = "synthetic test-only combined viewer fixture; no physics claim";
  direct.index.provenance.solver = { name: "DEVSIM synthetic viewer control", version: "2.10" };
  direct.index.limitations = ["Synthetic test-only combined viewer fixture; no physics claim."];
  for (const [path, payload] of direct.chunks) files.set(`semiconductor/${path}`, payload);
  const semiconductorReference = await addJson(files, "semiconductor/index.json", direct.index);

  const mfemMesh = {
    coordinate_frame: { id: "closed-circuit-cartesian", axes: ["x", "y", "z"], coordinate_unit: "m" },
    value_type: "float64",
    nodes_m: [
      [0, 0, 0], [4e-6, 0, 0], [0, 1e-6, 0], [0, 0, 1e-6], [4e-6, 1e-6, 1e-6],
    ],
    tetrahedra: [[0, 1, 2, 3], [1, 2, 3, 4]],
    limitations: ["Synthetic topology control only; no physics claim."],
  };
  const meshReference = await addJson(files, "magnetics/mfem-viewer-mesh.json", mfemMesh);
  const magneticB = [[1.25e-6, -2.5e-7, 5e-7], [-8.5e-7, 4e-7, 1.1e-6]];
  const magneticA = [[1e-12, 2e-12, 3e-12], [4e-12, 5e-12, 6e-12]];
  const aReference = await addJson(files, "magnetics/A.synthetic-native.gf.json", {
    synthetic_native_grid_function_control: true,
    values: magneticA,
    limitations: ["No physics claim."],
  });
  const bReference = await addJson(files, "magnetics/B.synthetic-native.gf.json", {
    synthetic_native_grid_function_control: true,
    values: magneticB,
    limitations: ["No physics claim."],
  });
  const currentFieldSha = "4".repeat(64);
  const meshArtifact = { path: meshReference.path, sha256: meshReference.sha256 };
  const aArtifact = { path: aReference.path, sha256: aReference.sha256 };
  const bArtifact = { path: bReference.path, sha256: bReference.sha256 };
  const stateId = "forward-0p1V";
  const transfer = {
    $schema: "../../schemas/current-transfer-report.schema.json",
    schema_version: "current-transfer-report/v0",
    benchmark: { id: "pn-junction-closed-circuit-transfer-v0", sha256: "5".repeat(64) },
    status: "accepted",
    claim_level: "closed-circuit-current-transfer",
    source: {
      kind: "accepted-direct-3d-semiconductor",
      index: { path: "semiconductor/index.json", sha256: semiconductorReference.sha256 },
      validation_report: { path: "semiconductor/validation-report.json", sha256: direct.index.validation.report_sha256 },
      selected_state_id: stateId,
      state_analysis_chunk: {
        path: `semiconductor/${direct.index.states.find((state) => state.id === stateId)!.analysis_chunk.path}`,
        sha256: direct.index.states.find((state) => state.id === stateId)!.analysis_chunk.sha256,
      },
      terminal_current_density_a_per_m2: { anode: 2, cathode: -2, unit: "A/m^2" },
      diagnostics: {
        terminal_balance_relative: 0,
        current_uniformity_relative: 0,
        transverse_component_relative: 0,
      },
      axis_current_density_a_per_m2: 2,
      cycle_current_a: 2e-12,
    },
    mesh: {
      generator: "Gmsh",
      version: "4.15.2",
      format: "MSH-2.2",
      coordinate_unit: "m",
      artifact: meshArtifact,
      conformal: true,
      region_physical_tags: { synthetic_closed_cycle: 1 },
      interface_physical_tags: { synthetic_interface: 101 },
    },
    transfer: {
      owner: "MFEM",
      version: "4.9",
      finite_element_family: "Raviart-Thomas",
      finite_element_space: "H(div)",
      order: 1,
      algebra_owner: "MFEM/Hypre",
      linear_solver: "synthetic contract control",
      relative_residual: 0,
      converged: true,
      iteration_count: 1,
      maximum_iterations: 10,
      project_owned_numerical_core: false,
    },
    current_field: {
      name: "closed_circuit_total_conventional_current_density",
      meaning: "stationary closed-circuit total conventional current density",
      unit: "A/m^2",
      association: "Raviart-Thomas-Hdiv-grid-function",
      basis_family: "Raviart-Thomas",
      basis_order: 1,
      value_type: "float64",
      component_names: ["x", "y", "z"],
      artifact: { path: "transfer/current.gf", sha256: currentFieldSha },
      topology_reference: "mesh.artifact",
      topology_sha256: meshReference.sha256,
      post_solve_rescaled: false,
    },
    interface_fluxes: Array.from({ length: 12 }, (_, index) => ({
      interface_id: `synthetic-interface-${index}`,
      forward_integrated_current_a: 2e-12,
      relative_error: 0,
    })),
    compatibility: {
      unit: "A",
      exterior_normal_flux_a: 0,
      integrated_volume_divergence_a: 0,
      net_compatibility_residual_a: 0,
      weak_divergence_relative_error: 0,
    },
    gates: [{ id: "synthetic-transfer-control", passed: true, observed: 0, threshold: 1e-10, comparison: "<=", unit: "relative" }],
    provenance: {
      canonical_command: "synthetic test-only fixture; no physics claim",
      thread_count: 1,
      environment: { path: "transfer/environment.json", sha256: "a".repeat(64) },
      hash_algorithm: "sha256",
    },
    warnings: [],
    limitations: ["Synthetic test-only transfer shape; no physics claim."],
  };
  const transferReference = await addJson(files, "current-transfer-report.json", transfer);
  const field = (
    name: string,
    meaning: string,
    association: "Nedelec-Hcurl-grid-function" | "Raviart-Thomas-Hdiv-grid-function",
    unit: "T*m" | "T",
    family: "Nedelec" | "Raviart-Thomas",
    analysis: { path: string; sha256: string },
  ) => ({
    name,
    meaning,
    association,
    topology_reference: family === "Nedelec" ? "mesh.fespaces.hcurl" : "mesh.fespaces.hdiv",
    component_names: ["x", "y", "z"] as ["x", "y", "z"],
    unit,
    basis_family: family,
    basis_order: 1,
    value_type: "float64" as const,
    analysis,
    source_operation: "MFEM GridFunction export; synthetic test-only payload",
    orientation: "right-handed Cartesian components in owning finite-element space",
  });
  const magneticState = {
    id: stateId,
    semiconductor_state_id: stateId,
    bias: { anode_v: 0.1, cathode_v: 0, anode_minus_cathode_v: 0.1 },
    fields: {
      magnetic_vector_potential: field("magnetic vector potential", "magnetic vector potential A", "Nedelec-Hcurl-grid-function", "T*m", "Nedelec", aArtifact),
      magnetic_flux_density: field("magnetic flux density", "magnetic flux density B=curl(A)", "Raviart-Thomas-Hdiv-grid-function", "T", "Raviart-Thomas", bArtifact),
    },
  };
  const magnetics: MagneticsBundleIndex = {
    $schema: "../../schemas/magnetics-field-bundle-index.schema.json",
    schema_version: "magnetics-field-bundle-index/v0",
    benchmark: { id: "pn-junction-closed-circuit-magnetics-v0", path: "magnetics/benchmark.json", sha256: "6".repeat(64) },
    provenance: {
      producer: "physics-visualisations",
      canonical_command: "synthetic test-only combined viewer fixture; no physics claim",
      solver: { name: "MFEM", version: "4.9", source_revision: "d".repeat(40), finite_element_library: "MFEM/Hypre" },
      environment: { path: "magnetics/environment.json", sha256: "7".repeat(64) },
      hash_algorithm: "sha256",
    },
    source: {
      kind: "accepted-closed-circuit-current-transfer",
      current_transfer_report: { path: transferReference.path, sha256: transferReference.sha256 },
      selected_semiconductor_state_id: stateId,
      cycle_current_a: 2e-12,
      current_field: { path: "transfer/current.gf", sha256: currentFieldSha },
      current_mesh: meshArtifact,
      current_field_topology_reference: "mesh.artifact",
      current_field_topology_sha256: meshReference.sha256,
    },
    coordinate_frame: { id: "closed-circuit-cartesian", handedness: "right-handed", axes: ["x", "y", "z"], origin_m: [0, 0, 0], coordinate_unit: "m" },
    mesh: { coordinate_unit: "m", artifact: meshArtifact, topology: "synthetic MFEM tetrahedral viewer mesh", dimension: 3 },
    states: [magneticState],
    validation: {
      status: "accepted",
      claim_level: "closed-circuit-diode-self-field",
      report: { path: "magnetics/validation-report.json", sha256: "8".repeat(64) },
      gates: [{ id: "synthetic-magnetics-control", passed: true, observed: 0, threshold: 1e-10, comparison: "<=", unit: "relative" }],
      warnings: [],
    },
    limitations: ["Synthetic test-only magnetic shape; no physics claim."],
  };
  const magneticsReference = await addJson(files, "magnetics-field-bundle-index.json", magnetics);
  const directStateIndex = direct.index.states.findIndex((state) => state.id === stateId);
  const directState = direct.index.states[directStateIndex]!;
  const catalog: CombinedFieldCatalogEntry[] = Object.entries(directState.fields).map(([key, source]) => ({
    key,
    domain: "semiconductor" as const,
    source_artifact: "semiconductor" as const,
    source_state_id: stateId,
    source_metadata_pointer: `/states/${directStateIndex}/fields/${key}`,
    meaning: source.name,
    association: source.association,
    topology_reference: source.topology_reference,
    topology_sha256: direct.index.mesh.analysis_chunk.sha256,
    component_names: source.component_names,
    unit: source.unit,
    basis_family: null,
    basis_order: source.basis_order,
    value_type: source.analysis.dtype,
    data_sha256: directState.analysis_chunk.sha256,
  }));
  catalog.push({
    key: transfer.current_field.name,
    domain: "current-transfer",
    source_artifact: "current_transfer",
    source_state_id: stateId,
    source_metadata_pointer: "/current_field",
    meaning: transfer.current_field.meaning,
    association: transfer.current_field.association,
    topology_reference: transfer.current_field.topology_reference,
    topology_sha256: meshReference.sha256,
    component_names: transfer.current_field.component_names,
    unit: transfer.current_field.unit,
    basis_family: transfer.current_field.basis_family,
    basis_order: transfer.current_field.basis_order,
    value_type: transfer.current_field.value_type,
    data_sha256: currentFieldSha,
  });
  for (const [key, source] of Object.entries(magneticState.fields)) {
    catalog.push({
      key,
      domain: "magnetics",
      source_artifact: "magnetics",
      source_state_id: stateId,
      source_metadata_pointer: `/states/0/fields/${key}`,
      meaning: source.meaning,
      association: source.association,
      topology_reference: source.topology_reference,
      topology_sha256: meshReference.sha256,
      component_names: source.component_names,
      unit: source.unit,
      basis_family: source.basis_family,
      basis_order: source.basis_order,
      value_type: source.value_type,
      data_sha256: source.analysis.sha256,
    });
  }
  const reference = (
    artifact: { path: string; sha256: string; byte_length: number },
    schema: string,
    id: string,
    claim: string,
  ) => ({ ...artifact, media_type: "application/json" as const, schema_version: schema, artifact_id: id, validation_status: "accepted" as const, claim_level: claim });
  const index: CombinedFieldBundleIndex = {
    $schema: "../../schemas/combined-field-bundle-index.schema.json",
    schema_version: "combined-field-bundle-index/v0",
    id: `synthetic-test-only-combined-${stateId}`,
    composition: {
      producer: "physics-visualisations",
      canonical_command: "generated in combined3dTestFixture.ts; no physics claim",
      hash_algorithm: "sha256",
      operation: "content-addressed-reference-composition-only",
    },
    artifacts: {
      semiconductor: reference(semiconductorReference, "field-bundle-index/v0", direct.index.benchmark.id, "mesh-refined-3d-symmetry"),
      current_transfer: reference(transferReference, "current-transfer-report/v0", transfer.benchmark.id, "closed-circuit-current-transfer"),
      magnetics: reference(magneticsReference, "magnetics-field-bundle-index/v0", magnetics.benchmark.id, "closed-circuit-diode-self-field"),
    },
    coordinate_frames: {
      semiconductor: { id: "semiconductor-device-cartesian", handedness: "right-handed", axes: ["x", "y", "z"], origin_m: [0, 0, 0], coordinate_unit: "m" },
      closed_circuit: { id: "closed-circuit-cartesian", handedness: "right-handed", axes: ["x", "y", "z"], origin_m: [0, 0, 0], coordinate_unit: "m" },
      magnetics: magnetics.coordinate_frame,
      semiconductor_to_closed_circuit: { kind: "identity-embedding", matrix_row_major: [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1], source_contract_sha256: "9".repeat(64) },
    },
    states: [{ id: stateId, bias: directState.bias, semiconductor_state_id: stateId, transfer_selected_state_id: stateId, magnetics_state_id: stateId }],
    field_catalog: catalog,
    loading_policy: { load_indexes_before_binary_data: true, verify_sha256_before_use: true, state_data_lazy: true, analysis_values_authoritative: true, renderer_may_repair_data: false },
    validation: {
      status: "accepted",
      claim_level: "content-integrity-and-state-linkage",
      gates: Array.from({ length: 9 }, (_, index) => ({ id: `synthetic-composition-gate-${index}`, passed: true as const })),
      warnings: [],
    },
    limitations: [
      "Synthetic test-only viewer fixture; no physics claim.",
      "Used only to test content hashes, frames, associations, and lazy loading.",
      "Production combined3d mode must reject this artifact.",
    ],
  };
  const combinedReference = await addJson(files, "combined-index.json", index);
  const contractReference = await addJson(files, "sampling/mfem-viewer-sampling-v0.json", {
    id: "synthetic sampling contract control",
    limitations: ["no physics"],
  });
  const requestReference = await addJson(files, "sampling/sampling-request.json", {
    id: "synthetic sampling request control",
    limitations: ["no physics"],
  });
  const observablesReference = await addJson(files, "sampling/sampler-observables.json", {
    id: "synthetic sampling observables control",
    limitations: ["no physics"],
  });
  const positions = mfemMesh.nodes_m.flat();
  const tetrahedra = mfemMesh.tetrahedra.flat();
  const centers = mfemMesh.tetrahedra.flatMap((cell) =>
    [0, 1, 2].map((axis) => cell.reduce((sum, node) => sum + mfemMesh.nodes_m[node]![axis]! / 4, 0)),
  );
  const aValues = magneticA.flat();
  const bValues = magneticB.flat();
  const positions64 = await addBinary(files, "sampling/browser/mesh.positions.f64le", "float64", positions);
  const positions32 = await addBinary(files, "sampling/browser/mesh.positions.f32le", "float32", positions);
  const tetrahedra32 = await addBinary(files, "sampling/browser/mesh.tetrahedra.u32le", "uint32", tetrahedra);
  const attributes32 = await addBinary(files, "sampling/browser/mesh.attributes.u32le", "uint32", [1, 1]);
  const centers64 = await addBinary(files, "sampling/browser/mesh.cell-centers.f64le", "float64", centers);
  const a64 = await addBinary(files, "sampling/browser/A.cells.f64le", "float64", aValues);
  const a32 = await addBinary(files, "sampling/browser/A.cells.f32le", "float32", aValues);
  const b64 = await addBinary(files, "sampling/browser/B.cells.f64le", "float64", bValues);
  const b32 = await addBinary(files, "sampling/browser/B.cells.f32le", "float32", bValues);
  const floatError = (values: number[]): number => {
    const maximum = Math.max(...values.map(Math.abs), 1e-300);
    return Math.max(...values.map((value) => Math.abs(value - Math.fround(value)))) / maximum;
  };
  const positionError = Math.max(...positions.map((value) => Math.abs(value - Math.fround(value))));
  const array = (
    reference: { path: string; sha256: string; byte_length: number; media_type: "application/octet-stream" },
    dtype: "float64" | "float32" | "uint32",
    shape: number[],
    association: "node" | "cell",
    unit: "m" | "1" | "T*m" | "T",
  ) => ({ ...reference, dtype, byte_order: "little-endian" as const, shape, association, unit });
  const sourceField = (
    source: typeof magneticState.fields.magnetic_vector_potential | typeof magneticState.fields.magnetic_flux_density,
    sourceReference: { path: string; sha256: string; byte_length: number },
  ) => ({
    artifact: { ...sourceReference, media_type: "application/json" },
    unit: source.unit,
    association: source.association,
    basis_family: source.basis_family,
    basis_order: source.basis_order,
    value_type: source.value_type,
    component_names: source.component_names,
    topology_sha256: meshReference.sha256,
  });
  const derivedField = (
    key: "magnetic_vector_potential" | "magnetic_flux_density",
    source: ReturnType<typeof sourceField>,
    analysis: ReturnType<typeof array>,
    render: ReturnType<typeof array>,
    observed: number,
  ) => ({
    name: key,
    meaning: key === "magnetic_vector_potential"
      ? "magnetic vector potential sampled inside each tetrahedron"
      : "magnetic flux density sampled inside each tetrahedron",
    unit: source.unit,
    source_association: source.association,
    source_basis_family: source.basis_family,
    source_basis_order: source.basis_order,
    browser_association: "cell" as const,
    component_names: ["x", "y", "z"] as ["x", "y", "z"],
    sample_operation: "MFEM-GridFunction-GetVectorValue-at-reference-tetrahedron-barycentre" as const,
    analysis,
    render,
    render_error: {
      metric: "max-abs-error-over-global-max-abs-analysis" as const,
      observed,
      threshold: 1e-6,
      passed: true as const,
    },
    topology_sha256: meshReference.sha256,
  });
  const authoritativeA = sourceField(magneticState.fields.magnetic_vector_potential, aReference);
  const authoritativeB = sourceField(magneticState.fields.magnetic_flux_density, bReference);
  const samplingIndex: MFEMViewerSamplingIndex = {
    $schema: "schemas/mfem-viewer-sampling-bundle.schema.json",
    schema_version: "mfem-viewer-sampling-bundle/v0",
    id: "synthetic-mfem-viewer-sampling-control",
    status: "synthetic-control-only",
    claim_level: "no-physics-synthetic-sampling-control",
    contract: { ...contractReference, media_type: "application/json" },
    source: {
      request: { ...requestReference, media_type: "application/json" },
      combined_index: { ...combinedReference, media_type: "application/json" },
      magnetics_index: { ...magneticsReference, media_type: "application/json" },
      magnetics_validation_report_sha256: magnetics.validation.report.sha256,
      current_transfer_report_sha256: transferReference.sha256,
      current_field_sha256: currentFieldSha,
      state_id: stateId,
      topology_sha256: meshReference.sha256,
    },
    state: { id: stateId, semiconductor_state_id: stateId, bias: magneticState.bias },
    coordinate_frame: {
      id: "closed-circuit-cartesian",
      handedness: "right-handed",
      axes: ["x", "y", "z"],
      origin_m: [0, 0, 0],
      coordinate_unit: "m",
    },
    runtime: {
      owner: "MFEM",
      version: "4.9",
      commit: "d9d6526cc1749980a2ba1da16e2c1ca1e07d82ec",
      base_image_id: "sha256:2255cb24d160aa61ade1e305a3ba1cba965a86c3ae044169e154c09d4130c5f5",
      sampler_image_id: `sha256:${"a".repeat(64)}`,
      executable_sha256: "b".repeat(64),
      adapter_source_sha256: "61ffeae0a469d0602bb883e62ed6e341575a8db3f82e32cfb2a6612f44253e67",
      runner_source_sha256: "ac76524b561cad8c033ebe83dc3b978006b07a0130eb722775219182d077d5cc",
      mpi_ranks: 1,
      threads: 1,
    },
    authoritative: {
      mesh: { ...meshReference, media_type: "application/json" },
      magnetic_vector_potential: authoritativeA,
      magnetic_flux_density: authoritativeB,
      policy: "native-MFEM-mesh-and-GridFunctions-remain-authoritative",
    },
    browser_mesh: {
      dimension: 3,
      element: "tetrahedron",
      node_count: mfemMesh.nodes_m.length,
      cell_count: mfemMesh.tetrahedra.length,
      positions_analysis: array(positions64, "float64", [mfemMesh.nodes_m.length, 3], "node", "m"),
      positions_render: array(positions32, "float32", [mfemMesh.nodes_m.length, 3], "node", "m"),
      tetrahedra: array(tetrahedra32, "uint32", [mfemMesh.tetrahedra.length, 4], "cell", "1"),
      cell_attributes: array(attributes32, "uint32", [mfemMesh.tetrahedra.length], "cell", "1"),
      cell_centers_analysis: array(centers64, "float64", [mfemMesh.tetrahedra.length, 3], "cell", "m"),
      render_error: { metric: "max-abs-m", observed: positionError, threshold: 1e-7, passed: true },
    },
    fields: {
      magnetic_vector_potential: derivedField(
        "magnetic_vector_potential",
        authoritativeA,
        array(a64, "float64", [2, 3], "cell", "T*m"),
        array(a32, "float32", [2, 3], "cell", "T*m"),
        floatError(aValues),
      ),
      magnetic_flux_density: derivedField(
        "magnetic_flux_density",
        authoritativeB,
        array(b64, "float64", [2, 3], "cell", "T"),
        array(b32, "float32", [2, 3], "cell", "T"),
        floatError(bValues),
      ),
    },
    loading_policy: {
      verify_sha256_before_use: true,
      load_index_before_binary_data: true,
      analysis_probes_float64: true,
      render_values_float32: true,
      analysis_values_authoritative_over_render_values: true,
    },
    rendering_policy: {
      mesh_faithful_cell_samples: true,
      renderer_may_repair: false,
      field_lines_available: false,
      streamline_generation: "forbidden-no-validated-integrator",
    },
    validation: {
      status: "characterized-control",
      gates: Array.from({ length: 10 }, (_, gate) => ({ id: `synthetic-sampling-gate-${gate}`, passed: true as const })),
      observables: { ...observablesReference, media_type: "application/json" },
    },
    limitations: [
      "Synthetic sampling control; no physics claim.",
      "Native fields remain authoritative.",
      "Float32 is render-only.",
      "No field lines are available.",
    ],
  };
  files.set("mfem-viewer-sampling-index.json", jsonBytes(samplingIndex));
  return { index, samplingIndex, files, magneticA, magneticB };
}

export function fixtureFetcher(
  fixture: Combined3DTestFixture,
  requests: string[] = [],
): (input: RequestInfo | URL, init?: RequestInit) => Promise<Response> {
  return async (input, init) => {
    const url = new URL(input instanceof Request ? input.url : input.toString());
    requests.push(url.pathname);
    if (url.pathname.endsWith("/combined-index.json")) return Response.json(fixture.index);
    const marker = "/combined-fixture/";
    const offset = url.pathname.indexOf(marker);
    if (offset < 0) return new Response("not found", { status: 404 });
    const path = url.pathname.slice(offset + marker.length);
    const payload = fixture.files.get(path);
    if (payload === undefined) return new Response("not found", { status: 404 });
    const range = new Headers(init?.headers).get("Range");
    if (range !== null && range !== `bytes=0-${payload.byteLength - 1}`) return new Response("bad range", { status: 416 });
    return new Response(payload.slice().buffer, {
      status: range === null ? 200 : 206,
      headers: range === null ? { "Content-Type": path.endsWith(".json") ? "application/json" : "application/octet-stream" } : {
        "Content-Type": "application/octet-stream",
        "Content-Range": `bytes 0-${payload.byteLength - 1}/${payload.byteLength}`,
      },
    });
  };
}

export async function rehashFixtureFile(fixture: Combined3DTestFixture, path: string): Promise<string> {
  return sha256(fixture.files.get(path)!);
}
