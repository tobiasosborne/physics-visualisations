import * as THREE from "three";
import { OrbitControls } from "three/addons/controls/OrbitControls.js";

import {
  probeDirect3DNode,
  probeDirect3DVector,
} from "./direct3dBundle";
import { createDirect3DScalarMesh, type Direct3DScalarMesh } from "./direct3dGeometry";
import {
  DIRECT_3D_NODE_FIELD_KEYS,
  DIRECT_3D_VECTOR_FIELD_KEYS,
  type Direct3DNodeFieldKey,
  type Direct3DVectorComponent,
  type Direct3DVectorFieldKey,
} from "./direct3dTypes";
import { Combined3DBundleLoader } from "./combined3dBundle";
import { createMagneticCentroidGlyphs, type MagneticCentroidGlyphs } from "./combined3dGeometry";
import type { LoadedCombinedState } from "./combined3dTypes";
import { probeMFEMSample } from "./mfemSamplingBundle";
import type {
  LoadedMFEMViewerSampling,
  MagneticComponent,
  MagneticFieldKey,
} from "./mfemSamplingTypes";
import { displayDomain, inverseDisplayValue, transformLabel } from "./fieldDisplay";
import { formatScientific } from "./fieldBundle";
import type { Field } from "./types";

type SemiconductorVectorSelection = {
  domain: "semiconductor-vector";
  field: Direct3DVectorFieldKey;
  component: Direct3DVectorComponent;
};
type MagneticSelection = {
  domain: "magnetics";
  field: MagneticFieldKey;
  component: MagneticComponent;
};
type CombinedSelection =
  | { domain: "semiconductor-node"; field: Direct3DNodeFieldKey }
  | SemiconductorVectorSelection
  | MagneticSelection
  | { domain: "current-transfer-blocked" };

const COMPONENTS: MagneticComponent[] = ["x", "y", "z", "magnitude"];
const TRANSFER_OPTION = "current-transfer:closed_circuit_total_conventional_current_density";

function element<T extends Element = HTMLElement>(id: string): T {
  const found = document.getElementById(id);
  if (found === null) throw new Error(`missing UI element #${id}`);
  return found as unknown as T;
}

function rawLegendValue(value: number): string {
  return value === 0 ? "0" : value.toExponential(3);
}

function parseSelection(value: string): CombinedSelection {
  if ((DIRECT_3D_NODE_FIELD_KEYS as readonly string[]).includes(value)) {
    return { domain: "semiconductor-node", field: value as Direct3DNodeFieldKey };
  }
  if (value.startsWith("semiconductor:")) {
    const [, field, component] = value.split(":");
    if (
      (DIRECT_3D_VECTOR_FIELD_KEYS as readonly string[]).includes(field!) &&
      (COMPONENTS as readonly string[]).includes(component!)
    ) {
      return {
        domain: "semiconductor-vector",
        field: field as Direct3DVectorFieldKey,
        component: component as Direct3DVectorComponent,
      };
    }
  }
  if (value.startsWith("magnetics:")) {
    const [, field, component] = value.split(":");
    if (
      ["magnetic_vector_potential", "magnetic_flux_density"].includes(field!) &&
      (COMPONENTS as readonly string[]).includes(component!)
    ) {
      return {
        domain: "magnetics",
        field: field as MagneticFieldKey,
        component: component as MagneticComponent,
      };
    }
  }
  if (value === TRANSFER_OPTION) return { domain: "current-transfer-blocked" };
  throw new Error(`unsupported combined viewer field selection ${value}`);
}

function nodeField(state: LoadedCombinedState, key: Direct3DNodeFieldKey): Field {
  const descriptor = state.semiconductorState.nodeFields[key].descriptor;
  return {
    name: descriptor.name,
    symbol: descriptor.symbol,
    association: "node",
    unit: descriptor.unit,
    basis_order: 1,
    value_type: "float64",
    values: [],
    min: descriptor.component_min[0]!,
    max: descriptor.component_max[0]!,
    display_transform: descriptor.display_transform,
  };
}

function vectorField(
  state: LoadedCombinedState,
  selection: SemiconductorVectorSelection,
): Field {
  const loaded = state.semiconductorState.vectorFields[selection.field];
  let minimum = Infinity;
  let maximum = -Infinity;
  for (let index = 0; index < loaded.analysisValues.length; index += 3) {
    const vector: [number, number, number] = [
      loaded.analysisValues[index]!,
      loaded.analysisValues[index + 1]!,
      loaded.analysisValues[index + 2]!,
    ];
    const value = selection.component === "magnitude"
        ? Math.hypot(...vector)
        : vector[selection.component === "x" ? 0 : selection.component === "y" ? 1 : 2];
    minimum = Math.min(minimum, value);
    maximum = Math.max(maximum, value);
  }
  const symbol = selection.component === "magnitude"
    ? `|${loaded.descriptor.symbol}|`
    : `${loaded.descriptor.symbol}_${selection.component}`;
  return {
    name: `${loaded.descriptor.name} ${selection.component === "magnitude" ? "magnitude" : `${selection.component} component`}`,
    symbol,
    association: "edge",
    unit: loaded.descriptor.unit,
    basis_order: loaded.descriptor.basis_order,
    value_type: "float64",
    values: [],
    min: minimum,
    max: maximum,
    display_transform: selection.component === "magnitude" ? "linear" : "signed-log10",
  };
}

function disposeDirect(rendered: Direct3DScalarMesh | undefined, scene: THREE.Scene): void {
  if (rendered === undefined) return;
  scene.remove(rendered.mesh);
  rendered.mesh.geometry.dispose();
  rendered.mesh.material.dispose();
}

function disposeMagnetic(rendered: MagneticCentroidGlyphs | undefined, scene: THREE.Scene): void {
  if (rendered === undefined) return;
  scene.remove(rendered.mesh);
  rendered.mesh.geometry.dispose();
  rendered.mesh.material.dispose();
}

export async function renderCombined3DApplication(loader: Combined3DBundleLoader): Promise<void> {
  const mapping = loader.indexes.combined.states[0]!;
  let state = await loader.loadState(mapping.id);
  let magnetics: LoadedMFEMViewerSampling | undefined;

  document.body.classList.add("direct-3d-mode", "combined-3d-mode");
  document.querySelector<HTMLElement>(".plots")!.hidden = true;
  document.querySelector("h1")!.textContent = "Combined diode and self-field viewer";
  const eyebrow = document.querySelector<HTMLElement>(".eyebrow");
  if (eyebrow !== null) eyebrow.textContent = "Content-addressed semiconductor + MFEM viewer";
  const notice = document.querySelector<HTMLElement>("[data-testid='symmetry-label']");
  if (notice === null) throw new Error("missing combined provenance notice");
  notice.dataset.solveGeometry = "combined-direct-3d";
  if (loader.testOnlySynthetic) {
    notice.classList.add("test-control-notice");
    notice.querySelector("strong")!.textContent = "Synthetic viewer control · no physics";
    notice.querySelector("span:last-child")!.textContent =
      "Development-only schema/hash/association test fixture; forbidden in production combined3d mode";
  } else {
    notice.querySelector("strong")!.textContent = "Accepted direct 3D + closed-circuit self-field";
    notice.querySelector("span:last-child")!.textContent =
      "One exact solved state; identity SI frame; no symmetry extrusion or inferred magnetic bias";
  }
  notice.dataset.viewerLimitations = loader.hasMagneticSampling
    ? "transferred H(div) J remains blocked pending a governed browser-sampling contract"
    : "A/B require an explicit accepted mfem-viewer-sampling-bundle/v0; transferred H(div) J has no browser-sampling contract";

  const canvas = element<HTMLCanvasElement>("field-canvas");
  const viewport = canvas.parentElement;
  if (viewport === null) throw new Error("canvas has no viewport");
  const renderer = new THREE.WebGLRenderer({ canvas, antialias: true });
  renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
  renderer.outputColorSpace = THREE.SRGBColorSpace;
  const scene = new THREE.Scene();
  scene.background = new THREE.Color("#071111");
  const camera = new THREE.PerspectiveCamera(34, 1, 0.01, 100);
  camera.position.set(3.4, 2.5, 3.1);
  const controls = new OrbitControls(camera, canvas);
  controls.enableDamping = true;
  controls.target.set(0, 0, 0);
  controls.minDistance = 1.2;
  controls.maxDistance = 12;
  const grid = new THREE.GridHelper(4, 16, "#1d4a46", "#102b29");
  grid.position.y = -1.25;
  scene.add(grid);

  const stateSelect = element<HTMLSelectElement>("state-select");
  const fieldSelect = element<HTMLSelectElement>("field-select");
  const geometrySelect = element<HTMLSelectElement>("geometry-select");
  stateSelect.replaceChildren();
  fieldSelect.replaceChildren();
  geometrySelect.replaceChildren();
  const stateOption = document.createElement("option");
  stateOption.value = mapping.id;
  stateOption.textContent = `${mapping.id} · ${mapping.bias.anode_minus_cathode_v.toFixed(1)} V`;
  stateSelect.append(stateOption);
  stateSelect.value = mapping.id;
  for (const key of DIRECT_3D_NODE_FIELD_KEYS) {
    const descriptor = state.semiconductorState.nodeFields[key].descriptor;
    const option = document.createElement("option");
    option.value = key;
    option.textContent = `Semiconductor · ${descriptor.name} · ${descriptor.symbol}`;
    option.dataset.domain = "semiconductor";
    option.dataset.unit = descriptor.unit;
    option.dataset.association = descriptor.association;
    fieldSelect.append(option);
  }
  for (const key of DIRECT_3D_VECTOR_FIELD_KEYS) {
    const descriptor = state.semiconductorState.vectorFields[key].descriptor;
    for (const component of COMPONENTS) {
      const option = document.createElement("option");
      option.value = `semiconductor:${key}:${component}`;
      option.textContent = `Semiconductor · ${descriptor.symbol} ${component} · exact probe only`;
      option.dataset.domain = "semiconductor";
      option.dataset.unit = descriptor.unit;
      option.dataset.association = descriptor.association;
      option.dataset.renderAvailable = "false";
      fieldSelect.append(option);
    }
  }
  const transferOption = document.createElement("option");
  transferOption.value = TRANSFER_OPTION;
  transferOption.textContent = "Current transfer · J · unavailable: no governed browser samples";
  transferOption.disabled = true;
  transferOption.dataset.domain = "current-transfer";
  transferOption.dataset.unit = "A/m^2";
  transferOption.dataset.association = "Raviart-Thomas-Hdiv-grid-function";
  transferOption.dataset.blockedReason = "missing-current-transfer-viewer-sampling-contract";
  fieldSelect.append(transferOption);
  for (const field of ["magnetic_vector_potential", "magnetic_flux_density"] as const) {
    const descriptor = loader.indexes.magnetics.states[0]!.fields[field];
    for (const component of COMPONENTS) {
      const option = document.createElement("option");
      option.value = `magnetics:${field}:${component}`;
      const symbol = field === "magnetic_vector_potential" ? "A" : "B";
      option.textContent = `Magnetics · ${symbol} ${component}${loader.hasMagneticSampling ? "" : " · unavailable: sampling index absent"}`;
      option.disabled = !loader.hasMagneticSampling;
      option.dataset.domain = "magnetics";
      option.dataset.unit = descriptor.unit;
      option.dataset.association = descriptor.association;
      if (!loader.hasMagneticSampling) option.dataset.blockedReason = "accepted-sampling-index-not-supplied";
      fieldSelect.append(option);
    }
  }
  fieldSelect.value = "electron_density";
  for (const geometry of [state.semiconductorMesh.surface, ...state.semiconductorMesh.cutPlanes]) {
    const option = document.createElement("option");
    option.value = geometry.id;
    option.textContent = geometry.label;
    option.dataset.source = geometry.source;
    geometrySelect.append(option);
  }
  geometrySelect.value = "surface";
  element("geometry-control").hidden = false;

  const slider = element<HTMLInputElement>("probe-slider");
  let renderedDirect: Direct3DScalarMesh | undefined;
  let renderedMagnetic: MagneticCentroidGlyphs | undefined;
  let selectionGeneration = 0;

  const selected = (): CombinedSelection => parseSelection(fieldSelect.value);

  const updateProbe = (): void => {
    const selection = selected();
    const output = element<HTMLOutputElement>("probe-value");
    if (selection.domain === "magnetics") {
      if (magnetics === undefined) return;
      const cells = magnetics.index.browser_mesh.cell_count;
      const cell = Math.min(cells - 1, Math.round((Number(slider.value) / Number(slider.max)) * (cells - 1)));
      const probe = probeMFEMSample(magnetics, selection.field, selection.component, cell);
      output.value = formatScientific(probe.value, probe.unit);
      output.dataset.rawValue = probe.value.toPrecision(17);
      output.dataset.association = probe.browserAssociation;
      output.dataset.sourceAssociation = probe.sourceAssociation;
      output.dataset.sampleIndex = String(cell);
      output.dataset.field = probe.field;
      output.dataset.component = probe.component;
      output.dataset.sourceDtype = probe.sourceDtype;
      output.dataset.xM = probe.coordinateM[0].toPrecision(17);
      output.dataset.yM = probe.coordinateM[1].toPrecision(17);
      output.dataset.zM = probe.coordinateM[2].toPrecision(17);
      element("probe-position").textContent = probe.coordinateM.map((coordinate) => `${(coordinate * 1e6).toFixed(3)}`).join(", ") + " µm";
      element("probe-association").textContent =
        `Exact float64 ${probe.component} probe at MFEM-evaluated cell ${cell}; source ${probe.sourceBasisFamily} order ${probe.sourceBasisOrder} ` +
        `${probe.sourceAssociation}, sampled at the reference-tetrahedron barycentre. No browser interpolation.`;
      return;
    }
    if (selection.domain === "semiconductor-vector") {
      const count = state.semiconductorMesh.elementEdges.length;
      const sample = Math.min(count - 1, Math.round((Number(slider.value) / Number(slider.max)) * (count - 1)));
      const probe = probeDirect3DVector(
        state.semiconductorMesh,
        state.semiconductorState,
        selection.field,
        sample,
        selection.component,
      );
      output.value = formatScientific(probe.value, probe.unit);
      output.dataset.rawValue = probe.value.toPrecision(17);
      output.dataset.association = probe.association;
      output.dataset.sourceAssociation = probe.association;
      output.dataset.sampleIndex = String(probe.elementEdgeIndex);
      output.dataset.field = probe.fieldKey;
      output.dataset.component = probe.component;
      output.dataset.sourceDtype = probe.sourceDtype;
      output.dataset.xM = probe.coordinateM[0].toPrecision(17);
      output.dataset.yM = probe.coordinateM[1].toPrecision(17);
      output.dataset.zM = probe.coordinateM[2].toPrecision(17);
      element("probe-position").textContent = probe.coordinateM.map((coordinate) => `${(coordinate * 1e6).toFixed(3)}`).join(", ") + " µm";
      element("probe-association").textContent =
        `Exact authoritative float64-le ${probe.component} value at element-edge ${probe.elementEdgeIndex} ` +
        `(tetrahedron-local ownership preserved); mesh-edge midpoint is shown only as the probe position. ` +
        `No node reassociation or browser interpolation. Source: ${probe.sourceOperation}. Orientation: ${probe.orientation}.`;
      return;
    }
    if (selection.domain !== "semiconductor-node" || renderedDirect === undefined) return;
    const localCount = renderedDirect.geometry.globalNodeIndices.length;
    const localNode = Math.min(localCount - 1, Math.round((Number(slider.value) / Number(slider.max)) * (localCount - 1)));
    const globalNode = renderedDirect.geometry.globalNodeIndices[localNode]!;
    const probe = probeDirect3DNode(state.semiconductorMesh, state.semiconductorState, selection.field, globalNode);
    output.value = formatScientific(probe.value, probe.unit);
    output.dataset.rawValue = probe.value.toPrecision(17);
    output.dataset.association = probe.association;
    output.dataset.sourceAssociation = probe.association;
    output.dataset.sampleIndex = String(probe.globalNodeIndex);
    output.dataset.field = probe.fieldKey;
    output.dataset.sourceDtype = probe.sourceDtype;
    output.dataset.xM = probe.coordinateM[0].toPrecision(17);
    output.dataset.yM = probe.coordinateM[1].toPrecision(17);
    output.dataset.zM = probe.coordinateM[2].toPrecision(17);
    element("probe-position").textContent = probe.coordinateM.map((coordinate) => `${(coordinate * 1e6).toFixed(3)}`).join(", ") + " µm";
    element("probe-association").textContent =
      `Exact global node ${globalNode}; authoritative node-associated float64-le semiconductor value. Float32 is used only for colour rendering.`;
  };

  const updateLegend = (field: Field, disclosure: string, renderAvailable = true): void => {
    element("field-name").textContent = `${field.name} · ${field.symbol}`;
    element("legend-transform").textContent = renderAvailable ? transformLabel(field) : "No colour render";
    element("legend-units").textContent = field.unit;
    if (renderAvailable) {
      const domain = displayDomain(field);
      element("legend-min").textContent = rawLegendValue(inverseDisplayValue(field, domain.minimum));
      element("legend-max").textContent = rawLegendValue(inverseDisplayValue(field, domain.maximum));
      element("legend-zero").hidden = !domain.diverging;
      element("legend-gradient").className = domain.diverging ? "legend-gradient diverging" : "legend-gradient sequential";
    } else {
      element("legend-min").textContent = rawLegendValue(field.min);
      element("legend-max").textContent = rawLegendValue(field.max);
      element("legend-zero").hidden = field.min >= 0 || field.max <= 0;
      element("legend-gradient").className = "legend-gradient unavailable";
    }
    element("legend-disclosure").textContent = disclosure;
  };

  const installSemiconductor = (): void => {
    disposeDirect(renderedDirect, scene);
    disposeMagnetic(renderedMagnetic, scene);
    renderedDirect = undefined;
    renderedMagnetic = undefined;
    const selection = selected();
    if (selection.domain === "semiconductor-vector") {
      const field = vectorField(state, selection);
      const descriptor = state.semiconductorState.vectorFields[selection.field].descriptor;
      element("field-metadata").textContent =
        `semiconductor · element-edge-associated · basis order ${descriptor.basis_order} · authoritative float64-le · numeric probe only`;
      updateLegend(
        field,
        `Exact selected-component extrema: ${rawLegendValue(field.min)} to ${rawLegendValue(field.max)} ${field.unit}. ` +
        "The accepted semiconductor schema provides element-edge float64 analysis and no render payload; no averaging, colouring, or reassociation is performed.",
        false,
      );
      element("profile-association").textContent = "element-edge float64 probe; no render resampling";
      element("geometry-control").hidden = true;
      canvas.dataset.domain = "semiconductor";
      canvas.dataset.geometry = "analysis-element-edge";
      canvas.dataset.geometryNodeCount = String(state.semiconductorMesh.nodes.length / 3);
      canvas.dataset.geometryTriangleCount = "0";
      canvas.dataset.renderAssociation = "none-analysis-only";
      canvas.dataset.renderDtype = "none";
      updateProbe();
      return;
    }
    if (selection.domain !== "semiconductor-node") {
      throw new Error("selected field is not an available semiconductor field");
    }
    renderedDirect = createDirect3DScalarMesh(
      state.semiconductorMesh,
      state.semiconductorState,
      selection.field,
      geometrySelect.value,
    );
    scene.add(renderedDirect.mesh);
    const field = nodeField(state, selection.field);
    const conversion = state.semiconductorState.nodeFields[selection.field].descriptor.render!.conversion;
    element("field-metadata").textContent =
      "semiconductor · node-associated · basis order 1 · authoritative float64-le / derived float32-le render";
    updateLegend(
      field,
      `Exact raw extrema: ${rawLegendValue(field.min)} to ${rawLegendValue(field.max)} ${field.unit}. ` +
      `Declared float32 render error: abs ≤ ${conversion.maximum_abs_reconstruction_error.toExponential(3)}, ` +
      `floor-relative ≤ ${conversion.maximum_floor_relative_reconstruction_error.toExponential(3)}. Probes read the float64 analysis chunk.`,
    );
    element("profile-association").textContent = "not resampled";
    element("geometry-control").hidden = false;
    canvas.dataset.domain = "semiconductor";
    canvas.dataset.geometry = renderedDirect.geometry.id;
    canvas.dataset.geometryNodeCount = String(renderedDirect.geometry.globalNodeIndices.length);
    canvas.dataset.geometryTriangleCount = String(renderedDirect.geometry.triangles.length / 3);
    canvas.dataset.renderAssociation = "node";
    canvas.dataset.renderDtype = "float32-le";
    updateProbe();
  };

  const installMagnetic = async (generation: number, selection: MagneticSelection): Promise<void> => {
    const loaded = await loader.loadMagnetics(mapping.id);
    if (generation !== selectionGeneration) return;
    magnetics = loaded;
    disposeDirect(renderedDirect, scene);
    disposeMagnetic(renderedMagnetic, scene);
    renderedDirect = undefined;
    renderedMagnetic = createMagneticCentroidGlyphs(loaded, selection.field, selection.component);
    scene.add(renderedMagnetic.mesh);
    const descriptor = loaded.index.fields[selection.field];
    element("field-metadata").textContent =
      `magnetics · source ${descriptor.source_association} · ${descriptor.source_basis_family} order ${descriptor.source_basis_order} · cell sample float64 / render float32`;
    updateLegend(
      renderedMagnetic.field,
      `Exact float64 sampled extrema: ${rawLegendValue(renderedMagnetic.field.min)} to ${rawLegendValue(renderedMagnetic.field.max)} ${descriptor.unit}. ` +
      `Selected-scalar float32 render error: abs ≤ ${renderedMagnetic.renderError.maximumAbs.toExponential(3)}, ` +
      `global-scale relative ≤ ${renderedMagnetic.renderError.maximumRelativeToGlobalAnalysisMax.toExponential(3)} ` +
      `(bound ${renderedMagnetic.renderError.threshold.toExponential(3)}); probes read float64. ` +
      "Markers are MFEM-evaluated tetrahedron-barycentre samples. No browser interpolation, projection, field-line integration, or particle model.",
    );
    element("profile-association").textContent = "MFEM cell sample; no interpolation";
    element("geometry-control").hidden = true;
    canvas.dataset.domain = "magnetics";
    canvas.dataset.geometry = "mfem-tetrahedron-centroids";
    canvas.dataset.geometryNodeCount = String(loaded.index.browser_mesh.node_count);
    canvas.dataset.geometryTriangleCount = "0";
    canvas.dataset.renderAssociation = `cell-sample-of-${descriptor.source_association}`;
    canvas.dataset.renderDtype = "float32";
    updateProbe();
  };

  const rejectRuntimeState = (error: unknown): void => {
    const message = error instanceof Error ? error.message : String(error);
    canvas.dataset.rendererReady = "false";
    const status = element("status-badge");
    status.textContent = "Rejected";
    status.className = "status rejected";
    const errorPanel = element("render-error");
    errorPanel.textContent = message;
    errorPanel.hidden = false;
  };

  slider.addEventListener("input", updateProbe);
  geometrySelect.addEventListener("change", () => {
    if (selected().domain === "semiconductor-node") installSemiconductor();
  });
  fieldSelect.addEventListener("change", () => {
    const generation = ++selectionGeneration;
    fieldSelect.disabled = true;
    const selection = selected();
    if (selection.domain === "semiconductor-node" || selection.domain === "semiconductor-vector") {
      installSemiconductor();
      fieldSelect.disabled = false;
      return;
    }
    if (selection.domain === "current-transfer-blocked") {
      rejectRuntimeState(new Error("transferred H(div) J cannot render: no governed browser-sampling schema exists"));
      return;
    }
    void installMagnetic(generation, selection).catch(rejectRuntimeState).finally(() => {
      if (generation === selectionGeneration) fieldSelect.disabled = false;
    });
  });
  stateSelect.addEventListener("change", () => {
    const generation = ++selectionGeneration;
    stateSelect.disabled = true;
    void loader.loadState(stateSelect.value).then((loaded) => {
      if (generation !== selectionGeneration) return;
      state = loaded;
      if (selected().domain !== "magnetics") installSemiconductor();
    }).catch(rejectRuntimeState).finally(() => {
      if (generation === selectionGeneration) stateSelect.disabled = false;
    });
  });

  const resize = (): void => {
    renderer.setSize(viewport.clientWidth, viewport.clientHeight, false);
    camera.aspect = viewport.clientWidth / viewport.clientHeight;
    camera.updateProjectionMatrix();
  };
  new ResizeObserver(resize).observe(viewport);
  resize();

  element("solver-version").textContent =
    `DEVSIM + ${loader.indexes.magnetics.provenance.solver.name} ${loader.indexes.magnetics.provenance.solver.version}`;
  element("mesh-size").textContent =
    `${loader.indexes.semiconductor.mesh.counts.nodes} semiconductor nodes · MFEM samples ${loader.hasMagneticSampling ? "available" : "not supplied"}`;
  element("gate-count").textContent =
    `${loader.indexes.combined.validation.gates.length} composition gates · upstream gates hash-linked`;
  const status = element("status-badge");
  status.textContent = loader.testOnlySynthetic ? "Test only" : "Accepted";
  status.className = loader.testOnlySynthetic ? "status test-control" : "status accepted";
  installSemiconductor();

  renderer.setAnimationLoop(() => {
    controls.update();
    renderer.render(scene, camera);
    canvas.dataset.rendererReady = "true";
  });
}
