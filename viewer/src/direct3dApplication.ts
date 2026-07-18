import * as THREE from "three";
import { OrbitControls } from "three/addons/controls/OrbitControls.js";

import {
  Direct3DBundleLoader,
  probeDirect3DNode,
  probeDirect3DVector,
} from "./direct3dBundle";
import {
  createDirect3DScalarMesh,
  type Direct3DScalarMesh,
} from "./direct3dGeometry";
import {
  DIRECT_3D_NODE_FIELD_KEYS,
  DIRECT_3D_VECTOR_FIELD_KEYS,
  type Direct3DNodeFieldKey,
  type Direct3DVectorComponent,
  type Direct3DVectorFieldKey,
  type LoadedDirect3DMesh,
  type LoadedDirect3DState,
} from "./direct3dTypes";
import { displayDomain, inverseDisplayValue, transformLabel } from "./fieldDisplay";
import { formatScientific } from "./fieldBundle";
import type { Field } from "./types";

type Direct3DDisplayKey =
  | Direct3DNodeFieldKey
  | `${Direct3DVectorFieldKey}:${Direct3DVectorComponent}`;

const VECTOR_COMPONENTS: Direct3DVectorComponent[] = ["x", "y", "z", "magnitude"];

function element<T extends Element = HTMLElement>(id: string): T {
  const found = document.getElementById(id);
  if (found === null) throw new Error(`missing UI element #${id}`);
  return found as unknown as T;
}

function rawLegendValue(value: number): string {
  return value === 0 ? "0" : value.toExponential(3);
}

function displayField(state: LoadedDirect3DState, key: Direct3DNodeFieldKey): Field {
  const descriptor = state.nodeFields[key].descriptor;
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

function vectorSelection(key: Direct3DDisplayKey): {
  field: Direct3DVectorFieldKey;
  component: Direct3DVectorComponent;
} | null {
  if (!key.includes(":")) return null;
  const [field, component] = key.split(":");
  if (
    !(DIRECT_3D_VECTOR_FIELD_KEYS as readonly string[]).includes(field!) ||
    !(VECTOR_COMPONENTS as readonly string[]).includes(component!)
  ) {
    throw new Error(`unsupported direct-3D vector selection ${key}`);
  }
  return {
    field: field as Direct3DVectorFieldKey,
    component: component as Direct3DVectorComponent,
  };
}

function vectorDisplayField(
  state: LoadedDirect3DState,
  fieldKey: Direct3DVectorFieldKey,
  component: Direct3DVectorComponent,
): Field {
  const field = state.vectorFields[fieldKey];
  let minimum = Infinity;
  let maximum = -Infinity;
  for (let index = 0; index < field.analysisValues.length; index += 3) {
    const vector: [number, number, number] = [
      field.analysisValues[index]!,
      field.analysisValues[index + 1]!,
      field.analysisValues[index + 2]!,
    ];
    const value = component === "magnitude"
        ? Math.hypot(...vector)
        : vector[component === "x" ? 0 : component === "y" ? 1 : 2];
    minimum = Math.min(minimum, value);
    maximum = Math.max(maximum, value);
  }
  const symbol = component === "magnitude" ? `|${field.descriptor.symbol}|` : `${field.descriptor.symbol}_${component}`;
  return {
    name: `${field.descriptor.name} ${component === "magnitude" ? "magnitude" : `${component} component`}`,
    symbol,
    association: "edge",
    unit: field.descriptor.unit,
    basis_order: field.descriptor.basis_order,
    value_type: "float64",
    values: [],
    min: minimum,
    max: maximum,
    display_transform: component === "magnitude" ? "linear" : "signed-log10",
  };
}

function solverLabel(loader: Direct3DBundleLoader): string {
  const solver = loader.index.provenance.solver;
  const name = typeof solver.name === "string" ? solver.name : "declared solver";
  const version = typeof solver.version === "string" ? ` ${solver.version}` : "";
  return `${name}${version}`;
}

export async function renderDirect3DApplication(
  loader: Direct3DBundleLoader,
): Promise<void> {
  const mesh = await loader.loadMesh();
  const defaultStateDescriptor =
    loader.index.states.find((state) => state.id === "equilibrium") ?? loader.index.states[0]!;
  let state = await loader.loadState(defaultStateDescriptor.id);

  document.body.classList.add("direct-3d-mode");
  document.querySelector<HTMLElement>(".plots")!.hidden = true;
  document.querySelector("h1")!.textContent = "Direct 3D p-n junction field viewer";
  const notice = document.querySelector<HTMLElement>("[data-testid='symmetry-label']");
  if (notice === null) throw new Error("missing direct/symmetry provenance notice");
  notice.querySelector("strong")!.textContent = "Direct 3D solve";
  notice.querySelector("span:last-child")!.textContent =
    `Mesh-refined tetrahedral solution from ${solverLabel(loader)}; no symmetry extrusion`;
  notice.dataset.solveGeometry = "direct-3d";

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
  element("geometry-control").hidden = false;
  for (const descriptor of loader.index.states) {
    const option = document.createElement("option");
    option.value = descriptor.id;
    option.textContent = `${descriptor.id} · ${descriptor.bias.anode_minus_cathode_v.toFixed(1)} V`;
    stateSelect.append(option);
  }
  stateSelect.value = state.descriptor.id;
  for (const key of DIRECT_3D_NODE_FIELD_KEYS) {
    const descriptor = state.nodeFields[key].descriptor;
    const option = document.createElement("option");
    option.value = key;
    option.textContent = `${descriptor.name} · ${descriptor.symbol}`;
    option.dataset.unit = descriptor.unit;
    option.dataset.association = descriptor.association;
    fieldSelect.append(option);
  }
  for (const key of DIRECT_3D_VECTOR_FIELD_KEYS) {
    const descriptor = state.vectorFields[key].descriptor;
    for (const component of VECTOR_COMPONENTS) {
      const option = document.createElement("option");
      option.value = `${key}:${component}`;
      option.textContent = `${descriptor.name} · ${component === "magnitude" ? `|${descriptor.symbol}|` : `${descriptor.symbol}_${component}`} · probe only`;
      option.dataset.unit = descriptor.unit;
      option.dataset.association = descriptor.association;
      option.dataset.renderAvailable = "false";
      fieldSelect.append(option);
    }
  }
  fieldSelect.value = "electron_density";
  for (const geometry of [mesh.surface, ...mesh.cutPlanes]) {
    const option = document.createElement("option");
    option.value = geometry.id;
    option.textContent = geometry.label;
    option.dataset.source = geometry.source;
    geometrySelect.append(option);
  }
  geometrySelect.value = "surface";

  const slider = element<HTMLInputElement>("probe-slider");
  let rendered: Direct3DScalarMesh | undefined;
  let selectionGeneration = 0;

  const selectedField = (): Direct3DDisplayKey =>
    fieldSelect.value as Direct3DDisplayKey;

  const updateProbe = (): void => {
    const vector = vectorSelection(selectedField());
    const output = element<HTMLOutputElement>("probe-value");
    if (vector !== null) {
      const count = mesh.elementEdges.length;
      const sample = Math.min(
        count - 1,
        Math.round((Number(slider.value) / Number(slider.max)) * (count - 1)),
      );
      const probe = probeDirect3DVector(mesh, state, vector.field, sample, vector.component);
      output.value = formatScientific(probe.value, probe.unit);
      output.dataset.rawValue = probe.value.toPrecision(17);
      output.dataset.association = probe.association;
      output.dataset.sampleIndex = String(probe.elementEdgeIndex);
      output.dataset.field = probe.fieldKey;
      output.dataset.component = probe.component;
      output.dataset.sourceDtype = probe.sourceDtype;
      output.dataset.geometry = "analysis-element-edge";
      output.dataset.xM = probe.coordinateM[0].toPrecision(17);
      output.dataset.yM = probe.coordinateM[1].toPrecision(17);
      output.dataset.zM = probe.coordinateM[2].toPrecision(17);
      element("probe-position").textContent = probe.coordinateM
        .map((value) => `${(value * 1e6).toFixed(3)}`)
        .join(", ") + " µm";
      element("probe-association").textContent =
        `Exact ${probe.component} value from authoritative float64-le element-edge ${probe.elementEdgeIndex} ` +
        `(tetrahedron ${probe.tetrahedronIndex}, local edge ${probe.localEdgeIndex}, global edge ${probe.globalEdgeIndex}). ` +
        `Position is the owning mesh edge midpoint; no node reassociation or browser interpolation. ` +
        `Source: ${probe.sourceOperation}. Orientation: ${probe.orientation}.`;
      return;
    }
    if (rendered === undefined) return;
    const localCount = rendered.geometry.globalNodeIndices.length;
    const localNode = Math.min(
      localCount - 1,
      Math.round((Number(slider.value) / Number(slider.max)) * (localCount - 1)),
    );
    const globalNode = rendered.geometry.globalNodeIndices[localNode]!;
    const probe = probeDirect3DNode(mesh, state, selectedField() as Direct3DNodeFieldKey, globalNode);
    output.value = formatScientific(probe.value, probe.unit);
    output.dataset.rawValue = probe.value.toPrecision(17);
    output.dataset.association = probe.association;
    output.dataset.sampleIndex = String(probe.globalNodeIndex);
    output.dataset.field = probe.fieldKey;
    output.dataset.sourceDtype = probe.sourceDtype;
    output.dataset.geometry = rendered.geometry.id;
    output.dataset.xM = probe.coordinateM[0].toPrecision(17);
    output.dataset.yM = probe.coordinateM[1].toPrecision(17);
    output.dataset.zM = probe.coordinateM[2].toPrecision(17);
    element("probe-position").textContent = probe.coordinateM
      .map((value) => `${(value * 1e6).toFixed(3)}`)
      .join(", ") + " µm";
    element("probe-association").textContent =
      `Exact global node ${globalNode}; authoritative node-associated float64-le analysis value. ` +
      "Float32 is used only for colour rendering.";
  };

  const installSelection = (): void => {
    if (rendered !== undefined) {
      scene.remove(rendered.mesh);
      rendered.mesh.geometry.dispose();
      rendered.mesh.material.dispose();
    }
    rendered = undefined;
    const key = selectedField();
    const vector = vectorSelection(key);
    if (vector !== null) {
      const field = vectorDisplayField(state, vector.field, vector.component);
      const descriptor = state.vectorFields[vector.field].descriptor;
      element("field-name").textContent = `${field.name} · ${field.symbol}`;
      element("field-metadata").textContent =
        `element-edge-associated · basis order ${descriptor.basis_order} · authoritative float64-le · numeric probe only`;
      element("legend-transform").textContent = "No colour render";
      element("legend-units").textContent = field.unit;
      element("legend-min").textContent = rawLegendValue(field.min);
      element("legend-max").textContent = rawLegendValue(field.max);
      element("legend-zero").hidden = field.min >= 0 || field.max <= 0;
      element("legend-gradient").className = "legend-gradient unavailable";
      element("legend-disclosure").textContent =
        `Exact selected-component extrema: ${rawLegendValue(field.min)} to ${rawLegendValue(field.max)} ${field.unit}. ` +
        "The upstream schema provides float64 element-edge analysis values and deliberately no render payload; this view therefore exposes exact probes without colouring, averaging, or reassociating the field.";
      element("profile-association").textContent = "element-edge float64 probe; no render resampling";
      element("geometry-control").hidden = true;
      canvas.dataset.geometry = "analysis-element-edge";
      canvas.dataset.geometryNodeCount = String(mesh.nodes.length / 3);
      canvas.dataset.geometryTriangleCount = "0";
      canvas.dataset.renderAssociation = "none-analysis-only";
      canvas.dataset.renderDtype = "none";
      updateProbe();
      return;
    }
    element("geometry-control").hidden = false;
    rendered = createDirect3DScalarMesh(mesh, state, key as Direct3DNodeFieldKey, geometrySelect.value);
    scene.add(rendered.mesh);
    const field = displayField(state, key as Direct3DNodeFieldKey);
    const conversion = state.nodeFields[key as Direct3DNodeFieldKey].descriptor.render!.conversion;
    element("field-name").textContent = `${field.name} · ${field.symbol}`;
    element("field-metadata").textContent =
      "node-associated · basis order 1 · authoritative float64-le / derived float32-le render";
    element("legend-transform").textContent = transformLabel(field);
    element("legend-units").textContent = field.unit;
    const domain = displayDomain(field);
    element("legend-min").textContent = rawLegendValue(inverseDisplayValue(field, domain.minimum));
    element("legend-max").textContent = rawLegendValue(inverseDisplayValue(field, domain.maximum));
    const zero = element("legend-zero");
    zero.hidden = !domain.diverging;
    element("legend-gradient").className = domain.diverging
      ? "legend-gradient diverging"
      : "legend-gradient sequential";
    element("legend-disclosure").textContent =
      `Exact raw extrema: ${rawLegendValue(field.min)} to ${rawLegendValue(field.max)} ${field.unit}. ` +
      `Declared float32 render error: abs ≤ ${conversion.maximum_abs_reconstruction_error.toExponential(3)}, ` +
      `floor-relative ≤ ${conversion.maximum_floor_relative_reconstruction_error.toExponential(3)}. ` +
      "Probes always read the float64 analysis chunk.";
    element("profile-association").textContent = "not resampled";
    canvas.dataset.geometry = rendered.geometry.id;
    canvas.dataset.geometryNodeCount = String(rendered.geometry.globalNodeIndices.length);
    canvas.dataset.geometryTriangleCount = String(rendered.geometry.triangles.length / 3);
    canvas.dataset.renderAssociation = "node";
    canvas.dataset.renderDtype = "float32-le";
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
  fieldSelect.addEventListener("change", installSelection);
  geometrySelect.addEventListener("change", () => {
    if (vectorSelection(selectedField()) === null) installSelection();
  });
  stateSelect.addEventListener("change", () => {
    const generation = ++selectionGeneration;
    stateSelect.disabled = true;
    void loader
      .loadState(stateSelect.value)
      .then((loaded) => {
        if (generation !== selectionGeneration) return;
        state = loaded;
        installSelection();
      })
      .catch(rejectRuntimeState)
      .finally(() => {
        if (generation === selectionGeneration) stateSelect.disabled = false;
      });
  });

  const raycaster = new THREE.Raycaster();
  const pointer = new THREE.Vector2();
  canvas.addEventListener("pointerdown", (event) => {
    if (rendered === undefined) return;
    const bounds = canvas.getBoundingClientRect();
    pointer.x = ((event.clientX - bounds.left) / bounds.width) * 2 - 1;
    pointer.y = -((event.clientY - bounds.top) / bounds.height) * 2 + 1;
    raycaster.setFromCamera(pointer, camera);
    const hit = raycaster.intersectObject(rendered.mesh, false)[0];
    if (hit?.face === null || hit?.face === undefined) return;
    const candidates = [hit.face.a, hit.face.b, hit.face.c];
    const position = rendered.mesh.geometry.getAttribute("position");
    const nearest = candidates.reduce((best, candidate) => {
      const bestDistance = hit.point.distanceTo(
        new THREE.Vector3().fromBufferAttribute(position, best),
      );
      const candidateDistance = hit.point.distanceTo(
        new THREE.Vector3().fromBufferAttribute(position, candidate),
      );
      return candidateDistance < bestDistance ? candidate : best;
    });
    slider.value = String(
      Math.round((nearest / Math.max(rendered.geometry.globalNodeIndices.length - 1, 1)) * Number(slider.max)),
    );
    updateProbe();
  });

  const resize = (): void => {
    renderer.setSize(viewport.clientWidth, viewport.clientHeight, false);
    camera.aspect = viewport.clientWidth / viewport.clientHeight;
    camera.updateProjectionMatrix();
  };
  new ResizeObserver(resize).observe(viewport);
  resize();

  element("solver-version").textContent = solverLabel(loader);
  element("mesh-size").textContent =
    `${loader.index.mesh.counts.nodes} nodes · ${loader.index.mesh.counts.tetrahedra} tetrahedra`;
  element("gate-count").textContent = `${loader.index.validation.gates.length} passed`;
  const status = element("status-badge");
  status.textContent = "Accepted";
  status.className = "status accepted";
  installSelection();

  renderer.setAnimationLoop(() => {
    controls.update();
    renderer.render(scene, camera);
    canvas.dataset.rendererReady = "true";
  });
}
