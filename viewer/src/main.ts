import * as THREE from "three";
import { OrbitControls } from "three/addons/controls/OrbitControls.js";

import {
  displayDomain,
  inverseDisplayValue,
  transformLabel,
} from "./fieldDisplay";
import {
  formatScientific,
  parseFieldBundle,
  probeField,
  stateById,
} from "./fieldBundle";
import { createFieldSlab, type SlabGeometry } from "./geometry";
import { renderProfilePlot, renderTerminalPlot } from "./plots";
import "./style.css";
import type { FieldBundle, FieldKey } from "./types";
import { FIELD_KEYS } from "./types";

const DATA_URL = "/data/pn-junction-1d-dc-sweep-v0.field-bundle.json";

function element<T extends Element = HTMLElement>(id: string): T {
  const found = document.getElementById(id);
  if (found === null) throw new Error(`missing UI element #${id}`);
  return found as unknown as T;
}

async function loadBundle(): Promise<FieldBundle> {
  const response = await fetch(DATA_URL);
  if (!response.ok) throw new Error(`field bundle request failed: ${response.status}`);
  return parseFieldBundle(await response.json());
}

function rawLegendValue(value: number): string {
  return value === 0 ? "0" : value.toExponential(3);
}

function renderApplication(bundle: FieldBundle): void {
  const canvas = element<HTMLCanvasElement>("field-canvas");
  const viewport = canvas.parentElement;
  if (viewport === null) throw new Error("canvas has no viewport");

  const renderer = new THREE.WebGLRenderer({ canvas, antialias: true });
  renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
  renderer.outputColorSpace = THREE.SRGBColorSpace;

  const scene = new THREE.Scene();
  scene.background = new THREE.Color("#071111");
  scene.fog = new THREE.Fog("#071111", 12, 22);
  const camera = new THREE.PerspectiveCamera(34, 1, 0.1, 100);
  camera.position.set(9.5, 5.8, 8.7);
  const controls = new OrbitControls(camera, canvas);
  controls.enableDamping = true;
  controls.target.set(0, 0, 0);
  controls.minDistance = 5;
  controls.maxDistance = 24;

  const grid = new THREE.GridHelper(14, 28, "#1d4a46", "#102b29");
  grid.position.y = -1.8;
  scene.add(grid);

  const stateSelect = element<HTMLSelectElement>("state-select");
  for (const state of bundle.states) {
    const option = document.createElement("option");
    option.value = state.id;
    option.textContent = `${state.id} · ${state.bias.anode_minus_cathode_v.toFixed(1)} V`;
    stateSelect.append(option);
  }
  stateSelect.value = bundle.display.default_state;

  const fieldSelect = element<HTMLSelectElement>("field-select");
  const defaultState = stateById(bundle, bundle.display.default_state);
  for (const fieldKey of FIELD_KEYS) {
    const field = defaultState.fields[fieldKey];
    const option = document.createElement("option");
    option.value = fieldKey;
    option.textContent = `${field.name} · ${field.symbol}`;
    option.dataset.unit = field.unit;
    option.dataset.association = field.association;
    fieldSelect.append(option);
  }
  fieldSelect.value = bundle.display.default_field;

  const slider = element<HTMLInputElement>("probe-slider");
  const profilePlot = element<SVGSVGElement>("profile-plot");
  const terminalPlot = element<SVGSVGElement>("terminal-plot");
  renderTerminalPlot(terminalPlot, bundle);

  let slab: SlabGeometry | undefined;

  const selectedFieldKey = (): FieldKey => fieldSelect.value as FieldKey;

  const updateProbe = (): void => {
    const xMin = bundle.mesh.nodes[0]![0];
    const xMax = bundle.mesh.nodes[bundle.mesh.nodes.length - 1]![0];
    const fraction = Number(slider.value) / Number(slider.max);
    const xM = xMin + fraction * (xMax - xMin);
    const state = stateById(bundle, stateSelect.value);
    const fieldKey = selectedFieldKey();
    const field = state.fields[fieldKey];
    const probe = probeField(bundle, state.id, fieldKey, xM);
    const output = element<HTMLOutputElement>("probe-value");
    output.value = formatScientific(probe.value, field.unit);
    output.dataset.rawValue = probe.value.toPrecision(17);
    output.dataset.xM = probe.xM.toPrecision(17);
    output.dataset.field = fieldKey;
    output.dataset.association = probe.association;
    output.dataset.sampleIndex = String(probe.sampleIndex);
    element("probe-position").textContent = `${(probe.xM * 1e6).toFixed(3)} µm`;

    const association = element("probe-association");
    if (probe.association === "node") {
      association.textContent =
        probe.intervalM[0] === probe.intervalM[1]
          ? `Exact node ${probe.sampleIndex}; node-associated float64 value.`
          : `Node field; piecewise-linear basis on nodes ${probe.sampleIndex}–${probe.sampleIndex + 1}.`;
    } else {
      association.textContent = `Edge ${probe.sampleIndex}; piecewise-constant float64 value on [${probe.intervalM[0].toExponential(3)}, ${probe.intervalM[1].toExponential(3)}] m.`;
    }
    renderProfilePlot(profilePlot, bundle, state, fieldKey, probe);
  };

  const installSelection = (): void => {
    if (slab !== undefined) {
      scene.remove(slab.mesh);
      slab.mesh.geometry.dispose();
      slab.mesh.material.dispose();
    }
    const state = stateById(bundle, stateSelect.value);
    const fieldKey = selectedFieldKey();
    const field = state.fields[fieldKey];
    slab = createFieldSlab(bundle, state, fieldKey);
    scene.add(slab.mesh);

    element("field-name").textContent = `${field.name} · ${field.symbol}`;
    element("field-metadata").textContent =
      `${field.association}-associated · basis order ${field.basis_order} · raw ${field.value_type}`;
    element("legend-transform").textContent = transformLabel(field);
    element("legend-units").textContent = field.unit;
    const domain = displayDomain(field);
    element("legend-min").textContent = rawLegendValue(
      inverseDisplayValue(field, domain.minimum),
    );
    element("legend-max").textContent = rawLegendValue(
      inverseDisplayValue(field, domain.maximum),
    );
    const zero = element("legend-zero");
    zero.hidden = !domain.diverging;
    const gradient = element("legend-gradient");
    gradient.className = domain.diverging
      ? "legend-gradient diverging"
      : "legend-gradient sequential";
    const exactRawExtrema = `Exact raw data extrema: ${rawLegendValue(field.min)} to ${rawLegendValue(field.max)} ${field.unit}.`;
    element("legend-disclosure").textContent = domain.diverging
      ? `Zero-centred diverging colour; endpoint labels describe its symmetric display domain. ${exactRawExtrema} Colour transform never changes probe values.`
      : `Endpoint labels describe the display domain. ${exactRawExtrema} Colour transform never changes probe values.`;
    element("profile-association").textContent =
      field.association === "node" ? "piecewise linear" : "piecewise constant";
    updateProbe();
  };

  slider.addEventListener("input", updateProbe);
  stateSelect.addEventListener("change", installSelection);
  fieldSelect.addEventListener("change", installSelection);

  const raycaster = new THREE.Raycaster();
  const pointer = new THREE.Vector2();
  canvas.addEventListener("pointerdown", (event) => {
    if (slab === undefined) return;
    const bounds = canvas.getBoundingClientRect();
    pointer.x = ((event.clientX - bounds.left) / bounds.width) * 2 - 1;
    pointer.y = -((event.clientY - bounds.top) / bounds.height) * 2 + 1;
    raycaster.setFromCamera(pointer, camera);
    const hit = raycaster.intersectObject(slab.mesh, false)[0];
    if (hit === undefined) return;
    const fraction = THREE.MathUtils.clamp(
      hit.point.x / slab.sceneLength + 0.5,
      0,
      1,
    );
    slider.value = String(Math.round(fraction * Number(slider.max)));
    updateProbe();
  });

  const resize = (): void => {
    const width = viewport.clientWidth;
    const height = viewport.clientHeight;
    renderer.setSize(width, height, false);
    camera.aspect = width / height;
    camera.updateProjectionMatrix();
  };
  const observer = new ResizeObserver(resize);
  observer.observe(viewport);
  resize();

  element("solver-version").textContent = `DEVSIM ${bundle.provenance.solver.version}`;
  element("mesh-size").textContent = `${bundle.mesh.nodes.length} nodes · ${bundle.mesh.elements.length} edges`;
  element("gate-count").textContent = `${bundle.validation.gates.length} passed`;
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

async function main(): Promise<void> {
  try {
    const parameters = new URLSearchParams(window.location.search);
    const combined3DIndex = parameters.get("combined3d");
    const combined3DFixture = parameters.get("combined3dFixture");
    const mfemSamplingIndex = parameters.get("mfemSampling");
    const mfemSamplingFixture = parameters.get("mfemSamplingFixture");
    const direct3DIndex = parameters.get("direct3d");
    const direct3DFixture = parameters.get("direct3dFixture");
    if (combined3DIndex !== null && combined3DFixture !== null) {
      throw new Error("choose either production combined3d or development combined3dFixture mode");
    }
    if (combined3DIndex !== null || combined3DFixture !== null) {
      if (mfemSamplingIndex !== null && mfemSamplingFixture !== null) {
        throw new Error("choose either production mfemSampling or development mfemSamplingFixture mode");
      }
      if (combined3DIndex !== null && mfemSamplingFixture !== null) {
        throw new Error("production combined3d cannot use a synthetic mfemSamplingFixture");
      }
      if (combined3DFixture !== null && mfemSamplingIndex !== null) {
        throw new Error("development combined3dFixture must use mfemSamplingFixture, not production mfemSampling");
      }
      if ((combined3DFixture !== null || mfemSamplingFixture !== null) && !import.meta.env.DEV) {
        throw new Error("combined3dFixture is development-only and unavailable in production builds");
      }
      const [{ renderCombined3DApplication }, { Combined3DBundleLoader }] =
        await Promise.all([
          import("./combined3dApplication"),
          import("./combined3dBundle"),
        ]);
      await renderCombined3DApplication(
        await Combined3DBundleLoader.open(
          combined3DIndex ?? combined3DFixture!,
          fetch,
          {
            allowSyntheticTestFixture: combined3DFixture !== null,
            samplingIndexPath: mfemSamplingIndex ?? mfemSamplingFixture ?? undefined,
          },
        ),
      );
    } else if (mfemSamplingIndex !== null || mfemSamplingFixture !== null) {
      throw new Error("mfemSampling requires a matching combined3d index");
    } else if (direct3DIndex === null && direct3DFixture === null) {
      renderApplication(await loadBundle());
    } else {
      if (direct3DIndex !== null && direct3DFixture !== null) {
        throw new Error("choose either production direct3d or development direct3dFixture mode");
      }
      if (direct3DFixture !== null && !import.meta.env.DEV) {
        throw new Error("direct3dFixture is development-only and unavailable in production builds");
      }
      const [{ renderDirect3DApplication }, { Direct3DBundleLoader }] =
        await Promise.all([
          import("./direct3dApplication"),
          import("./direct3dBundle"),
        ]);
      await renderDirect3DApplication(
        await Direct3DBundleLoader.open(
          direct3DIndex ?? direct3DFixture!,
          fetch,
          { allowSyntheticTestFixture: direct3DFixture !== null },
        ),
      );
    }
  } catch (error) {
    const message = error instanceof Error ? error.message : String(error);
    const status = element("status-badge");
    status.textContent = "Rejected";
    status.className = "status rejected";
    const errorPanel = element("render-error");
    errorPanel.textContent = message;
    errorPanel.hidden = false;
    console.error(error);
  }
}

void main();
