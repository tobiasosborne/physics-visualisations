import * as THREE from "three";

import type {
  LoadedMFEMViewerSampling,
  MagneticComponent,
  MagneticFieldKey,
} from "./mfemSamplingTypes";
import { fieldColour } from "./fieldDisplay";
import type { Field } from "./types";

export interface MagneticCentroidGlyphs {
  mesh: THREE.InstancedMesh<THREE.BoxGeometry, THREE.MeshBasicMaterial>;
  values: Float32Array;
  field: Field;
  sceneScaleM: number;
  sceneOriginM: [number, number, number];
  renderError: {
    maximumAbs: number;
    maximumRelativeToGlobalAnalysisMax: number;
    threshold: number;
  };
}

export function magneticScalarValues(
  state: LoadedMFEMViewerSampling,
  fieldKey: MagneticFieldKey,
  componentKey: MagneticComponent,
  source: "analysis" | "render",
): Float64Array | Float32Array {
  const sourceValues = fieldKey === "magnetic_vector_potential"
    ? source === "analysis" ? state.vectorPotentialAnalysis : state.vectorPotentialRender
    : source === "analysis" ? state.fluxDensityAnalysis : state.fluxDensityRender;
  const result = source === "analysis"
    ? new Float64Array(state.index.browser_mesh.cell_count)
    : new Float32Array(state.index.browser_mesh.cell_count);
  const component = componentKey === "x" ? 0 : componentKey === "y" ? 1 : componentKey === "z" ? 2 : -1;
  for (let index = 0; index < result.length; index += 1) {
    const x = sourceValues[index * 3]!;
    const y = sourceValues[index * 3 + 1]!;
    const z = sourceValues[index * 3 + 2]!;
    result[index] = component < 0 ? Math.hypot(x, y, z) : sourceValues[index * 3 + component]!;
  }
  return result;
}

export function createMagneticCentroidGlyphs(
  state: LoadedMFEMViewerSampling,
  fieldKey: MagneticFieldKey,
  component: MagneticComponent,
): MagneticCentroidGlyphs {
  const values = magneticScalarValues(state, fieldKey, component, "render") as Float32Array;
  const analysisValues = magneticScalarValues(state, fieldKey, component, "analysis");
  const descriptor = state.index.fields[fieldKey];
  let minimum = Infinity;
  let maximum = -Infinity;
  for (const value of analysisValues) {
    minimum = Math.min(minimum, value);
    maximum = Math.max(maximum, value);
  }
  let maximumAbsRenderError = 0;
  for (let index = 0; index < analysisValues.length; index += 1) {
    maximumAbsRenderError = Math.max(
      maximumAbsRenderError,
      Math.abs(analysisValues[index]! - values[index]!),
    );
  }
  const maximumRelativeRenderError =
    maximumAbsRenderError / Math.max(Math.max(Math.abs(minimum), Math.abs(maximum)), 1e-300);
  const renderThreshold = descriptor.render_error.threshold *
    (component === "magnitude" ? Math.sqrt(3) : 1);
  if (maximumRelativeRenderError > renderThreshold + Number.EPSILON) {
    throw new Error(`${fieldKey} ${component} render derivation exceeds its float32 error bound`);
  }
  const symbol = fieldKey === "magnetic_vector_potential" ? "A" : "B";
  const field: Field = {
    name: `${fieldKey === "magnetic_vector_potential" ? "magnetic vector potential" : "magnetic flux density"} ${component === "magnitude" ? "magnitude" : `${component} component`}`,
    symbol: component === "magnitude" ? `|${symbol}|` : `${symbol}_${component}`,
    // Field is used only by the shared colour-transform helper. Scientific
    // association remains the H(div) source + tetrahedron-centroid sample in
    // the loaded descriptor and rendered object metadata.
    association: "node",
    unit: descriptor.unit,
    basis_order: descriptor.source_basis_order,
    value_type: "float64",
    values: [],
    min: minimum,
    max: maximum,
    display_transform: component === "magnitude" ? "linear" : "signed-log10",
  };
  const minima = [Infinity, Infinity, Infinity];
  const maxima = [-Infinity, -Infinity, -Infinity];
  for (let cell = 0; cell < state.index.browser_mesh.cell_count; cell += 1) {
    for (let axis = 0; axis < 3; axis += 1) {
      const value = state.cellCentersAnalysis[cell * 3 + axis]!;
      minima[axis] = Math.min(minima[axis]!, value);
      maxima[axis] = Math.max(maxima[axis]!, value);
    }
  }
  const origin: [number, number, number] = [
    (minima[0]! + maxima[0]!) / 2,
    (minima[1]! + maxima[1]!) / 2,
    (minima[2]! + maxima[2]!) / 2,
  ];
  const scale = Math.max(maxima[0]! - minima[0]!, maxima[1]! - minima[1]!, maxima[2]! - minima[2]!, 1e-30) / 2;
  const geometry = new THREE.BoxGeometry(0.055, 0.055, 0.055);
  const material = new THREE.MeshBasicMaterial();
  const mesh = new THREE.InstancedMesh(geometry, material, values.length);
  const matrix = new THREE.Matrix4();
  const position = new THREE.Vector3();
  values.forEach((value, cell) => {
    position.set(
      (state.cellCentersAnalysis[cell * 3]! - origin[0]) / scale,
      (state.cellCentersAnalysis[cell * 3 + 1]! - origin[1]) / scale,
      (state.cellCentersAnalysis[cell * 3 + 2]! - origin[2]) / scale,
    );
    matrix.makeTranslation(position.x, position.y, position.z);
    mesh.setMatrixAt(cell, matrix);
    mesh.setColorAt(cell, fieldColour(field, value));
  });
  mesh.instanceMatrix.needsUpdate = true;
  if (mesh.instanceColor !== null) mesh.instanceColor.needsUpdate = true;
  mesh.name = `${fieldKey}-${component}-mfem-tetrahedron-centroid-samples`;
  mesh.userData = {
    sourceAssociation: descriptor.source_association,
    sourceBasisFamily: descriptor.source_basis_family,
    sourceBasisOrder: descriptor.source_basis_order,
    sampleAssociation: "cell",
    samplingOperation: descriptor.sample_operation,
    rendererInterpolation: "none",
    analysisValuesAuthoritative: true,
    renderDtype: "float32",
  };
  return {
    mesh,
    values,
    field,
    sceneScaleM: scale,
    sceneOriginM: origin,
    renderError: {
      maximumAbs: maximumAbsRenderError,
      maximumRelativeToGlobalAnalysisMax: maximumRelativeRenderError,
      threshold: renderThreshold,
    },
  };
}
