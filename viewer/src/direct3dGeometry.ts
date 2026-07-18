import * as THREE from "three";

import type {
  Direct3DNodeFieldKey,
  LoadedDirect3DGeometry,
  LoadedDirect3DMesh,
  LoadedDirect3DState,
} from "./direct3dTypes";
import { fieldColour } from "./fieldDisplay";
import type { Field } from "./types";

export interface Direct3DScalarMesh {
  mesh: THREE.Mesh<THREE.BufferGeometry, THREE.MeshBasicMaterial>;
  geometry: LoadedDirect3DGeometry;
  fieldKey: Direct3DNodeFieldKey;
}

export function geometryById(
  mesh: LoadedDirect3DMesh,
  geometryId: string,
): LoadedDirect3DGeometry {
  if (geometryId === "surface") return mesh.surface;
  const cut = mesh.cutPlanes.find((candidate) => candidate.id === geometryId);
  if (cut === undefined) throw new Error(`unknown direct-3D render geometry ${geometryId}`);
  return cut;
}

export function createDirect3DScalarMesh(
  loadedMesh: LoadedDirect3DMesh,
  state: LoadedDirect3DState,
  fieldKey: Direct3DNodeFieldKey,
  geometryId: string,
): Direct3DScalarMesh {
  const topology = geometryById(loadedMesh, geometryId);
  const loadedField = state.nodeFields[fieldKey];
  const values =
    geometryId === "surface"
      ? loadedField.surfaceValues
      : loadedField.cutPlaneValues[geometryId];
  if (values === undefined || values.length !== topology.globalNodeIndices.length) {
    throw new Error(`${fieldKey} has no association-correct values for ${geometryId}`);
  }

  const descriptor = loadedField.descriptor;
  const displayField: Field = {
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
  const colours = new Float32Array(values.length * 3);
  values.forEach((value, index) => {
    const colour = fieldColour(displayField, value);
    colours[index * 3] = colour.r;
    colours[index * 3 + 1] = colour.g;
    colours[index * 3 + 2] = colour.b;
  });

  const geometry = new THREE.BufferGeometry();
  geometry.setAttribute("position", new THREE.BufferAttribute(topology.encodedCoordinates, 3));
  geometry.setAttribute("color", new THREE.BufferAttribute(colours, 3));
  geometry.setIndex(new THREE.BufferAttribute(topology.triangles, 1));
  geometry.computeVertexNormals();
  geometry.userData = {
    source: topology.source,
    globalNodeIndices: topology.globalNodeIndices,
    association: "node",
    basisOrder: 1,
    analysisValuesAuthoritative: true,
  };
  const material = new THREE.MeshBasicMaterial({
    vertexColors: true,
    side: THREE.DoubleSide,
  });
  const rendered = new THREE.Mesh(geometry, material);
  rendered.name = `${fieldKey}-${geometryId}-direct-3d-solve`;
  return { mesh: rendered, geometry: topology, fieldKey };
}
