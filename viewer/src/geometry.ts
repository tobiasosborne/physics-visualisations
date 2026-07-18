import * as THREE from "three";

import { fieldColour } from "./fieldDisplay";
import type { FieldBundle, FieldKey, SolverState } from "./types";

export interface SlabGeometry {
  mesh: THREE.Mesh<THREE.BufferGeometry, THREE.MeshBasicMaterial>;
  sceneLength: number;
  physicalXMin: number;
  physicalXMax: number;
}

type Point = [number, number, number];

export function createFieldSlab(
  bundle: FieldBundle,
  state: SolverState,
  fieldKey: FieldKey,
): SlabGeometry {
  const xPhysical = bundle.mesh.nodes.map((node) => node[0]);
  const xMin = xPhysical[0]!;
  const xMax = xPhysical[xPhysical.length - 1]!;
  const physicalLength = xMax - xMin;
  const sceneLength = 8;
  const [widthPhysical, heightPhysical] = bundle.display.extrusion_size_m;
  const width = (widthPhysical / physicalLength) * sceneLength;
  const height = (heightPhysical / physicalLength) * sceneLength;
  const field = state.fields[fieldKey];

  const positions: number[] = [];
  const colours: number[] = [];

  const sceneX = (x: number): number =>
    ((x - xMin) / physicalLength - 0.5) * sceneLength;
  const addVertex = (point: Point, value: number): void => {
    positions.push(...point);
    const colour = fieldColour(field, value);
    colours.push(colour.r, colour.g, colour.b);
  };
  const addQuad = (
    leftA: Point,
    leftB: Point,
    rightB: Point,
    rightA: Point,
    leftValue: number,
    rightValue: number,
  ): void => {
    addVertex(leftA, leftValue);
    addVertex(leftB, leftValue);
    addVertex(rightA, rightValue);
    addVertex(leftB, leftValue);
    addVertex(rightB, rightValue);
    addVertex(rightA, rightValue);
  };

  bundle.mesh.elements.forEach(([node0, node1], edgeIndex) => {
    const left = sceneX(xPhysical[node0]!);
    const right = sceneX(xPhysical[node1]!);
    const leftValue =
      field.association === "node" ? field.values[node0]! : field.values[edgeIndex]!;
    const rightValue =
      field.association === "node" ? field.values[node1]! : field.values[edgeIndex]!;
    const y0 = -height / 2;
    const y1 = height / 2;
    const z0 = -width / 2;
    const z1 = width / 2;
    addQuad(
      [left, y0, z1],
      [left, y1, z1],
      [right, y1, z1],
      [right, y0, z1],
      leftValue,
      rightValue,
    );
    addQuad(
      [left, y1, z0],
      [left, y0, z0],
      [right, y0, z0],
      [right, y1, z0],
      leftValue,
      rightValue,
    );
    addQuad(
      [left, y1, z1],
      [left, y1, z0],
      [right, y1, z0],
      [right, y1, z1],
      leftValue,
      rightValue,
    );
    addQuad(
      [left, y0, z0],
      [left, y0, z1],
      [right, y0, z1],
      [right, y0, z0],
      leftValue,
      rightValue,
    );
  });

  const geometry = new THREE.BufferGeometry();
  geometry.setAttribute("position", new THREE.Float32BufferAttribute(positions, 3));
  geometry.setAttribute("color", new THREE.Float32BufferAttribute(colours, 3));
  geometry.computeVertexNormals();
  const material = new THREE.MeshBasicMaterial({
    vertexColors: true,
    side: THREE.DoubleSide,
  });
  const mesh = new THREE.Mesh(geometry, material);
  mesh.name = `${fieldKey}-symmetry-extrusion`;
  return { mesh, sceneLength, physicalXMin: xMin, physicalXMax: xMax };
}
