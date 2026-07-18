import * as THREE from "three";

import type { Field } from "./types";

const LOG10_E = Math.LOG10E;

export interface DisplayDomain {
  minimum: number;
  maximum: number;
  diverging: boolean;
  zeroPosition: number | null;
}

export function displayValue(field: Field, value: number): number {
  if (field.display_transform === "linear") return value;
  if (field.display_transform === "log10") {
    if (value <= 0) throw new Error(`${field.name} has a non-positive log10 value`);
    return Math.log10(value);
  }
  if (value === 0) return 0;
  return Math.sign(value) * Math.log1p(Math.abs(value)) * LOG10_E;
}

export function inverseDisplayValue(field: Field, value: number): number {
  if (field.display_transform === "linear") return value;
  if (field.display_transform === "log10") return 10 ** value;
  if (value === 0) return 0;
  return Math.sign(value) * Math.expm1(Math.abs(value) / LOG10_E);
}

export function displayDomain(field: Field): DisplayDomain {
  const transformedMin = displayValue(field, field.min);
  const transformedMax = displayValue(field, field.max);
  const diverging =
    field.display_transform === "signed-log10" ||
    (field.min < 0 && field.max > 0);
  if (diverging) {
    const magnitude = Math.max(Math.abs(transformedMin), Math.abs(transformedMax), 1e-30);
    return {
      minimum: -magnitude,
      maximum: magnitude,
      diverging: true,
      zeroPosition: 0.5,
    };
  }
  return {
    minimum: transformedMin,
    maximum: transformedMax,
    diverging: false,
    zeroPosition: null,
  };
}

function sequentialColour(t: number): THREE.Color {
  const stops = [
    new THREE.Color("#193659"),
    new THREE.Color("#167f8c"),
    new THREE.Color("#75c9a3"),
    new THREE.Color("#f3d477"),
  ];
  const position = THREE.MathUtils.clamp(t, 0, 1) * 3;
  const segment = Math.min(2, Math.floor(position));
  return stops[segment]!.clone().lerp(stops[segment + 1]!, position - segment);
}

function divergingColour(t: number): THREE.Color {
  const negative = new THREE.Color("#6474d9");
  const zero = new THREE.Color("#d5ddd9");
  const positive = new THREE.Color("#ed8a45");
  const clamped = THREE.MathUtils.clamp(t, 0, 1);
  return clamped <= 0.5
    ? negative.clone().lerp(zero, clamped * 2)
    : zero.clone().lerp(positive, (clamped - 0.5) * 2);
}

export function fieldColour(field: Field, value: number): THREE.Color {
  const domain = displayDomain(field);
  const transformed = displayValue(field, value);
  const span = domain.maximum - domain.minimum;
  const t = span === 0 ? 0.5 : (transformed - domain.minimum) / span;
  return domain.diverging ? divergingColour(t) : sequentialColour(t);
}

export function transformLabel(field: Field): string {
  if (field.display_transform === "linear") return "linear";
  if (field.display_transform === "log10") return "log10";
  return "sign(v)·log10(1 + |v| / 1 SI unit)";
}
