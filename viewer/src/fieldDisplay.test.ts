import { describe, expect, it } from "vitest";

import {
  displayDomain,
  displayValue,
  inverseDisplayValue,
} from "./fieldDisplay";
import type { Field } from "./types";

function field(overrides: Partial<Field>): Field {
  return {
    name: "test field",
    symbol: "f",
    association: "node",
    unit: "V",
    basis_order: 1,
    value_type: "float64",
    values: [-10, 0, 100],
    min: -10,
    max: 100,
    display_transform: "signed-log10",
    ...overrides,
  };
}

describe("scientific display transforms", () => {
  it("keeps signed-log zero exact and odd", () => {
    const signed = field({});
    expect(displayValue(signed, 0)).toBe(0);
    expect(displayValue(signed, -10)).toBe(-displayValue(signed, 10));
  });

  it("centres signed and sign-crossing fields on zero", () => {
    const signedDomain = displayDomain(field({}));
    expect(signedDomain.diverging).toBe(true);
    expect(signedDomain.minimum).toBe(-signedDomain.maximum);
    expect(signedDomain.zeroPosition).toBe(0.5);

    const potentialDomain = displayDomain(
      field({ display_transform: "linear", min: -0.2, max: 0.4 }),
    );
    expect(potentialDomain.minimum).toBe(-0.4);
    expect(potentialDomain.maximum).toBe(0.4);
  });

  it("maps asymmetric signed display endpoints back to their truthful raw coordinates", () => {
    const asymmetric = field({ min: -10, max: 100 });
    const domain = displayDomain(asymmetric);
    expect(inverseDisplayValue(asymmetric, domain.minimum)).toBeCloseTo(-100, 12);
    expect(inverseDisplayValue(asymmetric, domain.maximum)).toBeCloseTo(100, 12);
    expect(inverseDisplayValue(asymmetric, displayValue(asymmetric, -10))).toBeCloseTo(
      -10,
      12,
    );
  });

  it("rejects non-positive values from a log10 display", () => {
    const density = field({
      display_transform: "log10",
      min: 1,
      max: 100,
      values: [1, 10, 100],
    });
    expect(displayValue(density, 100)).toBe(2);
    expect(inverseDisplayValue(density, 2)).toBe(100);
    expect(() => displayValue(density, 0)).toThrow(/non-positive/);
  });
});
