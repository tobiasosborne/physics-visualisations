import { readFileSync } from "node:fs";

import { describe, expect, it } from "vitest";

import {
  FIELD_CONTRACTS,
  interpolateNodeField,
  parseFieldBundle,
  probeField,
  profileSamples,
  stateById,
  terminalSamples,
} from "./fieldBundle";
import { FIELD_KEYS } from "./types";

const fixtureUrl = new URL(
  "../public/data/pn-junction-1d-dc-sweep-v0.field-bundle.json",
  import.meta.url,
);

function fixture(): unknown {
  return JSON.parse(readFileSync(fixtureUrl, "utf8"));
}

describe("field-bundle truth boundary", () => {
  it("accepts every curated field with its frozen unit and association", () => {
    const bundle = parseFieldBundle(fixture());
    expect(bundle.validation.status).toBe("accepted");
    expect(bundle.display.label).toBe("symmetry extrusion");
    for (const state of bundle.states) {
      expect(Object.keys(state.fields).sort()).toEqual([...FIELD_KEYS].sort());
      for (const key of FIELD_KEYS) {
        const field = state.fields[key];
        expect(field.unit).toBe(FIELD_CONTRACTS[key].unit);
        expect(field.association).toBe(FIELD_CONTRACTS[key].association);
        expect(field.values).toHaveLength(
          field.association === "node"
            ? bundle.mesh.nodes.length
            : bundle.mesh.elements.length,
        );
      }
    }
  });

  it("refuses a pending bundle", () => {
    const pending = structuredClone(fixture()) as Record<string, unknown>;
    (pending.validation as Record<string, unknown>).status = "pending";
    expect(() => parseFieldBundle(pending)).toThrow(/validation status is pending/);
  });

  it("refuses any field with the wrong physical unit", () => {
    for (const key of FIELD_KEYS) {
      const wrong = structuredClone(fixture()) as {
        states: { fields: Record<string, { unit: string }> }[];
      };
      wrong.states[0]!.fields[key]!.unit = "wrong-unit";
      expect(() => parseFieldBundle(wrong), key).toThrow(
        new RegExp(`${key} metadata violates`),
      );
    }
  });

  it("refuses association, transform, extrema, and non-finite mutations", () => {
    const wrongAssociation = structuredClone(fixture()) as {
      states: { fields: { electric_field: { association: string } } }[];
    };
    wrongAssociation.states[0]!.fields.electric_field.association = "node";
    expect(() => parseFieldBundle(wrongAssociation)).toThrow(/metadata violates/);

    const wrongTransform = structuredClone(fixture()) as {
      states: { fields: { hole_density: { display_transform: string } } }[];
    };
    wrongTransform.states[0]!.fields.hole_density.display_transform = "linear";
    expect(() => parseFieldBundle(wrongTransform)).toThrow(/metadata violates/);

    const wrongExtrema = structuredClone(fixture()) as {
      states: { fields: { potential: { min: number } } }[];
    };
    wrongExtrema.states[0]!.fields.potential.min = -99;
    expect(() => parseFieldBundle(wrongExtrema)).toThrow(/extrema do not match/);

    const nonFinite = structuredClone(fixture()) as {
      states: { fields: { charge_density: { values: number[] } } }[];
    };
    nonFinite.states[0]!.fields.charge_density.values[1] = Number.NaN;
    expect(() => parseFieldBundle(nonFinite)).toThrow(/non-finite/);
  });

  it("probes the exact node value at the junction", () => {
    const bundle = parseFieldBundle(fixture());
    const junctionIndex = bundle.mesh.nodes.findIndex((node) => node[0] === 2e-6);
    expect(junctionIndex).toBeGreaterThanOrEqual(0);
    const expected = stateById(bundle, "equilibrium").fields.electron_density.values[
      junctionIndex
    ]!;
    expect(interpolateNodeField(bundle, "equilibrium", "electron_density", 2e-6)).toBe(
      expected,
    );
    const probe = probeField(bundle, "equilibrium", "electron_density", 2e-6);
    expect(probe.association).toBe("node");
    expect(probe.value).toBe(expected);
  });

  it("probes edge fields piecewise-constantly in element order", () => {
    const bundle = parseFieldBundle(fixture());
    const junctionNode = bundle.mesh.nodes.findIndex((node) => node[0] === 2e-6);
    const probe = probeField(bundle, "forward-0p1V", "total_current_density", 2e-6);
    expect(probe.association).toBe("edge");
    expect(probe.sampleIndex).toBe(junctionNode);
    expect(probe.value).toBe(
      stateById(bundle, "forward-0p1V").fields.total_current_density.values[
        junctionNode
      ],
    );
    expect(probe.intervalM).toEqual([
      bundle.mesh.nodes[junctionNode]![0],
      bundle.mesh.nodes[junctionNode + 1]![0],
    ]);
  });

  it("uses nodes and edge midpoints as raw profile sample positions", () => {
    const bundle = parseFieldBundle(fixture());
    const nodeProfile = profileSamples(bundle, "equilibrium", "potential");
    const edgeProfile = profileSamples(bundle, "equilibrium", "electric_field");
    expect(nodeProfile[0]).toEqual({
      xM: bundle.mesh.nodes[0]![0],
      value: stateById(bundle, "equilibrium").fields.potential.values[0],
    });
    expect(edgeProfile[0]!.xM).toBe(
      (bundle.mesh.nodes[0]![0] + bundle.mesh.nodes[1]![0]) / 2,
    );
    expect(edgeProfile[0]!.value).toBe(
      stateById(bundle, "equilibrium").fields.electric_field.values[0],
    );
  });

  it("reports only raw bundle terminal-state samples", () => {
    const bundle = parseFieldBundle(fixture());
    const samples = terminalSamples(bundle);
    expect(samples).toHaveLength(11);
    expect(samples[10]).toEqual({
      stateId: "forward-0p5V",
      biasV: 0.5,
      anodeCurrentDensity:
        bundle.states[10]!.terminals.anode.total_current_density_a_per_m2,
      cathodeCurrentDensity:
        bundle.states[10]!.terminals.cathode.total_current_density_a_per_m2,
    });
  });

  it("refuses missing, reordered, or out-of-envelope sweep states", () => {
    const missing = structuredClone(fixture()) as { states: unknown[] };
    missing.states.pop();
    expect(() => parseFieldBundle(missing)).toThrow(/sweep state contract/);

    const outOfEnvelope = structuredClone(fixture()) as {
      states: { bias: { anode_v: number; anode_minus_cathode_v: number } }[];
    };
    outOfEnvelope.states[10]!.bias.anode_v = 0.7;
    outOfEnvelope.states[10]!.bias.anode_minus_cathode_v = 0.7;
    expect(() => parseFieldBundle(outOfEnvelope)).toThrow(/sweep state contract/);
  });

  it("refuses a failed numeric gate or nonconverged sweep state", () => {
    const failedGate = structuredClone(fixture()) as {
      validation: { gates: { passed: boolean }[] };
    };
    failedGate.validation.gates[0]!.passed = false;
    expect(() => parseFieldBundle(failedGate)).toThrow(/failed numeric gate/);

    const nonconverged = structuredClone(fixture()) as {
      states: { solver: { converged: boolean } }[];
    };
    nonconverged.states[4]!.solver.converged = false;
    expect(() => parseFieldBundle(nonconverged)).toThrow(/not converged/);
  });
});
