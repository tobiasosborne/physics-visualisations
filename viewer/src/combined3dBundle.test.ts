import { beforeEach, describe, expect, it } from "vitest";

import {
  Combined3DBundleLoader,
  parseCombinedFieldBundleIndex,
  parseMagneticsBundleIndex,
} from "./combined3dBundle";
import { probeMFEMSample } from "./mfemSamplingBundle";
import { createMagneticCentroidGlyphs } from "./combined3dGeometry";
import {
  buildCombined3DTestFixture,
  fixtureFetcher,
  type Combined3DTestFixture,
} from "./combined3dTestFixture";

const encoder = new TextEncoder();

async function sha256(payload: Uint8Array): Promise<string> {
  const digest = await crypto.subtle.digest("SHA-256", Uint8Array.from(payload).buffer);
  return [...new Uint8Array(digest)]
    .map((value) => value.toString(16).padStart(2, "0"))
    .join("");
}

function refreshSamplingIndex(fixture: Combined3DTestFixture): void {
  fixture.files.set(
    "mfem-viewer-sampling-index.json",
    encoder.encode(JSON.stringify(fixture.samplingIndex)),
  );
}

describe("combined direct-3D semiconductor and MFEM self-field viewer seam", () => {
  let fixture: Combined3DTestFixture;

  beforeEach(async () => {
    fixture = await buildCombined3DTestFixture();
  });

  it("loads and verifies indexes before state chunks, then keeps MFEM A/B lazy", async () => {
    const requests: string[] = [];
    const loader = await Combined3DBundleLoader.open(
      "http://fixture.local/combined-fixture/combined-index.json",
      fixtureFetcher(fixture, requests),
      {
        allowSyntheticTestFixture: true,
        samplingIndexPath: "http://fixture.local/combined-fixture/mfem-viewer-sampling-index.json",
      },
    );
    expect(requests).toContain("/combined-fixture/semiconductor/index.json");
    expect(requests).toContain("/combined-fixture/current-transfer-report.json");
    expect(requests).toContain("/combined-fixture/magnetics-field-bundle-index.json");
    expect(requests.some((path) => path.endsWith(".bin"))).toBe(false);
    expect(requests.some((path) => path.endsWith("A.cells.f64le"))).toBe(false);

    await loader.loadState("forward-0p1V");
    expect(requests.some((path) => path.endsWith("forward-0p1V.analysis.bin"))).toBe(true);
    expect(requests.some((path) => path.endsWith("equilibrium.analysis.bin"))).toBe(false);
    expect(requests.some((path) => path.endsWith("B.cells.f64le"))).toBe(false);

    await loader.loadMagnetics("forward-0p1V");
    expect(requests).toContain("/combined-fixture/sampling/browser/mesh.positions.f64le");
    expect(requests).toContain("/combined-fixture/sampling/browser/A.cells.f64le");
    expect(requests).toContain("/combined-fixture/sampling/browser/B.cells.f64le");
  });

  it("probes exact float64 MFEM B samples at mesh-derived tetrahedron barycentres", async () => {
    const loader = await Combined3DBundleLoader.open(
      "http://fixture.local/combined-fixture/combined-index.json",
      fixtureFetcher(fixture),
      {
        allowSyntheticTestFixture: true,
        samplingIndexPath: "http://fixture.local/combined-fixture/mfem-viewer-sampling-index.json",
      },
    );
    const magnetic = await loader.loadMagnetics("forward-0p1V");
    const probe = probeMFEMSample(magnetic, "magnetic_flux_density", "magnitude", 1);
    expect(probe.vector).toEqual(fixture.magneticB[1]);
    expect(probe.value).toBe(Math.hypot(...fixture.magneticB[1]!));
    expect(probe.coordinateM).toEqual([2e-6, 0.5e-6, 0.5e-6]);
    expect(probe.unit).toBe("T");
    expect(probe.sourceAssociation).toBe("Raviart-Thomas-Hdiv-grid-function");
    expect(magnetic.index.rendering_policy.field_lines_available).toBe(false);
    const vectorPotential = probeMFEMSample(
      magnetic,
      "magnetic_vector_potential",
      "z",
      0,
    );
    expect(vectorPotential.value).toBe(fixture.magneticA[0]![2]);
    expect(vectorPotential.unit).toBe("T*m");
    expect(vectorPotential.sourceAssociation).toBe("Nedelec-Hcurl-grid-function");
    const magnitudeGlyphs = createMagneticCentroidGlyphs(
      magnetic,
      "magnetic_flux_density",
      "magnitude",
    );
    expect(magnitudeGlyphs.renderError.maximumRelativeToGlobalAnalysisMax).toBeLessThanOrEqual(
      magnitudeGlyphs.renderError.threshold,
    );
    expect(magnitudeGlyphs.mesh.userData.renderDtype).toBe("float32");
    magnitudeGlyphs.mesh.geometry.dispose();
    magnitudeGlyphs.mesh.material.dispose();
  });

  it("forbids the accepted-shaped synthetic control on the production path", async () => {
    await expect(Combined3DBundleLoader.open(
      "http://fixture.local/combined-fixture/combined-index.json",
      fixtureFetcher(fixture),
    )).rejects.toThrow(/synthetic\/test-only.*forbidden/i);
  });

  it("refuses A/B when no accepted hash-linked sampling index was supplied", async () => {
    const loader = await Combined3DBundleLoader.open(
      "http://fixture.local/combined-fixture/combined-index.json",
      fixtureFetcher(fixture),
      { allowSyntheticTestFixture: true },
    );
    expect(loader.hasMagneticSampling).toBe(false);
    await expect(loader.loadMagnetics("forward-0p1V")).rejects.toThrow(
      /accepted, hash-linked.*sampling.*not supplied/i,
    );
  });

  it("rejects combined status, frame, state, and authoritative unit mutations", async () => {
    const status = structuredClone(fixture.index) as unknown as Record<string, any>;
    status.validation.status = "rejected";
    expect(() => parseCombinedFieldBundleIndex(status)).toThrow(/validation status\/claim/);

    const frame = structuredClone(fixture.index) as unknown as Record<string, any>;
    frame.coordinate_frames.semiconductor_to_closed_circuit.matrix_row_major[3] = 1;
    expect(() => parseCombinedFieldBundleIndex(frame)).toThrow(/identity embedding/);

    const state = structuredClone(fixture.index) as unknown as Record<string, any>;
    state.states[0].magnetics_state_id = "another-state";
    expect(() => parseCombinedFieldBundleIndex(state)).toThrow(/state identities/);

    const unitFixture = await buildCombined3DTestFixture();
    unitFixture.index.field_catalog.find((field) => field.key === "magnetic_flux_density")!.unit = "G";
    await expect(Combined3DBundleLoader.open(
      "http://fixture.local/combined-fixture/combined-index.json",
      fixtureFetcher(unitFixture),
      { allowSyntheticTestFixture: true },
    )).rejects.toThrow(/magnetics field metadata changed/);
  });

  it("rejects top-level hash/length changes before state data and nested magnetic hash changes on demand", async () => {
    const hashFixture = await buildCombined3DTestFixture();
    const semiconductor = hashFixture.files.get("semiconductor/index.json")!;
    semiconductor[10] = semiconductor[10]! ^ 1;
    await expect(Combined3DBundleLoader.open(
      "http://fixture.local/combined-fixture/combined-index.json",
      fixtureFetcher(hashFixture),
      { allowSyntheticTestFixture: true },
    )).rejects.toThrow(/artifact hash mismatch/);

    const lengthFixture = await buildCombined3DTestFixture();
    lengthFixture.index.artifacts.current_transfer.byte_length += 1;
    await expect(Combined3DBundleLoader.open(
      "http://fixture.local/combined-fixture/combined-index.json",
      fixtureFetcher(lengthFixture),
      { allowSyntheticTestFixture: true },
    )).rejects.toThrow(/byte length mismatch/);

    const fieldFixture = await buildCombined3DTestFixture();
    const b = fieldFixture.files.get("sampling/browser/B.cells.f32le")!;
    b[b.length - 2] = b[b.length - 2]! ^ 1;
    const loader = await Combined3DBundleLoader.open(
      "http://fixture.local/combined-fixture/combined-index.json",
      fixtureFetcher(fieldFixture),
      {
        allowSyntheticTestFixture: true,
        samplingIndexPath: "http://fixture.local/combined-fixture/mfem-viewer-sampling-index.json",
      },
    );
    await expect(loader.loadMagnetics("forward-0p1V")).rejects.toThrow(/viewer-sampling hash mismatch/);
  });

  it("rejects MFEM status, field unit, and topology mutations", () => {
    const raw = JSON.parse(new TextDecoder().decode(fixture.files.get("magnetics-field-bundle-index.json")!));

    const status = structuredClone(raw);
    status.validation.status = "rejected";
    expect(() => parseMagneticsBundleIndex(status)).toThrow(/not an accepted diode self-field/);

    const unit = structuredClone(raw);
    unit.states[0].fields.magnetic_flux_density.unit = "G";
    expect(() => parseMagneticsBundleIndex(unit)).toThrow(/association\/basis\/unit/);

    const topology = structuredClone(raw);
    topology.source.current_field_topology_sha256 = "a".repeat(64);
    expect(() => parseMagneticsBundleIndex(topology)).toThrow(/detached.*transfer mesh/);
  });

  it("rejects detached sampling provenance and a rehashed non-cast float32 render", async () => {
    const detached = await buildCombined3DTestFixture();
    detached.samplingIndex.source.current_field_sha256 = "9".repeat(64);
    refreshSamplingIndex(detached);
    await expect(
      Combined3DBundleLoader.open(
        "http://fixture.local/combined-fixture/combined-index.json",
        fixtureFetcher(detached),
        {
          allowSyntheticTestFixture: true,
          samplingIndexPath: "http://fixture.local/combined-fixture/mfem-viewer-sampling-index.json",
        },
      ),
    ).rejects.toThrow(/current field sha256.*detached/i);

    const changedRender = await buildCombined3DTestFixture();
    const path = changedRender.samplingIndex.fields.magnetic_flux_density.render.path;
    const payload = changedRender.files.get(path)!;
    new DataView(payload.buffer, payload.byteOffset, payload.byteLength).setFloat32(
      0,
      Math.fround(changedRender.magneticB[0]![0]! * 1.1),
      true,
    );
    changedRender.samplingIndex.fields.magnetic_flux_density.render.sha256 = await sha256(payload);
    refreshSamplingIndex(changedRender);
    const loader = await Combined3DBundleLoader.open(
      "http://fixture.local/combined-fixture/combined-index.json",
      fixtureFetcher(changedRender),
      {
        allowSyntheticTestFixture: true,
        samplingIndexPath: "http://fixture.local/combined-fixture/mfem-viewer-sampling-index.json",
      },
    );
    await expect(loader.loadMagnetics("forward-0p1V")).rejects.toThrow(
      /render is not the exact float32 cast/,
    );
  });
});
