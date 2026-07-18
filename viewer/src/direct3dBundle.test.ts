import { beforeEach, describe, expect, it } from "vitest";

import {
  Direct3DBundleLoader,
  parseDirect3DBundleIndex,
  probeDirect3DNode,
  probeDirect3DVector,
} from "./direct3dBundle";
import { createDirect3DScalarMesh } from "./direct3dGeometry";
import {
  buildDirect3DTestFixture,
  fixtureFetcher,
  rehashChunk,
  type Direct3DTestFixture,
} from "./direct3dTestFixture";

describe("content-addressed direct-3D browser bundle", () => {
  let fixture: Direct3DTestFixture;

  beforeEach(async () => {
    fixture = await buildDirect3DTestFixture();
  });

  it("loads only the selected state and sends declared whole-chunk ranges", async () => {
    const requests: string[] = [];
    const loader = await Direct3DBundleLoader.open(
      "http://fixture.local/bundle/index.json",
      fixtureFetcher(fixture, requests),
      { allowSyntheticTestFixture: true },
    );
    expect(requests).toEqual(["/bundle/index.json"]);

    await loader.loadMesh();
    expect(requests).toContain("/bundle/chunks/mesh-analysis.bin");
    expect(requests).toContain("/bundle/chunks/mesh-render.bin");
    expect(requests.some((path) => path.includes("states/"))).toBe(false);

    await loader.loadState("equilibrium");
    expect(requests).toContain("/bundle/states/equilibrium.analysis.bin");
    expect(requests).toContain("/bundle/states/equilibrium.render.bin");
    expect(requests.some((path) => path.includes("forward-0p1V"))).toBe(false);

    await loader.loadState("forward-0p1V");
    expect(requests).toContain("/bundle/states/forward-0p1V.analysis.bin");
    expect(requests).toContain("/bundle/states/forward-0p1V.render.bin");
  });

  it("forbids the synthetic fixture capability on the production direct3d path", async () => {
    await expect(
      Direct3DBundleLoader.open(
        "http://fixture.local/bundle/index.json",
        fixtureFetcher(fixture),
      ),
    ).rejects.toThrow(/synthetic\/test-only.*forbidden/i);
  });

  it("probes the authoritative float64 value exactly, never the float32 colour value", async () => {
    const loader = await Direct3DBundleLoader.open(
      "http://fixture.local/bundle/index.json",
      fixtureFetcher(fixture),
      { allowSyntheticTestFixture: true },
    );
    const mesh = await loader.loadMesh();
    const state = await loader.loadState("equilibrium");
    const probe = probeDirect3DNode(mesh, state, "potential", 2);
    expect(probe.value).toBe(fixture.analysisValues.equilibrium!.potential![2]);
    expect(probe.sourceDtype).toBe("float64-le");
    expect(probe.association).toBe("node");
    expect(probe.coordinateM).toEqual([0, 1e-6, 0]);
    expect(probe.value).not.toBe(state.nodeFields.potential.surfaceValues[2]);
  });

  it("probes E and total J in their authoritative element-edge association", async () => {
    const loader = await Direct3DBundleLoader.open(
      "http://fixture.local/bundle/index.json",
      fixtureFetcher(fixture),
      { allowSyntheticTestFixture: true },
    );
    const [mesh, state] = await Promise.all([
      loader.loadMesh(),
      loader.loadState("equilibrium"),
    ]);
    const electric = probeDirect3DVector(mesh, state, "electric_field", 3, "y");
    expect(electric.value).toBe(fixture.analysisValues.equilibrium!.electric_field![10]);
    expect(electric.vector).toEqual(
      fixture.analysisValues.equilibrium!.electric_field!.slice(9, 12),
    );
    expect(electric.association).toBe("element-edge");
    expect(electric.tetrahedronIndex).toBe(0);
    expect(electric.localEdgeIndex).toBe(3);
    expect(electric.globalEdgeIndex).toBe(3);
    expect(electric.edgeNodeIndices).toEqual([1, 2]);
    expect(electric.coordinateM).toEqual([0.5e-6, 0.5e-6, 0]);
    expect(electric.unit).toBe("V/m");

    const current = probeDirect3DVector(mesh, state, "total_current_density", 5, "magnitude");
    const raw = fixture.analysisValues.equilibrium!.total_current_density!.slice(15, 18);
    expect(current.value).toBe(Math.hypot(...raw));
    expect(current.unit).toBe("A/m^2");
    expect(() => probeDirect3DVector(mesh, state, "electric_field", 6, "x")).toThrow(
      /outside the mesh/,
    );
  });

  it("retains exterior/cut topology and records bounded float32 derivation", async () => {
    const loader = await Direct3DBundleLoader.open(
      "http://fixture.local/bundle/index.json",
      fixtureFetcher(fixture),
      { allowSyntheticTestFixture: true },
    );
    const mesh = await loader.loadMesh();
    const state = await loader.loadState("equilibrium");
    expect(mesh.surface.globalNodeIndices).toEqual(new Uint32Array([0, 1, 2, 3]));
    expect(mesh.surface.triangles).toHaveLength(12);
    expect(mesh.cutPlanes[0]!.globalNodeIndices).toEqual(new Uint32Array([0, 1, 3]));
    expect(mesh.cutPlanes[0]!.triangles).toEqual(new Uint32Array([0, 1, 2]));

    const conversion = state.nodeFields.potential.descriptor.render!.conversion;
    expect(conversion.maximum_abs_reconstruction_error).toBeGreaterThan(0);
    expect(conversion.maximum_floor_relative_reconstruction_error).toBeLessThanOrEqual(
      conversion.relative_threshold,
    );
    const surface = createDirect3DScalarMesh(mesh, state, "potential", "surface");
    expect(surface.mesh.geometry.getAttribute("position").count).toBe(4);
    expect(surface.mesh.geometry.index!.count).toBe(12);
    expect(surface.mesh.geometry.userData.analysisValuesAuthoritative).toBe(true);
    surface.mesh.geometry.dispose();
    surface.mesh.material.dispose();
  });

  it("rejects status, gate, path, unit, association, provenance, dtype, and cardinality mutations", () => {
    const pending = structuredClone(fixture.index) as unknown as Record<string, any>;
    pending.validation.status = "pending";
    expect(() => parseDirect3DBundleIndex(pending)).toThrow(/validation status is pending/);

    const failed = structuredClone(fixture.index) as unknown as Record<string, any>;
    failed.validation.gates[0].passed = false;
    expect(() => parseDirect3DBundleIndex(failed)).toThrow(/failed gate/);

    const unsafe = structuredClone(fixture.index) as unknown as Record<string, any>;
    unsafe.mesh.analysis_chunk.path = "../secret.bin";
    expect(() => parseDirect3DBundleIndex(unsafe)).toThrow(/unsafe bundle chunk path/);

    const wrongUnit = structuredClone(fixture.index) as unknown as Record<string, any>;
    wrongUnit.states[0].fields.electron_density.unit = "cm^-3";
    expect(() => parseDirect3DBundleIndex(wrongUnit)).toThrow(/unit\/association/);

    const wrongAssociation = structuredClone(fixture.index) as unknown as Record<string, any>;
    wrongAssociation.states[0].fields.potential.association = "cell";
    expect(() => parseDirect3DBundleIndex(wrongAssociation)).toThrow(/unit\/association/);

    const missingProvenance = structuredClone(fixture.index) as unknown as Record<string, any>;
    missingProvenance.states[0].fields.electric_field.source_operation = "";
    expect(() => parseDirect3DBundleIndex(missingProvenance)).toThrow(/source_operation provenance/);

    const wrongDtype = structuredClone(fixture.index) as unknown as Record<string, any>;
    wrongDtype.states[0].fields.potential.analysis.dtype = "float32-le";
    expect(() => parseDirect3DBundleIndex(wrongDtype)).toThrow(/dtype\/cardinality|dtype mismatch/);

    const wrongCardinality = structuredClone(fixture.index) as unknown as Record<string, any>;
    wrongCardinality.states[0].fields.potential.render.surface.shape = [3];
    expect(() => parseDirect3DBundleIndex(wrongCardinality)).toThrow(/byte length|cardinality/);
  });

  it("rejects unsupported vector rendering and exceeded float32 metadata", () => {
    const vectorRender = structuredClone(fixture.index) as unknown as Record<string, any>;
    vectorRender.states[0].fields.electric_field.render =
      vectorRender.states[0].fields.potential.render;
    expect(() => parseDirect3DBundleIndex(vectorRender)).toThrow(
      /unsupported vector\/edge render reassociation/,
    );

    const exceeded = structuredClone(fixture.index) as unknown as Record<string, any>;
    const conversion = exceeded.states[0].fields.potential.render.conversion;
    conversion.maximum_floor_relative_reconstruction_error = 1e-3;
    expect(() => parseDirect3DBundleIndex(exceeded)).toThrow(/float32 error metadata/);
  });

  it("rejects chunk hash, length, non-finite analysis, and malformed render topology", async () => {
    const hashFixture = await buildDirect3DTestFixture();
    const hashState = hashFixture.index.states[0]!;
    const hashPayload = hashFixture.chunks.get(hashState.analysis_chunk.path)!;
    hashPayload[0] = hashPayload[0]! ^ 1;
    const hashLoader = await Direct3DBundleLoader.open(
      "http://fixture.local/bundle/index.json",
      fixtureFetcher(hashFixture),
      { allowSyntheticTestFixture: true },
    );
    await expect(hashLoader.loadState("equilibrium")).rejects.toThrow(/chunk hash mismatch/);

    const lengthFixture = await buildDirect3DTestFixture();
    const lengthState = lengthFixture.index.states[0]!;
    lengthFixture.chunks.set(
      lengthState.render_chunk.path,
      lengthFixture.chunks.get(lengthState.render_chunk.path)!.slice(0, -1),
    );
    const lengthLoader = await Direct3DBundleLoader.open(
      "http://fixture.local/bundle/index.json",
      fixtureFetcher(lengthFixture),
      { allowSyntheticTestFixture: true },
    );
    await expect(lengthLoader.loadState("equilibrium")).rejects.toThrow(/chunk request failed|byte length/);

    const finiteFixture = await buildDirect3DTestFixture();
    const finiteState = finiteFixture.index.states[0]!;
    const potential = finiteState.fields.potential!.analysis;
    const finitePayload = finiteFixture.chunks.get(finiteState.analysis_chunk.path)!;
    new DataView(finitePayload.buffer).setFloat64(potential.byte_offset, Number.NaN, true);
    await rehashChunk(finiteFixture, finiteState.analysis_chunk);
    const finiteLoader = await Direct3DBundleLoader.open(
      "http://fixture.local/bundle/index.json",
      fixtureFetcher(finiteFixture),
      { allowSyntheticTestFixture: true },
    );
    await expect(finiteLoader.loadState("equilibrium")).rejects.toThrow(/non-finite/);

    const topologyFixture = await buildDirect3DTestFixture();
    const topologyChunk = topologyFixture.index.mesh.render_geometry.chunk;
    const triangles = topologyFixture.index.mesh.render_geometry.surface.triangles;
    const topologyPayload = topologyFixture.chunks.get(topologyChunk.path)!;
    new DataView(topologyPayload.buffer).setUint32(triangles.byte_offset, 99, true);
    await rehashChunk(topologyFixture, topologyChunk);
    const topologyLoader = await Direct3DBundleLoader.open(
      "http://fixture.local/bundle/index.json",
      fixtureFetcher(topologyFixture),
      { allowSyntheticTestFixture: true },
    );
    await expect(topologyLoader.loadMesh()).rejects.toThrow(/out-of-range index/);
  });
});
