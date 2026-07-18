import { expect, test, type Page } from "@playwright/test";

import {
  buildDirect3DTestFixture,
  type Direct3DTestFixture,
} from "../src/direct3dTestFixture";

async function installFixtureRoutes(
  page: Page,
  fixture: Direct3DTestFixture,
  requestedChunks: string[],
): Promise<void> {
  await page.route("**/data/direct-3d-fixture/**", async (route) => {
    const url = new URL(route.request().url());
    if (!url.pathname.includes("/data/direct-3d-fixture/")) {
      await route.fallback();
      return;
    }
    if (url.pathname.endsWith("/index.json")) {
      await route.fulfill({ json: fixture.index });
      return;
    }
    const entry = [...fixture.chunks.entries()].find(([path]) =>
      url.pathname.endsWith(`/${path}`),
    );
    if (entry === undefined) {
      await route.fulfill({ status: 404, body: "missing synthetic chunk" });
      return;
    }
    requestedChunks.push(entry[0]);
    expect(route.request().headers().range).toBe(`bytes=0-${entry[1].byteLength - 1}`);
    await route.fulfill({
      status: 206,
      contentType: "application/octet-stream",
      body: Buffer.from(entry[1]),
      headers: {
        "Content-Range": `bytes 0-${entry[1].byteLength - 1}/${entry[1].byteLength}`,
      },
    });
  });
}

test("direct-3D mode loads selected states and keeps probes float64-authoritative", async ({
  page,
}) => {
  const fixture = await buildDirect3DTestFixture();
  const requestedChunks: string[] = [];
  await installFixtureRoutes(page, fixture, requestedChunks);
  await page.goto("/?direct3dFixture=/data/direct-3d-fixture/index.json");

  await expect(
    page.getByRole("heading", { name: "Direct 3D p-n junction field viewer" }),
  ).toBeVisible();
  await expect(page.getByTestId("status-badge")).toHaveText("Accepted");
  await expect(page.getByTestId("symmetry-label")).toContainText("Direct 3D solve");
  await expect(page.getByTestId("symmetry-label")).toContainText(
    "no symmetry extrusion",
  );
  await expect(page.getByTestId("symmetry-label")).toContainText(
    "synthetic fixture 0",
  );
  await expect(page.getByTestId("state-select").locator("option")).toHaveCount(2);
  await expect(page.getByTestId("field-select").locator("option")).toHaveCount(14);
  await expect(page.getByTestId("geometry-select").locator("option")).toHaveCount(2);

  const canvas = page.getByTestId("field-canvas");
  await expect(canvas).toHaveAttribute("data-renderer-ready", "true");
  await expect(canvas).toHaveAttribute("data-geometry", "surface");
  await expect(canvas).toHaveAttribute("data-geometry-node-count", "4");
  await expect(canvas).toHaveAttribute("data-geometry-triangle-count", "4");
  await expect(canvas).toHaveAttribute("data-render-association", "node");
  await expect(canvas).toHaveAttribute("data-render-dtype", "float32-le");

  const probe = page.getByTestId("probe-value");
  await expect(probe).toHaveAttribute("data-source-dtype", "float64-le");
  await expect(probe).toHaveAttribute("data-association", "node");
  const equilibriumNode = Number(await probe.getAttribute("data-sample-index"));
  const equilibriumRaw = Number(await probe.getAttribute("data-raw-value"));
  expect(equilibriumRaw).toBe(
    fixture.analysisValues.equilibrium!.electron_density![equilibriumNode],
  );
  await expect(page.getByTestId("probe-association")).toContainText(
    "authoritative node-associated float64-le",
  );
  await expect(page.getByTestId("legend-disclosure")).toContainText(
    "Declared float32 render error",
  );
  expect(requestedChunks.some((path) => path.includes("forward-0p1V"))).toBe(false);

  await page.getByTestId("state-select").selectOption("forward-0p1V");
  await expect(page.getByTestId("state-select")).toBeEnabled();
  await expect
    .poll(async () => Number(await probe.getAttribute("data-raw-value")))
    .toBe(fixture.analysisValues["forward-0p1V"]!.electron_density![equilibriumNode]);
  expect(requestedChunks).toContain("states/forward-0p1V.analysis.bin");
  expect(requestedChunks).toContain("states/forward-0p1V.render.bin");

  await page.getByTestId("geometry-select").selectOption("centre-y");
  await expect(canvas).toHaveAttribute("data-geometry", "centre-y");
  await expect(canvas).toHaveAttribute("data-geometry-node-count", "3");
  await expect(canvas).toHaveAttribute("data-geometry-triangle-count", "1");

  await page.getByTestId("field-select").selectOption("electric_field:y");
  await expect(canvas).toHaveAttribute("data-geometry", "analysis-element-edge");
  await expect(canvas).toHaveAttribute("data-render-association", "none-analysis-only");
  await expect(canvas).toHaveAttribute("data-render-dtype", "none");
  await expect(probe).toHaveAttribute("data-association", "element-edge");
  await expect(probe).toHaveAttribute("data-component", "y");
  const elementEdge = Number(await probe.getAttribute("data-sample-index"));
  expect(Number(await probe.getAttribute("data-raw-value"))).toBe(
    fixture.analysisValues["forward-0p1V"]!.electric_field![elementEdge * 3 + 1],
  );
  await expect(page.getByTestId("probe-association")).toContainText("no node reassociation");
  await expect(page.getByTestId("legend-disclosure")).toContainText("no render payload");
});

test("a pending direct-3D index cannot fetch chunks or enter Three.js", async ({ page }) => {
  const fixture = await buildDirect3DTestFixture();
  (fixture.index.validation as { status: string }).status = "pending";
  const requestedChunks: string[] = [];
  await installFixtureRoutes(page, fixture, requestedChunks);
  await page.goto("/?direct3dFixture=/data/direct-3d-fixture/index.json");
  await expect(page.getByTestId("status-badge")).toHaveText("Rejected");
  await expect(page.getByRole("alert")).toContainText("validation status is pending");
  await expect(page.getByTestId("field-canvas")).not.toHaveAttribute(
    "data-renderer-ready",
    "true",
  );
  expect(requestedChunks).toEqual([]);
});
