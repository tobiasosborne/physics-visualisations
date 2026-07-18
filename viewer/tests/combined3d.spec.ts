import { expect, test, type Page } from "@playwright/test";

import {
  buildCombined3DTestFixture,
  type Combined3DTestFixture,
} from "../src/combined3dTestFixture";

async function installFixtureRoutes(
  page: Page,
  fixture: Combined3DTestFixture,
  requests: string[],
): Promise<void> {
  await page.route("**/data/combined-fixture/**", async (route) => {
    const url = new URL(route.request().url());
    if (!url.pathname.includes("/data/combined-fixture/")) {
      await route.fallback();
      return;
    }
    requests.push(url.pathname);
    if (url.pathname.endsWith("/combined-index.json")) {
      await route.fulfill({ json: fixture.index });
      return;
    }
    const marker = "/data/combined-fixture/";
    const path = url.pathname.slice(url.pathname.indexOf(marker) + marker.length);
    const payload = fixture.files.get(path);
    if (payload === undefined) {
      await route.fulfill({ status: 404, body: "missing combined synthetic fixture file" });
      return;
    }
    const range = route.request().headers().range;
    if (range !== undefined) expect(range).toBe(`bytes=0-${payload.byteLength - 1}`);
    await route.fulfill({
      status: range === undefined ? 200 : 206,
      contentType: path.endsWith(".json") ? "application/json" : "application/octet-stream",
      body: Buffer.from(payload),
      headers: range === undefined ? {} : {
        "Content-Range": `bytes 0-${payload.byteLength - 1}/${payload.byteLength}`,
      },
    });
  });
}

test("development-only combined mode keeps exact semiconductor and MFEM probes scientifically labelled", async ({ page }) => {
  const fixture = await buildCombined3DTestFixture();
  const requests: string[] = [];
  await installFixtureRoutes(page, fixture, requests);
  await page.goto(
    "/?combined3dFixture=/data/combined-fixture/combined-index.json" +
      "&mfemSamplingFixture=/data/combined-fixture/mfem-viewer-sampling-index.json",
  );

  await expect(page.getByRole("heading", { name: "Combined diode and self-field viewer" })).toBeVisible();
  await expect(page.getByTestId("status-badge")).toHaveText("Test only");
  await expect(page.getByTestId("symmetry-label")).toContainText("Synthetic viewer control · no physics");
  await expect(page.getByTestId("symmetry-label")).toContainText("forbidden in production combined3d mode");
  await expect(page.getByTestId("state-select").locator("option")).toHaveCount(1);
  await expect(page.getByTestId("field-select").locator("option")).toHaveCount(23);
  await expect(
    page
      .getByTestId("field-select")
      .locator('option[value^="magnetics:magnetic_vector_potential:"]'),
  ).toHaveCount(4);
  await expect(
    page.getByTestId("field-select").locator("option", { hasText: "Current transfer" }),
  ).toBeDisabled();

  const canvas = page.getByTestId("field-canvas");
  await expect(canvas).toHaveAttribute("data-renderer-ready", "true");
  await expect(canvas).toHaveAttribute("data-domain", "semiconductor");
  await expect(page.getByTestId("probe-value")).toHaveAttribute("data-source-dtype", "float64-le");
  expect(requests.some((path) => path.endsWith("A.cells.f64le"))).toBe(false);
  expect(requests.some((path) => path.endsWith("B.cells.f64le"))).toBe(false);

  await page.getByTestId("field-select").selectOption("magnetics:magnetic_vector_potential:x");
  await expect(page.getByTestId("field-select")).toBeEnabled();
  await expect(canvas).toHaveAttribute("data-domain", "magnetics");
  await expect(canvas).toHaveAttribute("data-geometry", "mfem-tetrahedron-centroids");
  await expect(canvas).toHaveAttribute("data-render-dtype", "float32");
  await expect(canvas).toHaveAttribute("data-render-association", "cell-sample-of-Nedelec-Hcurl-grid-function");
  await expect(page.getByTestId("probe-value")).toHaveAttribute("data-source-association", "Nedelec-Hcurl-grid-function");
  await expect(page.getByTestId("probe-association")).toContainText("MFEM-evaluated");
  await expect(page.getByTestId("probe-association")).toContainText("No browser interpolation");
  await expect(page.getByTestId("legend-disclosure")).toContainText(
    "No browser interpolation, projection, field-line integration, or particle model",
  );
  expect(Number(await page.getByTestId("probe-value").getAttribute("data-raw-value"))).toBe(fixture.magneticA[1]![0]);
  expect(requests).toContain("/data/combined-fixture/sampling/browser/mesh.positions.f64le");
  expect(requests).toContain("/data/combined-fixture/sampling/browser/A.cells.f64le");
  expect(requests).toContain("/data/combined-fixture/sampling/browser/B.cells.f64le");

  await page.getByTestId("field-select").selectOption("magnetics:magnetic_flux_density:x");
  await expect(page.getByTestId("probe-value")).toHaveAttribute(
    "data-source-association",
    "Raviart-Thomas-Hdiv-grid-function",
  );
  expect(Number(await page.getByTestId("probe-value").getAttribute("data-raw-value"))).toBe(
    fixture.magneticB[1]![0],
  );
});

test("production combined3d rejects the accepted-shaped synthetic control", async ({ page }) => {
  const fixture = await buildCombined3DTestFixture();
  const requests: string[] = [];
  await installFixtureRoutes(page, fixture, requests);
  await page.goto("/?combined3d=/data/combined-fixture/combined-index.json");
  await expect(page.getByTestId("status-badge")).toHaveText("Rejected");
  await expect(page.getByRole("alert")).toContainText("synthetic/test-only combined artifacts are forbidden");
  await expect(page.getByTestId("field-canvas")).not.toHaveAttribute("data-renderer-ready", "true");
  expect(requests.some((path) => path.endsWith(".bin"))).toBe(false);
  expect(requests.some((path) => path.endsWith(".samples.json"))).toBe(false);
});

test("a rejected combined composition cannot fetch any upstream index", async ({ page }) => {
  const fixture = await buildCombined3DTestFixture();
  (fixture.index.validation as unknown as { status: string }).status = "rejected";
  const requests: string[] = [];
  await installFixtureRoutes(page, fixture, requests);
  await page.goto("/?combined3dFixture=/data/combined-fixture/combined-index.json");
  await expect(page.getByTestId("status-badge")).toHaveText("Rejected");
  await expect(page.getByRole("alert")).toContainText("validation status/claim is rejected");
  expect(requests).toEqual(["/data/combined-fixture/combined-index.json"]);
});
