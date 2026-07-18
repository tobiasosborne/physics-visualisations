import { expect, test } from "@playwright/test";
import { readFileSync } from "node:fs";

interface ExpectedBundle {
  mesh: { nodes: [number, number, number][] };
  states: {
    id: string;
    fields: Record<string, { values: number[] }>;
  }[];
}

const EXPECTED_BUNDLE = JSON.parse(
  readFileSync(
    new URL(
      "../public/data/pn-junction-1d-dc-sweep-v0.field-bundle.json",
      import.meta.url,
    ),
    "utf8",
  ),
) as ExpectedBundle;

function expectedState(stateId: string): ExpectedBundle["states"][number] {
  const state = EXPECTED_BUNDLE.states.find(({ id }) => id === stateId);
  if (state === undefined) throw new Error(`missing expected state ${stateId}`);
  return state;
}

const EXPECTED_UNITS: Record<string, string> = {
  electron_density: "m^-3",
  hole_density: "m^-3",
  net_doping: "m^-3",
  charge_density: "C/m^3",
  potential: "V",
  srh_recombination_rate: "m^-3*s^-1",
  electric_field: "V/m",
  electron_current_density: "A/m^2",
  hole_current_density: "A/m^2",
  total_current_density: "A/m^2",
};

const EXPECTED_ASSOCIATIONS: Record<string, string> = {
  electron_density: "node",
  hole_density: "node",
  net_doping: "node",
  charge_density: "node",
  potential: "node",
  srh_recombination_rate: "node",
  electric_field: "edge",
  electron_current_density: "edge",
  hole_current_density: "edge",
  total_current_density: "edge",
};

test("all accepted field contracts reach the browser with exact representative probes", async ({
  page,
}) => {
  await page.goto("/");

  await expect(page.getByRole("heading", { name: "P-N junction field viewer" })).toBeVisible();
  await expect(page.getByTestId("status-badge")).toHaveText("Accepted");
  await expect(page.getByTestId("symmetry-label")).toContainText("Symmetry extrusion");
  await expect(page.getByTestId("state-select").locator("option")).toHaveCount(11);
  await expect(page.getByTestId("field-select").locator("option")).toHaveCount(10);

  const canvas = page.getByTestId("field-canvas");
  await expect(canvas).toBeVisible();
  await expect(canvas).toHaveAttribute("data-renderer-ready", "true");

  for (const [fieldKey, unit] of Object.entries(EXPECTED_UNITS)) {
    const option = page
      .getByTestId("field-select")
      .locator(`option[value="${fieldKey}"]`);
    await expect(option).toHaveAttribute("data-unit", unit);
    await expect(option).toHaveAttribute(
      "data-association",
      EXPECTED_ASSOCIATIONS[fieldKey]!,
    );
  }

  await expect(page.getByTestId("field-select")).toHaveValue("electron_density");
  const nodeProbe = page.getByTestId("probe-value");
  const nodeRaw = Number(await nodeProbe.getAttribute("data-raw-value"));
  const nodeXM = Number(await nodeProbe.getAttribute("data-x-m"));
  const nodes = EXPECTED_BUNDLE.mesh.nodes.map((node) => node[0]);
  const nodeValues = expectedState("equilibrium").fields.electron_density!
    .values;
  const high = nodes.findIndex((x) => x >= nodeXM);
  const low = high - 1;
  const fraction = (nodeXM - nodes[low]!) / (nodes[high]! - nodes[low]!);
  const expectedNode =
    high <= 0
      ? nodeValues[0]!
      : nodeValues[low]! * (1 - fraction) + nodeValues[high]! * fraction;
  expect(Math.abs(nodeRaw - expectedNode) / expectedNode).toBeLessThan(1e-14);
  await expect(page.getByTestId("probe-association")).toContainText("Node field");

  await page.getByTestId("state-select").selectOption("forward-0p1V");
  await page.getByTestId("field-select").selectOption("electric_field");
  const edgeProbe = page.getByTestId("probe-value");
  await expect(edgeProbe).toHaveAttribute("data-association", "edge");
  const edgeIndex = Number(await edgeProbe.getAttribute("data-sample-index"));
  const edgeRaw = Number(await edgeProbe.getAttribute("data-raw-value"));
  const expectedEdge =
    expectedState("forward-0p1V").fields.electric_field!.values[edgeIndex];
  expect(edgeRaw).toBe(expectedEdge);
  await expect(page.getByTestId("probe-association")).toContainText(
    `Edge ${edgeIndex}`,
  );
  await expect(page.getByTestId("profile-plot")).toHaveAttribute(
    "data-association",
    "edge",
  );
  await expect(page.getByTestId("legend-transform")).toContainText("sign(v)");

  await page.getByTestId("field-select").selectOption("potential");
  await expect(page.locator("#legend-min")).toHaveText("-3.576e-1");
  await expect(page.getByTestId("legend-disclosure")).toContainText(
    "Exact raw data extrema: -2.576e-1 to 3.576e-1 V",
  );

  await expect(page.getByTestId("terminal-plot")).toHaveAttribute(
    "data-sample-count",
    "11",
  );
  await expect(page.getByTestId("terminal-note")).toContainText(
    "Eleven solved states",
  );
  await expect(page.getByTestId("terminal-plot").locator("polyline")).toHaveCount(2);
  await expect(page.getByTestId("terminal-plot").locator("circle")).toHaveCount(22);
});

test("an unaccepted bundle cannot enter the renderer", async ({ page }) => {
  await page.route(
    "**/data/pn-junction-1d-dc-sweep-v0.field-bundle.json",
    async (route) => {
      const response = await route.fetch();
      const body = await response.json();
      body.validation.status = "pending";
      await route.fulfill({ response, json: body });
    },
  );
  await page.goto("/");
  await expect(page.getByTestId("status-badge")).toHaveText("Rejected");
  await expect(page.getByRole("alert")).toContainText("validation status is pending");
  await expect(page.getByTestId("field-canvas")).not.toHaveAttribute(
    "data-renderer-ready",
    "true",
  );
});

test("a malformed sweep bundle cannot enter the renderer", async ({ page }) => {
  await page.route(
    "**/data/pn-junction-1d-dc-sweep-v0.field-bundle.json",
    async (route) => {
      const response = await route.fetch();
      const body = await response.json();
      body.states[0].fields.electric_field.unit = "V/cm";
      await route.fulfill({ response, json: body });
    },
  );
  await page.goto("/");
  await expect(page.getByTestId("status-badge")).toHaveText("Rejected");
  await expect(page.getByRole("alert")).toContainText(
    "electric_field metadata violates",
  );
  await expect(page.getByTestId("field-canvas")).not.toHaveAttribute(
    "data-renderer-ready",
    "true",
  );
});
