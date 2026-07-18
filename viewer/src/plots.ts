import {
  displayDomain,
  displayValue,
  inverseDisplayValue,
  transformLabel,
} from "./fieldDisplay";
import { terminalSamples } from "./fieldBundle";
import type { FieldBundle, FieldKey, ProbeResult, SolverState } from "./types";

const SVG_NS = "http://www.w3.org/2000/svg";

interface PlotArea {
  left: number;
  right: number;
  top: number;
  bottom: number;
}

function svgElement<K extends keyof SVGElementTagNameMap>(
  name: K,
  attributes: Record<string, string | number> = {},
): SVGElementTagNameMap[K] {
  const item = document.createElementNS(SVG_NS, name);
  for (const [key, value] of Object.entries(attributes)) {
    item.setAttribute(key, String(value));
  }
  return item;
}

function addText(
  svg: SVGSVGElement,
  text: string,
  x: number,
  y: number,
  className: string,
  anchor: "start" | "middle" | "end" = "start",
): void {
  const label = svgElement("text", {
    x,
    y,
    class: className,
    "text-anchor": anchor,
  });
  label.textContent = text;
  svg.append(label);
}

function scientificTick(value: number): string {
  if (value === 0) return "0";
  return value.toExponential(2);
}

function clear(svg: SVGSVGElement): void {
  while (svg.firstChild !== null) svg.firstChild.remove();
}

export function renderProfilePlot(
  svg: SVGSVGElement,
  bundle: FieldBundle,
  state: SolverState,
  fieldKey: FieldKey,
  probe: ProbeResult,
): void {
  clear(svg);
  const width = 720;
  const height = 230;
  const area: PlotArea = { left: 70, right: 18, top: 18, bottom: 38 };
  svg.setAttribute("viewBox", `0 0 ${width} ${height}`);
  svg.dataset.field = fieldKey;
  svg.dataset.association = state.fields[fieldKey].association;
  svg.dataset.probeValue = probe.value.toPrecision(17);

  const field = state.fields[fieldKey];
  const domain = displayDomain(field);
  const xMin = bundle.mesh.nodes[0]![0];
  const xMax = bundle.mesh.nodes[bundle.mesh.nodes.length - 1]![0];
  const xScale = (xM: number): number =>
    area.left + ((xM - xMin) / (xMax - xMin)) * (width - area.left - area.right);
  const yScale = (value: number): number =>
    area.top +
    ((domain.maximum - displayValue(field, value)) /
      (domain.maximum - domain.minimum || 1)) *
      (height - area.top - area.bottom);

  const frame = svgElement("rect", {
    x: area.left,
    y: area.top,
    width: width - area.left - area.right,
    height: height - area.top - area.bottom,
    class: "plot-frame",
  });
  svg.append(frame);

  if (domain.diverging) {
    const zeroLine = svgElement("line", {
      x1: area.left,
      x2: width - area.right,
      y1: yScale(0),
      y2: yScale(0),
      class: "plot-zero",
    });
    svg.append(zeroLine);
    addText(svg, "0", area.left - 8, yScale(0) + 3, "plot-tick", "end");
  }

  let pathData = "";
  if (field.association === "node") {
    pathData = field.values
      .map((value, index) => {
        const command = index === 0 ? "M" : "L";
        return `${command}${xScale(bundle.mesh.nodes[index]![0])},${yScale(value)}`;
      })
      .join(" ");
  } else {
    field.values.forEach((value, index) => {
      const [node0, node1] = bundle.mesh.elements[index]!;
      const left = xScale(bundle.mesh.nodes[node0]![0]);
      const right = xScale(bundle.mesh.nodes[node1]![0]);
      const y = yScale(value);
      pathData += index === 0 ? `M${left},${y} L${right},${y}` : ` L${left},${y} L${right},${y}`;
    });
  }
  svg.append(svgElement("path", { d: pathData, class: "profile-line" }));

  const probeX = xScale(probe.xM);
  const probeY = yScale(probe.value);
  svg.append(
    svgElement("line", {
      x1: probeX,
      x2: probeX,
      y1: area.top,
      y2: height - area.bottom,
      class: "probe-line",
    }),
  );
  svg.append(
    svgElement("circle", { cx: probeX, cy: probeY, r: 4.5, class: "probe-point" }),
  );

  addText(
    svg,
    scientificTick(inverseDisplayValue(field, domain.maximum)),
    area.left - 8,
    area.top + 4,
    "plot-tick",
    "end",
  );
  addText(
    svg,
    scientificTick(inverseDisplayValue(field, domain.minimum)),
    area.left - 8,
    height - area.bottom + 4,
    "plot-tick",
    "end",
  );
  addText(svg, "0", area.left, height - 13, "plot-tick", "middle");
  addText(svg, `${(xMax * 1e6).toFixed(1)} µm`, width - area.right, height - 13, "plot-tick", "end");
  addText(svg, field.unit, 12, 14, "plot-unit");
  addText(svg, transformLabel(field), width - area.right, 14, "plot-transform", "end");

  const title = svgElement("title");
  title.textContent = `${field.name}: ${field.association}-associated ${transformLabel(field)} profile; raw probe ${probe.value.toPrecision(17)} ${field.unit}`;
  svg.prepend(title);
}

export function renderTerminalPlot(svg: SVGSVGElement, bundle: FieldBundle): void {
  clear(svg);
  const width = 520;
  const height = 230;
  const area: PlotArea = { left: 72, right: 18, top: 18, bottom: 38 };
  const samples = terminalSamples(bundle);
  svg.setAttribute("viewBox", `0 0 ${width} ${height}`);
  svg.dataset.sampleCount = String(samples.length);

  const biases = samples.map((sample) => sample.biasV);
  const currents = samples.flatMap((sample) => [
    sample.anodeCurrentDensity,
    sample.cathodeCurrentDensity,
  ]);
  const rawXMin = Math.min(...biases);
  const rawXMax = Math.max(...biases);
  const xPadding = rawXMax === rawXMin ? 0.05 : 0;
  const xMin = rawXMin - xPadding;
  const xMax = rawXMax + xPadding;
  const currentMagnitude = Math.max(...currents.map(Math.abs), 1e-30);
  const yMin = -currentMagnitude;
  const yMax = currentMagnitude;
  const xScale = (value: number): number =>
    area.left + ((value - xMin) / (xMax - xMin)) * (width - area.left - area.right);
  const yScale = (value: number): number =>
    area.top +
    ((yMax - value) / (yMax - yMin)) * (height - area.top - area.bottom);

  svg.append(
    svgElement("rect", {
      x: area.left,
      y: area.top,
      width: width - area.left - area.right,
      height: height - area.top - area.bottom,
      class: "plot-frame",
    }),
  );
  svg.append(
    svgElement("line", {
      x1: area.left,
      x2: width - area.right,
      y1: yScale(0),
      y2: yScale(0),
      class: "plot-zero",
    }),
  );

  const series = [
    {
      key: "anodeCurrentDensity" as const,
      pointClass: "terminal-point anode",
      lineClass: "terminal-line anode",
    },
    {
      key: "cathodeCurrentDensity" as const,
      pointClass: "terminal-point cathode",
      lineClass: "terminal-line cathode",
    },
  ];
  for (const item of series) {
    const points = samples
      .map((sample) => `${xScale(sample.biasV)},${yScale(sample[item.key])}`)
      .join(" ");
    svg.append(svgElement("polyline", { points, class: item.lineClass }));
    samples.forEach((sample) => {
      const point = svgElement("circle", {
        cx: xScale(sample.biasV),
        cy: yScale(sample[item.key]),
        r: 4,
        class: item.pointClass,
      });
      const title = svgElement("title");
      title.textContent = `${sample.stateId}: ${sample.biasV.toPrecision(17)} V, ${sample[item.key].toPrecision(17)} A/m^2`;
      point.append(title);
      svg.append(point);
    });
  }

  addText(svg, scientificTick(yMax), area.left - 8, area.top + 4, "plot-tick", "end");
  addText(svg, "0", area.left - 8, yScale(0) + 3, "plot-tick", "end");
  addText(
    svg,
    scientificTick(yMin),
    area.left - 8,
    height - area.bottom + 4,
    "plot-tick",
    "end",
  );
  addText(svg, `${rawXMin.toFixed(1)} V`, area.left, height - 13, "plot-tick", "start");
  addText(svg, `${rawXMax.toFixed(1)} V`, width - area.right, height - 13, "plot-tick", "end");
  addText(svg, "A/m^2", 12, 14, "plot-unit");
  addText(svg, "raw terminal values", width - area.right, 14, "plot-transform", "end");

  const title = svgElement("title");
  title.textContent = `${samples.length} accepted solved DC states at 0.1 V spacing; connecting lines join solved samples only`;
  svg.prepend(title);
}
