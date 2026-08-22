const PALETTE = ["#8fbf88", "#d4a574", "#7eb6c9", "#c48a9a", "#b8a06a", "#9aa3c4"];

export function colorOf(tool: string, tools: readonly string[]): string {
  const i = Math.max(0, tools.indexOf(tool));
  return PALETTE[i % PALETTE.length] ?? "#8fbf88";
}

export type GroupedBar = {
  group: string;
  series: { name: string; value: number; color: string }[];
};

export function groupedBars(groups: GroupedBar[], opts: { width?: number; height?: number } = {}): SVGSVGElement {
  const width = opts.width ?? 720;
  const height = opts.height ?? 220;
  const pad = { t: 12, r: 12, b: 36, l: 44 };
  const innerW = width - pad.l - pad.r;
  const innerH = height - pad.t - pad.b;
  const nG = Math.max(groups.length, 1);
  const gW = innerW / nG;
  const nS = Math.max(...groups.map((g) => g.series.length), 1);
  const barW = Math.min(28, (gW * 0.62) / nS);
  const gap = 4;

  const svg = document.createElementNS("http://www.w3.org/2000/svg", "svg");
  svg.setAttribute("viewBox", `0 0 ${width} ${height}`);
  svg.setAttribute("role", "img");

  for (const tick of [0, 0.25, 0.5, 0.75, 1]) {
    const y = pad.t + innerH * (1 - tick);
    const line = document.createElementNS("http://www.w3.org/2000/svg", "line");
    line.setAttribute("x1", String(pad.l));
    line.setAttribute("x2", String(width - pad.r));
    line.setAttribute("y1", String(y));
    line.setAttribute("y2", String(y));
    line.setAttribute("class", "grid");
    svg.appendChild(line);
    const lab = document.createElementNS("http://www.w3.org/2000/svg", "text");
    lab.setAttribute("x", String(pad.l - 8));
    lab.setAttribute("y", String(y + 4));
    lab.setAttribute("class", "tick");
    lab.setAttribute("text-anchor", "end");
    lab.textContent = String(Math.round(tick * 100));
    svg.appendChild(lab);
  }

  groups.forEach((g, gi) => {
    const cx = pad.l + gW * gi + gW / 2;
    const total = g.series.length * barW + (g.series.length - 1) * gap;
    g.series.forEach((s, si) => {
      const v = Number.isFinite(s.value) ? Math.min(1, Math.max(0, s.value)) : 0;
      const h = innerH * v;
      const x = cx - total / 2 + si * (barW + gap);
      const y = pad.t + innerH - h;
      const rect = document.createElementNS("http://www.w3.org/2000/svg", "rect");
      rect.setAttribute("x", String(x));
      rect.setAttribute("y", String(y));
      rect.setAttribute("width", String(barW));
      rect.setAttribute("height", String(Math.max(h, 0)));
      rect.setAttribute("rx", "2");
      rect.setAttribute("fill", s.color);
      rect.setAttribute("title", `${s.name} ${g.group} ${(v * 100).toFixed(1)}%`);
      svg.appendChild(rect);
    });
    const lab = document.createElementNS("http://www.w3.org/2000/svg", "text");
    lab.setAttribute("x", String(cx));
    lab.setAttribute("y", String(height - 12));
    lab.setAttribute("class", "axis");
    lab.setAttribute("text-anchor", "middle");
    lab.textContent = g.group;
    svg.appendChild(lab);
  });

  return svg;
}

export function hBars(
  rows: { name: string; value: number; color: string; unit?: string }[],
  opts: { width?: number; height?: number } = {},
): SVGSVGElement {
  const width = opts.width ?? 720;
  const rowH = 36;
  const height = opts.height ?? Math.max(80, rows.length * rowH + 16);
  const pad = { t: 8, r: 72, b: 8, l: 120 };
  const innerW = width - pad.l - pad.r;
  const max = Math.max(...rows.map((r) => r.value), 1e-9);
  const svg = document.createElementNS("http://www.w3.org/2000/svg", "svg");
  svg.setAttribute("viewBox", `0 0 ${width} ${height}`);
  svg.setAttribute("role", "img");
  rows.forEach((r, i) => {
    const y = pad.t + i * rowH;
    const name = document.createElementNS("http://www.w3.org/2000/svg", "text");
    name.setAttribute("x", String(pad.l - 12));
    name.setAttribute("y", String(y + 18));
    name.setAttribute("class", "axis");
    name.setAttribute("text-anchor", "end");
    name.textContent = r.name;
    svg.appendChild(name);
    const w = innerW * (r.value / max);
    const rect = document.createElementNS("http://www.w3.org/2000/svg", "rect");
    rect.setAttribute("x", String(pad.l));
    rect.setAttribute("y", String(y + 6));
    rect.setAttribute("width", String(Math.max(w, 0)));
    rect.setAttribute("height", "16");
    rect.setAttribute("rx", "2");
    rect.setAttribute("fill", r.color);
    svg.appendChild(rect);
    const val = document.createElementNS("http://www.w3.org/2000/svg", "text");
    val.setAttribute("x", String(pad.l + w + 8));
    val.setAttribute("y", String(y + 18));
    val.setAttribute("class", "tick");
    val.setAttribute("text-anchor", "start");
    val.textContent = r.unit ? `${r.value.toFixed(1)} ${r.unit}` : r.value.toFixed(1);
    svg.appendChild(val);
  });
  return svg;
}
