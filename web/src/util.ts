export const PALETTE = [
  "#00CC96",
  "#19D3F3",
  "#AB63FA",
  "#FFA15A",
  "#FF6692",
  "#FECB52",
  "#636EFA",
];

export function colorMap(tools: readonly string[]): Record<string, string> {
  const out: Record<string, string> = {};
  tools.forEach((t, i) => {
    out[t] = PALETTE[i % PALETTE.length] ?? "#00CC96";
  });
  return out;
}

export function mixHex(hex: string, toward: number, t: number): string {
  const h = hex.replace("#", "");
  if (h.length !== 6) return hex;
  const mix = (i: number) => {
    const c = parseInt(h.slice(i, i + 2), 16);
    return Math.round(c + (toward - c) * t);
  };
  const to = (n: number) => n.toString(16).padStart(2, "0");
  return `#${to(mix(0))}${to(mix(2))}${to(mix(4))}`;
}

export function lightenHex(hex: string): string {
  return mixHex(hex, 255, 0.42);
}

export function unique<T>(arr: T[]): T[] {
  const seen = new Set<T>();
  const out: T[] = [];
  for (const x of arr) {
    if (x == null || seen.has(x)) continue;
    seen.add(x);
    out.push(x);
  }
  return out;
}

export function pct(v: number): string {
  return `${(v * 100).toFixed(1)}%`;
}

export function fmtScore(v: unknown): string {
  if (typeof v !== "number" || !Number.isFinite(v)) return "—";
  return v.toFixed(4);
}

export function fmtNum(v: unknown, digits: number): string {
  if (typeof v !== "number" || !Number.isFinite(v)) return "—";
  return v.toFixed(digits);
}

export function fmtSec(v: unknown): string {
  if (typeof v !== "number" || !Number.isFinite(v)) return "—";
  if (v >= 10) return `${Math.round(v)} s`;
  if (v >= 1) return `${v.toFixed(1)} s`;
  return `${v.toFixed(3)} s`;
}

export function niceMax(v: number): number {
  if (!(v > 0)) return 1;
  const p = 10 ** Math.floor(Math.log10(v));
  const n = v / p;
  const m = n <= 1 ? 1 : n <= 2 ? 2 : n <= 5 ? 5 : 10;
  return m * p;
}

export function countTick(v: number): string {
  const r = Math.round(v);
  return Math.abs(v - r) < 1e-6 ? String(r) : "";
}

export function cmp(a: Record<string, unknown>, b: Record<string, unknown>, key: string, dir: number): number {
  const va = a[key];
  const vb = b[key];
  const na = va == null || (typeof va === "number" && !Number.isFinite(va));
  const nb = vb == null || (typeof vb === "number" && !Number.isFinite(vb));
  if (na && nb) return 0;
  if (na) return 1;
  if (nb) return -1;
  if (typeof va === "number" && typeof vb === "number") return dir * (va - vb);
  return dir * String(va).localeCompare(String(vb));
}

export function downloadText(filename: string, text: string, mime = "text/plain"): void {
  const blob = new Blob([text], { type: mime });
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url;
  a.download = filename;
  a.rel = "noopener";
  document.body.appendChild(a);
  a.click();
  a.remove();
  URL.revokeObjectURL(url);
}

export function rowsToTsv(
  cols: readonly string[],
  rows: readonly Record<string, unknown>[],
): string {
  const cell = (v: unknown) => {
    if (v == null) return "";
    if (typeof v === "number" && !Number.isFinite(v)) return "";
    return String(v).replace(/[\t\r\n]/g, " ");
  };
  const lines = [cols.join("\t")];
  for (const row of rows) lines.push(cols.map((c) => cell(row[c])).join("\t"));
  return `${lines.join("\n")}\n`;
}

export function downloadSvg(filename: string, svg: SVGSVGElement): void {
  const clone = svg.cloneNode(true) as SVGSVGElement;
  clone.setAttribute("xmlns", "http://www.w3.org/2000/svg");
  const vb = (clone.getAttribute("viewBox") || "0 0 920 360").trim().split(/[\s,]+/);
  const w = vb[2] || "920";
  const h = vb[3] || "360";
  const bg = document.createElementNS("http://www.w3.org/2000/svg", "rect");
  bg.setAttribute("x", "0");
  bg.setAttribute("y", "0");
  bg.setAttribute("width", w);
  bg.setAttribute("height", h);
  bg.setAttribute("fill", "#ffffff");
  clone.insertBefore(bg, clone.firstChild);
  const xml = `<?xml version="1.0" encoding="UTF-8"?>\n${new XMLSerializer().serializeToString(clone)}`;
  downloadText(filename, xml, "image/svg+xml");
}

export function downloadBytes(filename: string, bytes: Uint8Array): void {
  const blob = new Blob([bytes.slice()]);
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url;
  a.download = filename;
  a.rel = "noopener";
  document.body.appendChild(a);
  a.click();
  a.remove();
  URL.revokeObjectURL(url);
}

export function fileTag(s: string): string {
  return String(s).replace(/[^\w.-]+/g, "_");
}

export function kpiEl(value: string, lab: string, good = false): HTMLElement {
  const d = document.createElement("div");
  d.className = "kpi";
  const v = document.createElement("div");
  v.className = good ? "val good" : "val";
  v.textContent = value;
  const l = document.createElement("div");
  l.className = "lab";
  l.textContent = lab;
  d.appendChild(v);
  d.appendChild(l);
  return d;
}

export function fillLegend(el: Element | null, series: { name: string; color: string }[]): void {
  if (!el) return;
  el.replaceChildren();
  for (const s of series) {
    const span = document.createElement("span");
    const dot = document.createElement("i");
    dot.style.background = s.color;
    span.appendChild(dot);
    span.appendChild(document.createTextNode(s.name));
    el.appendChild(span);
  }
}

export function appendTh(tr: HTMLElement, text: string, num = false): void {
  const th = document.createElement("th");
  if (num) th.className = "num";
  th.textContent = text;
  tr.appendChild(th);
}

let tipEl: HTMLElement | null = null;

export function ensureTip(): HTMLElement {
  if (tipEl) return tipEl;
  const el = document.createElement("div");
  el.id = "tip";
  el.hidden = true;
  document.body.appendChild(el);
  tipEl = el;
  return el;
}

export function bindTip(el: Element, title: string, rows: [string, string][]): void {
  const tip = ensureTip();
  const move = (ev: Event) => {
    const e = ev as MouseEvent;
    tip.style.left = `${e.clientX + 14}px`;
    tip.style.top = `${e.clientY + 14}px`;
  };
  el.addEventListener("mouseenter", (ev) => {
    tip.hidden = false;
    tip.replaceChildren();
    const st = document.createElement("strong");
    st.textContent = title;
    tip.appendChild(st);
    for (const [name, val] of rows) {
      const line = document.createElement("div");
      line.className = "row";
      const n = document.createElement("span");
      n.textContent = name;
      const b = document.createElement("b");
      b.textContent = val;
      line.appendChild(n);
      line.appendChild(b);
      tip.appendChild(line);
    }
    move(ev);
  });
  el.addEventListener("mousemove", move);
  el.addEventListener("mouseleave", () => {
    tip.hidden = true;
  });
}
