export type MetricRow = {
  panel: string;
  pred: string;
  ref: string;
  metric: string;
  species?: string;
  v?: number;
  d?: number;
  j?: number;
  c?: number;
  n: number;
  v_n?: number;
  d_n?: number;
  j_n?: number;
  c_n?: number;
  fwr1?: number;
  cdr1?: number;
  fwr2?: number;
  cdr2?: number;
  fwr3?: number;
  cdr3?: number;
  fwr4?: number;
  fwr1_n?: number;
  cdr1_n?: number;
  fwr2_n?: number;
  cdr2_n?: number;
  fwr3_n?: number;
  cdr3_n?: number;
  fwr4_n?: number;
};

export type TimingRow = {
  panel: string;
  tool: string;
  species?: string;
  wall_s: number | null;
  n_sequences: number;
  seq_per_s: number | null;
};

export type PanelMeta = {
  label?: string;
  species?: string;
  n?: number;
  kind?: string;
  has_gold?: boolean;
  constant_alleles?: number;
  sim_fasta?: string;
  sim_airr?: string;
  germline_fasta?: string;
};

export type ToolCommand = {
  name: string;
  threads?: number | null;
  prep?: string[];
  timed?: string[];
  post?: string[];
  notes?: string;
  script?: string;
};

export type RunReport = {
  schema_version: number;
  suite: string;
  mode: string;
  step: number | null;
  tags: Record<string, unknown>;
  tools: string[];
  tool_commands?: ToolCommand[];
  panels: Record<string, PanelMeta>;
  metrics: MetricRow[];
  timing: TimingRow[];
  span_gallery?: unknown[];
  call_miss?: unknown[];
  curves?: unknown;
};

export type CurvePoint = {
  tool: string;
  x: number;
  y: number;
  v?: number;
  d?: number;
  j?: number;
};

export type CurvePanel = {
  id: string;
  label: string;
  points: CurvePoint[];
};

export type CurveSpec = {
  id: string;
  title: string;
  blurb: string;
  x_label: string;
  y_label: string;
  y_kind: "percent" | "rate";
  x_scale?: "linear" | "index";
  y_scale?: "linear" | "log";
  panels: CurvePanel[];
};

function finiteNum(x: unknown): number | undefined {
  return typeof x === "number" && Number.isFinite(x) ? x : undefined;
}

export function parseCurves(raw: unknown): CurveSpec[] {
  if (!Array.isArray(raw)) return [];
  const out: CurveSpec[] = [];
  for (const item of raw) {
    if (typeof item !== "object" || item === null) continue;
    const o = item as Record<string, unknown>;
    if (typeof o.id !== "string" || typeof o.title !== "string" || !Array.isArray(o.panels)) continue;
    const panels: CurvePanel[] = [];
    for (const panel of o.panels) {
      if (typeof panel !== "object" || panel === null) continue;
      const p = panel as Record<string, unknown>;
      if (typeof p.id !== "string" || typeof p.label !== "string" || !Array.isArray(p.points)) continue;
      const points: CurvePoint[] = [];
      for (const point of p.points) {
        if (typeof point !== "object" || point === null) continue;
        const q = point as Record<string, unknown>;
        const x = finiteNum(q.x);
        const y = finiteNum(q.y);
        if (typeof q.tool !== "string" || x === undefined || y === undefined) continue;
        const row: CurvePoint = { tool: q.tool, x, y };
        const v = finiteNum(q.v);
        const d = finiteNum(q.d);
        const j = finiteNum(q.j);
        if (v !== undefined) row.v = v;
        if (d !== undefined) row.d = d;
        if (j !== undefined) row.j = j;
        points.push(row);
      }
      if (points.length) panels.push({ id: p.id, label: p.label, points });
    }
    if (!panels.length) continue;
    out.push({
      id: o.id,
      title: o.title,
      blurb: typeof o.blurb === "string" ? o.blurb : "",
      x_label: typeof o.x_label === "string" ? o.x_label : "",
      y_label: typeof o.y_label === "string" ? o.y_label : "",
      y_kind: o.y_kind === "rate" ? "rate" : "percent",
      x_scale: o.x_scale === "index" ? "index" : "linear",
      y_scale: o.y_scale === "log" ? "log" : "linear",
      panels,
    });
  }
  return out;
}

export function isRunReport(x: unknown): x is RunReport {
  if (typeof x !== "object" || x === null) return false;
  const o = x as Record<string, unknown>;
  return Array.isArray(o.metrics) && Array.isArray(o.timing) && typeof o.suite === "string";
}
