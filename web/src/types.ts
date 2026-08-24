export type MetricRow = {
  panel: string;
  pred: string;
  ref: string;
  metric: string;
  species?: string;
  v: number;
  d: number;
  j: number;
  n: number;
  v_n?: number;
  d_n?: number;
  j_n?: number;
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
  sim_fasta?: string;
  sim_airr?: string;
  germline_fasta?: string;
};

export type RunReport = {
  schema_version: number;
  suite: string;
  mode: string;
  step: number | null;
  tags: Record<string, unknown>;
  tools: string[];
  panels: Record<string, PanelMeta>;
  metrics: MetricRow[];
  timing: TimingRow[];
  span_gallery?: unknown[];
  call_miss?: unknown[];
};

export function isRunReport(x: unknown): x is RunReport {
  if (typeof x !== "object" || x === null) return false;
  const o = x as Record<string, unknown>;
  return Array.isArray(o.metrics) && Array.isArray(o.timing) && typeof o.suite === "string";
}
