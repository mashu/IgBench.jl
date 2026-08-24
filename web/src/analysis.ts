import type { CallRow, Span } from "./airr";
import { spanEmpty } from "./airr";
import type { WasmApi } from "./wasm";
import type { MsaRow } from "./msa";

export type Locus = "v" | "d" | "j";
export type Kind = "start" | "stop";

export const LOCI: Locus[] = ["v", "d", "j"];

export type OffsetHist = {
  n: number;
  zeros: number;
  missing: number;
  bins: [number, number][];
};

export type MissRead = {
  sequence_id: string;
  sequence: string;
  length: number;
  span: [number, number] | null;
  v_call: string;
  d_call: string;
  j_call: string;
  d_nt: string;
};

export type OffsetRead = MissRead & {
  delta: number | "miss";
  winner_delta: number | "miss" | null;
  gold_span: [number, number] | null;
  pred_span: [number, number] | null;
  gold_call: string;
  index: number;
};

export function callEmpty(s: string): boolean {
  const t = s.trim();
  return !t || t === "NA" || t === ".";
}

export function locusSpan(r: CallRow, loc: Locus): Span {
  return r[loc];
}

export function locusCall(r: CallRow, loc: Locus): string {
  return loc === "v" ? r.v_call : loc === "d" ? r.d_call : r.j_call;
}

export function primaryCall(field: string): string {
  const s = field.trim();
  if (callEmpty(s)) return "";
  const c = s.indexOf(",");
  return c < 0 ? s : s.slice(0, c).trim();
}

/** Comma-split AIRR alleles. Slash is part of an IMGT dual name. */
export function parseAlleleCalls(field: string): string[] {
  const s = field.trim();
  if (!s || s === "NA" || s === ".") return [];
  const out: string[] = [];
  const seen = new Set<string>();
  for (const part of s.split(",")) {
    const t = part.trim();
    if (!t || seen.has(t)) continue;
    seen.add(t);
    out.push(t);
  }
  return out;
}

/**
 * IgBench allele score. Both empty → 1. Empty gold or empty pred → 0.
 * Full-string match → 1. Else any pred token in gold tokens → 1 / n_pred.
 */
export function alleleScore(pred: string, gold: string): number {
  const gEmpty = callEmpty(gold);
  const pEmpty = callEmpty(pred);
  if (gEmpty && pEmpty) return 1;
  if (gEmpty || pEmpty) return 0;
  const p = pred.trim();
  const g = gold.trim();
  if (p === g) return 1;
  const preds = parseAlleleCalls(p);
  if (!preds.length) return 0;
  const golds = new Set(parseAlleleCalls(g));
  if (!golds.size) return 0;
  if (!preds.some((t) => golds.has(t))) return 0;
  return 1 / preds.length;
}

export function callHitsGold(pred: string, gold: string): boolean {
  return alleleScore(pred, gold) > 0;
}

export type MissVsRefKind = "shared" | "ref_wrong" | "ref_correct";

export type MissVsRefSplit = {
  shared: number;
  refWrong: number;
  refCorrect: number;
};

export function missKindVsRef(
  gold: CallRow,
  tool: CallRow,
  ref: CallRow,
  loc: Locus,
): MissVsRefKind | null {
  if (callEmpty(locusCall(gold, loc))) return null;
  if (!callEmpty(locusCall(tool, loc))) return null;
  if (callEmpty(locusCall(ref, loc))) return "shared";
  return callHitsGold(locusCall(ref, loc), locusCall(gold, loc))
    ? "ref_correct"
    : "ref_wrong";
}

export function splitMissVsRef(
  gold: CallRow[],
  preds: Record<string, CallRow[]>,
  tool: string,
  loc: Locus,
  ref: string | null,
): MissVsRefSplit {
  const empty: MissVsRefSplit = { shared: 0, refWrong: 0, refCorrect: 0 };
  const toolRows = preds[tool];
  if (!toolRows) return empty;
  const same = !ref || ref === tool;
  const refRows = same ? toolRows : preds[ref];
  if (!refRows) return empty;
  const n = Math.min(gold.length, toolRows.length, refRows.length);
  const out: MissVsRefSplit = { shared: 0, refWrong: 0, refCorrect: 0 };
  for (let i = 0; i < n; i++) {
    const kind = missKindVsRef(gold[i]!, toolRows[i]!, refRows[i]!, loc);
    if (kind === "shared") out.shared += 1;
    else if (kind === "ref_wrong") out.refWrong += 1;
    else if (kind === "ref_correct") out.refCorrect += 1;
  }
  return out;
}

export function spanLen(s: Span): number {
  if (spanEmpty(s)) return 0;
  return s.stop - s.start + 1;
}

export function asPair(s: Span): [number, number] | null {
  return spanEmpty(s) ? null : [s.start, s.stop];
}

export function goldDNt(g: CallRow): string {
  if (spanEmpty(g.d)) return "";
  const a = Math.max(0, g.d.start - 1);
  return g.sequence.slice(a, g.d.stop);
}

function spanDelta(kind: Kind, pred: Span, gold: Span): number | null {
  if (spanEmpty(pred) || spanEmpty(gold)) return null;
  return kind === "start" ? pred.start - gold.start : pred.stop - gold.stop;
}

function compactOffsets(deltas: number[], missing: number): OffsetHist {
  const acc = new Map<number, number>();
  let zeros = 0;
  for (const d of deltas) {
    if (d === 0) zeros += 1;
    else acc.set(d, (acc.get(d) ?? 0) + 1);
  }
  const bins: [number, number][] = [...acc.entries()].sort((a, b) => a[0] - b[0]);
  return { n: deltas.length + missing, zeros, missing, bins };
}

function missRecord(g: CallRow, loc: Locus): MissRead {
  const sp = locusSpan(g, loc);
  return {
    sequence_id: g.id,
    sequence: g.sequence,
    length: spanLen(sp),
    span: asPair(sp),
    v_call: g.v_call,
    d_call: g.d_call,
    j_call: g.j_call,
    d_nt: goldDNt(g),
  };
}

export function missReads(gold: CallRow[], pred: CallRow[], loc: Locus): MissRead[] {
  const n = Math.min(gold.length, pred.length);
  const out: MissRead[] = [];
  for (let i = 0; i < n; i++) {
    const g = gold[i]!;
    const p = pred[i]!;
    if (callEmpty(locusCall(g, loc))) continue;
    if (!callEmpty(locusCall(p, loc))) continue;
    out.push(missRecord(g, loc));
  }
  return out;
}

export function extraPack(gold: CallRow[], pred: CallRow[], loc: Locus): { extra: number; n: number; rate: number } {
  let empty = 0;
  let extra = 0;
  const n = Math.min(gold.length, pred.length);
  for (let i = 0; i < n; i++) {
    if (!callEmpty(locusCall(gold[i]!, loc))) continue;
    empty += 1;
    if (!callEmpty(locusCall(pred[i]!, loc))) extra += 1;
  }
  return { extra, n: empty, rate: empty ? extra / empty : 0 };
}

export function spanMissPack(gold: CallRow[], pred: CallRow[], loc: Locus): { miss: number; n: number; rate: number } {
  let n = 0;
  let miss = 0;
  const m = Math.min(gold.length, pred.length);
  for (let i = 0; i < m; i++) {
    const gs = locusSpan(gold[i]!, loc);
    if (spanEmpty(gs)) continue;
    n += 1;
    if (spanEmpty(locusSpan(pred[i]!, loc))) miss += 1;
  }
  return { miss, n, rate: n ? miss / n : 0 };
}

export function fewestMissTool(
  gold: CallRow[],
  preds: Record<string, CallRow[]>,
  tools: string[],
  loc: Locus,
): string | null {
  let best: string | null = null;
  let n = Infinity;
  for (const t of tools) {
    const rows = preds[t];
    if (!rows) continue;
    const m = missReads(gold, rows, loc).length;
    if (m < n) {
      n = m;
      best = t;
    }
  }
  return best;
}

export function uniqueMissCount(
  gold: CallRow[],
  preds: Record<string, CallRow[]>,
  tool: string,
  loc: Locus,
  ref: string,
): number {
  const refRows = preds[ref];
  const toolRows = preds[tool];
  if (!refRows || !toolRows) return 0;
  const ids = new Set(missReads(gold, refRows, loc).map((r) => r.sequence_id));
  let n = 0;
  for (const r of missReads(gold, toolRows, loc)) {
    if (!ids.has(r.sequence_id)) n += 1;
  }
  return n;
}

function edgeAbs(kind: Kind, pred: Span, gold: Span): number {
  const d = spanDelta(kind, pred, gold);
  return d === null ? Number.POSITIVE_INFINITY : Math.abs(d);
}

export type SpanCell = {
  tools: string[];
  n_scored: number;
  closer: { tools: string[]; win: number[][]; tie: number[][]; exact: number[] };
  offsets: Record<string, Record<Kind, OffsetHist>>;
  exactBoth: Record<string, number>;
};

function histForEdge(gold: CallRow[], pred: CallRow[], loc: Locus, kind: Kind): OffsetHist {
  const deltas: number[] = [];
  let missing = 0;
  const n = Math.min(gold.length, pred.length);
  for (let i = 0; i < n; i++) {
    const gs = locusSpan(gold[i]!, loc);
    if (spanEmpty(gs)) continue;
    const d = spanDelta(kind, locusSpan(pred[i]!, loc), gs);
    if (d === null) missing += 1;
    else deltas.push(d);
  }
  return compactOffsets(deltas, missing);
}

export function buildSpanCell(
  gold: CallRow[],
  preds: Record<string, CallRow[]>,
  tools: string[],
  loc: Locus,
  kind: Kind,
): SpanCell {
  const present = tools.filter((t) => preds[t]);
  const nt = present.length;
  const win = Array.from({ length: nt }, () => Array<number>(nt).fill(0));
  const tie = Array.from({ length: nt }, () => Array<number>(nt).fill(0));
  const exact = Array<number>(nt).fill(0);
  const exactBoth: Record<string, number> = {};
  for (const t of present) exactBoth[t] = 0;
  let nScored = 0;
  for (let i = 0; i < gold.length; i++) {
    const gs = locusSpan(gold[i]!, loc);
    if (spanEmpty(gs)) continue;
    nScored += 1;
    const err: number[] = [];
    for (let t = 0; t < nt; t++) {
      const rec = preds[present[t]!]?.[i];
      const sp = rec ? locusSpan(rec, loc) : { start: 0, stop: -1 };
      const e = rec ? edgeAbs(kind, sp, gs) : Number.POSITIVE_INFINITY;
      err.push(e);
      if (e === 0) exact[t] = (exact[t] ?? 0) + 1;
      const startOk = rec ? edgeAbs("start", sp, gs) === 0 : false;
      const stopOk = rec ? edgeAbs("stop", sp, gs) === 0 : false;
      if (startOk && stopOk) exactBoth[present[t]!] = (exactBoth[present[t]!] ?? 0) + 1;
    }
    for (let a = 0; a < nt; a++) {
      for (let b = 0; b < nt; b++) {
        if (a === b) continue;
        const ea = err[a] ?? Infinity;
        const eb = err[b] ?? Infinity;
        if (ea < eb) win[a]![b] = (win[a]![b] ?? 0) + 1;
        else if (ea === eb && Number.isFinite(ea)) tie[a]![b] = (tie[a]![b] ?? 0) + 1;
      }
    }
  }
  const offsets: Record<string, Record<Kind, OffsetHist>> = {};
  for (const t of present) {
    const rows = preds[t]!;
    offsets[t] = {
      start: histForEdge(gold, rows, loc, "start"),
      stop: histForEdge(gold, rows, loc, "stop"),
    };
  }
  const denom = nScored || 1;
  return {
    tools: present,
    n_scored: nScored,
    closer: {
      tools: present,
      win: win.map((row, a) => row.map((v, b) => (a === b ? 0 : v / denom))),
      tie: tie.map((row, a) => row.map((v, b) => (a === b ? 0 : v / denom))),
      exact: exact.map((e) => (nScored ? e / nScored : 0)),
    },
    offsets,
    exactBoth,
  };
}

export type Contrast = {
  winner: string;
  loser: string;
  n: number;
  n_exact: number;
  n_closer_wrong: number;
  offsets: Record<string, Record<Kind, OffsetHist>>;
  peak: string;
  peak_n: number;
  peak_tool: string;
  peak_bin: number | "miss" | null;
  loser_reads: OffsetRead[];
};

function deltaToken(kind: Kind, pred: Span, gold: Span): number | "miss" {
  const d = spanDelta(kind, pred, gold);
  return d === null ? "miss" : d;
}

export function buildContrast(
  gold: CallRow[],
  preds: Record<string, CallRow[]>,
  winner: string,
  loser: string,
  loc: Locus,
  kind: Kind,
): Contrast {
  const wRows = preds[winner] ?? [];
  const lRows = preds[loser] ?? [];
  const loserReads: OffsetRead[] = [];
  const wDeltas: number[] = [];
  const lDeltas: number[] = [];
  let wMiss = 0;
  let lMiss = 0;
  let n = 0;
  let nExact = 0;
  let nCloserWrong = 0;
  for (let i = 0; i < gold.length; i++) {
    const g = gold[i]!;
    const gs = locusSpan(g, loc);
    if (spanEmpty(gs)) continue;
    const w = wRows[i];
    const l = lRows[i];
    if (!w || !l) continue;
    const ew = edgeAbs(kind, locusSpan(w, loc), gs);
    const el = edgeAbs(kind, locusSpan(l, loc), gs);
    if (!(ew < el)) continue;
    n += 1;
    if (ew === 0) nExact += 1;
    else nCloserWrong += 1;
    const dw = deltaToken(kind, locusSpan(w, loc), gs);
    const dl = deltaToken(kind, locusSpan(l, loc), gs);
    if (dw === "miss") wMiss += 1;
    else wDeltas.push(dw);
    if (dl === "miss") lMiss += 1;
    else lDeltas.push(dl);
    loserReads.push({
      ...missRecord(g, loc),
      delta: dl,
      winner_delta: dw,
      gold_span: asPair(gs),
      pred_span: asPair(locusSpan(l, loc)),
      gold_call: locusCall(g, loc),
      index: i,
    });
  }
  const emptyHist = (): OffsetHist => ({ n: 0, zeros: 0, missing: 0, bins: [] });
  const offsets: Record<string, Record<Kind, OffsetHist>> = {
    [winner]: { start: emptyHist(), stop: emptyHist() },
    [loser]: { start: emptyHist(), stop: emptyHist() },
  };
  offsets[winner]![kind] = compactOffsets(wDeltas, wMiss);
  offsets[loser]![kind] = compactOffsets(lDeltas, lMiss);
  const loserHist = offsets[loser]![kind]!;
  let peakBin: number | "miss" | null = null;
  let peakN = 0;
  for (const [x, c] of loserHist.bins) {
    if (c > peakN) {
      peakN = c;
      peakBin = x;
    }
  }
  if (loserHist.missing > peakN) {
    peakN = loserHist.missing;
    peakBin = "miss";
  }
  if (peakBin == null && loserHist.zeros > 0) {
    peakBin = 0;
    peakN = loserHist.zeros;
  }
  return {
    winner,
    loser,
    n,
    n_exact: nExact,
    n_closer_wrong: nCloserWrong,
    offsets,
    peak: peakBin == null ? "" : String(peakBin),
    peak_n: peakN,
    peak_tool: loser,
    peak_bin: peakBin,
    loser_reads: loserReads,
  };
}

export function filterOffsetReads(reads: OffsetRead[], bins: (number | string)[] | null): OffsetRead[] {
  if (!bins || !bins.length) return reads;
  const want = new Set(bins.map(String));
  return reads.filter((r) => want.has(String(r.delta)));
}

export function lookupGermline(idx: Map<string, string>, call: string): { name: string; seq: string } {
  const name = primaryCall(call);
  if (!name) return { name: "", seq: "" };
  return { name, seq: idx.get(name) ?? "" };
}

export function starMsa(
  wasm: WasmApi,
  query: string,
  glName: string,
  glSeq: string,
  trims: { name: string; start: number; stop: number; call: string }[],
): MsaRow[] {
  const aln = wasm.overlapAlign(query, glSeq || query);
  const rows: MsaRow[] = [
    { id: "query", kind: "query", seq: aln.query },
    { id: "germline", label: glName || "germline", kind: "germline", seq: aln.subject },
  ];
  for (const t of trims) {
    rows.push({
      id: t.name,
      kind: "trim",
      seq: wasm.projectSpan(aln.query, t.start, t.stop),
    });
  }
  return rows;
}

export function lengthAxis(bins: [number, number][]): { xs: number[]; occupied: Record<number, number> } {
  let xmin = Infinity;
  let xmax = -Infinity;
  const occupied: Record<number, number> = {};
  for (const [x, c] of bins) {
    occupied[x] = c;
    if (x < xmin) xmin = x;
    if (x > xmax) xmax = x;
  }
  if (!Number.isFinite(xmin)) return { xs: [1], occupied };
  const xs: number[] = [];
  if (xmax - xmin <= 40) {
    if (xmin > 1) xmin = 1;
    for (let x = xmin; x <= xmax; x++) xs.push(x);
  } else {
    Object.keys(occupied).map(Number).sort((a, b) => a - b).forEach((x) => xs.push(x));
  }
  return { xs, occupied };
}

export function offsetAxis(
  offs: Record<string, Record<Kind, OffsetHist>>,
  names: string[],
  which: Kind,
): { xs: (number | "miss")[]; anyMiss: boolean } {
  let xmin = Infinity;
  let xmax = -Infinity;
  const occupied: Record<number, true> = {};
  let anyMiss = false;
  for (const t of names) {
    const h = offs[t]?.[which] ?? { bins: [], missing: 0, n: 0, zeros: 0 };
    if (h.missing) anyMiss = true;
    for (const [x, c] of h.bins) {
      if (!(c > 0)) continue;
      occupied[x] = true;
      if (x < xmin) xmin = x;
      if (x > xmax) xmax = x;
    }
  }
  if (!Number.isFinite(xmin)) return { xs: anyMiss ? ["miss"] : [0], anyMiss };
  const xs: (number | "miss")[] = [];
  const span = xmax - xmin;
  if (span <= 48) {
    if (xmin > 0) xmin = 0;
    if (xmax < 0) xmax = 0;
    for (let x = xmin; x <= xmax; x++) xs.push(x);
  } else {
    Object.keys(occupied).map(Number).sort((a, b) => a - b).forEach((x) => xs.push(x));
    if (!xs.includes(0)) {
      let i = 0;
      while (i < xs.length && Number(xs[i]) < 0) i++;
      xs.splice(i, 0, 0);
    }
  }
  if (anyMiss) xs.push("miss");
  return { xs, anyMiss };
}

export function fastaHeader(id: string): string {
  return String(id ?? "read").replace(/\s+/g, "_");
}

export function missReadsFasta(
  reads: MissRead[],
  tool: string,
  loc: Locus,
  extra: { vs?: string; unique?: boolean } = {},
): string {
  return reads.map((r) => {
    const span = r.span ? `${r.span[0]}-${r.span[1]}` : "none";
    const dNt = r.d_nt || "";
    const name = fastaHeader(r.sequence_id) + (dNt ? `|d=${dNt}` : "");
    return `>${name} tool=${tool} missed=${loc.toUpperCase()}` +
      (extra.vs ? ` vs=${extra.vs}` : "") +
      (extra.unique ? " unique=1" : "") +
      ` sim_len=${r.length} sim_d_nt=${dNt || "."}` +
      ` sim_v=${r.v_call || "."} sim_d=${r.d_call || "."} sim_j=${r.j_call || "."}` +
      ` sim_span=${span}\n${r.sequence || ""}\n`;
  }).join("");
}

export function offsetDeltaToken(d: number | string | null | undefined): string {
  if (d == null || d === "" || d === "miss") return "miss";
  const n = Number(d);
  if (!Number.isFinite(n)) return String(d);
  if (n === 0) return "0";
  return (n > 0 ? "+" : "") + n;
}

export function offsetReadsFasta(
  reads: OffsetRead[],
  tool: string,
  vs: string,
  locus: Locus,
  kind: Kind,
): string {
  return reads.map((r) => {
    const simSpan = r.gold_span ? `${r.gold_span[0]}-${r.gold_span[1]}` : "none";
    const predSpan = r.pred_span ? `${r.pred_span[0]}-${r.pred_span[1]}` : "none";
    const dNt = r.d_nt || "";
    const name = fastaHeader(r.sequence_id) + (dNt ? `|d=${dNt}` : "");
    return `>${name} tool=${tool} vs=${vs} locus=${String(locus).toUpperCase()} kind=${kind}` +
      ` delta=${offsetDeltaToken(r.delta)} winner_delta=${offsetDeltaToken(r.winner_delta)}` +
      ` sim_len=${r.length != null ? r.length : "."} sim_d_nt=${dNt || "."}` +
      ` sim_v=${r.v_call || "."} sim_d=${r.d_call || "."} sim_j=${r.j_call || "."}` +
      ` sim_span=${simSpan} pred_span=${predSpan}\n${r.sequence || ""}\n`;
  }).join("");
}

export function unionOffsetBins(
  xs: (number | string)[],
  prev: (number | string)[] | null,
  bin: number | string,
): (number | string)[] {
  if (!xs.length) return [bin];
  const giNew = xs.findIndex((x) => String(x) === String(bin));
  if (!prev?.length || giNew < 0) return [bin];
  let i0 = Infinity;
  let i1 = -Infinity;
  for (const b of prev) {
    const i = xs.findIndex((x) => String(x) === String(b));
    if (i < 0) continue;
    if (i < i0) i0 = i;
    if (i > i1) i1 = i;
  }
  if (!Number.isFinite(i0)) return [bin];
  i0 = Math.min(i0, giNew);
  i1 = Math.max(i1, giNew);
  return xs.slice(i0, i1 + 1);
}

export { spanDelta, compactOffsets };
