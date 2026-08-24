export type Span = { start: number; stop: number };

export type CallRow = {
  id: string;
  sequence: string;
  v_call: string;
  d_call: string;
  j_call: string;
  v: Span;
  d: Span;
  j: Span;
};

export const EMPTY: Span = { start: 0, stop: -1 };

export function spanEmpty(s: Span): boolean {
  return s.stop < s.start;
}

function parseSpan(start: string | undefined, stop: string | undefined): Span {
  if (!start || !stop || start === "NA" || stop === "NA") return EMPTY;
  const s = Number(start);
  const e = Number(stop);
  if (!Number.isFinite(s) || !Number.isFinite(e) || e < s) return EMPTY;
  return { start: s, stop: e };
}

export function parseAirr(text: string): CallRow[] {
  const lines = text.split(/\r?\n/);
  const header = lines[0];
  if (!header) return [];
  const cols = header.split("\t");
  const idx = (name: string) => cols.indexOf(name);
  const idI = idx("sequence_id");
  const seqI = idx("sequence");
  if (idI < 0 || seqI < 0) throw new Error("AIRR missing sequence_id/sequence");
  const vc = idx("v_call");
  const dc = idx("d_call");
  const jc = idx("j_call");
  const vs = idx("v_sequence_start");
  const ve = idx("v_sequence_end");
  const ds = idx("d_sequence_start");
  const de = idx("d_sequence_end");
  const js = idx("j_sequence_start");
  const je = idx("j_sequence_end");
  const at = (cells: string[], i: number) => (i < 0 ? "" : (cells[i] ?? ""));
  const rows: CallRow[] = [];
  for (let li = 1; li < lines.length; li++) {
    const line = lines[li];
    if (!line) continue;
    const cells = line.split("\t");
    const seq = at(cells, seqI);
    if (!seq) continue;
    let dCall = at(cells, dc);
    if (dCall === "NA") dCall = "";
    rows.push({
      id: at(cells, idI),
      sequence: seq,
      v_call: at(cells, vc),
      d_call: dCall,
      j_call: at(cells, jc),
      v: parseSpan(cells[vs], cells[ve]),
      d: parseSpan(cells[ds], cells[de]),
      j: parseSpan(cells[js], cells[je]),
    });
  }
  return rows;
}

export async function gunzipText(bytes: Uint8Array): Promise<string> {
  const ds = new DecompressionStream("gzip");
  const stream = new Blob([bytes.slice()]).stream().pipeThrough(ds);
  return await new Response(stream).text();
}

export function isGzip(bytes: Uint8Array): boolean {
  return bytes.length >= 2 && bytes[0] === 0x1f && bytes[1] === 0x8b;
}

export async function parseAirrBytes(bytes: Uint8Array, gzip = isGzip(bytes)): Promise<CallRow[]> {
  const text = gzip ? await gunzipText(bytes) : new TextDecoder().decode(bytes);
  return parseAirr(text);
}

export function indexById(rows: CallRow[]): Map<string, CallRow> {
  const m = new Map<string, CallRow>();
  for (const r of rows) m.set(r.id, r);
  return m;
}

export function alignByGold(gold: CallRow[], pred: CallRow[]): CallRow[] {
  const idx = indexById(pred);
  return gold.map((g) => idx.get(g.id) ?? { ...g, v_call: "", d_call: "", j_call: "", v: EMPTY, d: EMPTY, j: EMPTY, sequence: g.sequence });
}
