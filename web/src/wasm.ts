export type WasmApi = {
  alleleScore: (pred: string, gold: string) => number;
  spanStart: (ps: number, pe: number, gs: number, ge: number) => number;
  spanStop: (ps: number, pe: number, gs: number, ge: number) => number;
  spanExact: (ps: number, pe: number, gs: number, ge: number) => number;
  spanIou: (ps: number, pe: number, gs: number, ge: number) => number;
  overlapAlign: (a: string, b: string) => { query: string; subject: string; match: string };
  projectSpan: (queryAln: string, start: number, stop: number) => string;
};

type Exports = {
  memory: WebAssembly.Memory;
  igb_alloc: (n: number) => number;
  igb_free: (ptr: number, n: number) => void;
  igb_out_ptr: () => number;
  igb_out_len: () => number;
  igb_allele_score: (pp: number, pl: number, gp: number, gl: number) => number;
  igb_span_start: (ps: number, pe: number, gs: number, ge: number) => number;
  igb_span_stop: (ps: number, pe: number, gs: number, ge: number) => number;
  igb_span_exact: (ps: number, pe: number, gs: number, ge: number) => number;
  igb_span_iou: (ps: number, pe: number, gs: number, ge: number) => number;
  igb_overlap_align: (ap: number, al: number, bp: number, bl: number) => number;
  igb_project_span: (qp: number, ql: number, start: number, stop: number) => number;
};

const enc = new TextEncoder();
const dec = new TextDecoder();

let api: WasmApi | null = null;
let loading: Promise<WasmApi> | null = null;

export function loadWasm(url = "./igbench.wasm"): Promise<WasmApi> {
  if (api) return Promise.resolve(api);
  if (loading) return loading;
  loading = (async () => {
    const res = await fetch(url);
    if (!res.ok) throw new Error(`wasm fetch failed: ${res.status}`);
    const buf = await res.arrayBuffer();
    const { instance } = await WebAssembly.instantiate(buf, {});
    const ex = instance.exports as unknown as Exports;
    api = wrap(ex);
    return api;
  })();
  return loading;
}

function wrap(ex: Exports): WasmApi {
  const write = (s: string): { ptr: number; cap: number; len: number } => {
    const bytes = enc.encode(s);
    const cap = Math.max(bytes.length, 1);
    const ptr = ex.igb_alloc(cap);
    const mem = new Uint8Array(ex.memory.buffer);
    mem.set(bytes, ptr);
    return { ptr, cap, len: bytes.length };
  };
  const free = (p: { ptr: number; cap: number }) => {
    ex.igb_free(p.ptr, p.cap);
  };
  const readParts = (n: number): string[] => {
    const mem = new Uint8Array(ex.memory.buffer);
    let off = ex.igb_out_ptr();
    const parts: string[] = [];
    for (let i = 0; i < n; i++) {
      const len = mem[off]! | (mem[off + 1]! << 8) | (mem[off + 2]! << 16) | (mem[off + 3]! << 24);
      off += 4;
      parts.push(dec.decode(mem.subarray(off, off + len)));
      off += len;
    }
    return parts;
  };

  return {
    alleleScore: (pred, gold) => {
      const p = write(pred);
      const g = write(gold);
      const v = ex.igb_allele_score(p.ptr, p.len, g.ptr, g.len);
      free(p);
      free(g);
      return v;
    },
    spanStart: (ps, pe, gs, ge) => ex.igb_span_start(ps, pe, gs, ge),
    spanStop: (ps, pe, gs, ge) => ex.igb_span_stop(ps, pe, gs, ge),
    spanExact: (ps, pe, gs, ge) => ex.igb_span_exact(ps, pe, gs, ge),
    spanIou: (ps, pe, gs, ge) => ex.igb_span_iou(ps, pe, gs, ge),
    overlapAlign: (a, b) => {
      const pa = write(a);
      const pb = write(b);
      ex.igb_overlap_align(pa.ptr, pa.len, pb.ptr, pb.len);
      free(pa);
      free(pb);
      const [query, subject, match] = readParts(3);
      return { query: query ?? "", subject: subject ?? "", match: match ?? "" };
    },
    projectSpan: (queryAln, start, stop) => {
      const p = write(queryAln);
      ex.igb_project_span(p.ptr, p.len, start, stop);
      free(p);
      return readParts(1)[0] ?? "";
    },
  };
}
