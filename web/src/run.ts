import { alignByGold, parseAirrBytes, type CallRow } from "./airr";
import { parseFasta } from "./fasta";
import type { RunReport } from "./types";

export type RunAccess = {
  has: (rel: string) => boolean;
  readBytes: (rel: string) => Promise<Uint8Array>;
  readText: (rel: string) => Promise<string>;
};

export function storeToken(id: string): string {
  return id.replace(/[^\w.-]/g, "_");
}

export function predRel(panel: string, tool: string): string {
  return `predictions/${storeToken(panel)}__${storeToken(tool)}.airr.tsv.gz`;
}

export function fromFileList(files: File[]): { access: RunAccess; reportFile: File } | null {
  const map = new Map<string, File>();
  let report: File | null = null;
  let root = "";
  for (const f of files) {
    const rel = (f.webkitRelativePath || f.name).replace(/\\/g, "/");
    if (rel.endsWith("/report.json") || rel === "report.json") {
      report = f;
      root = rel === "report.json" ? "" : rel.slice(0, rel.length - "report.json".length);
    }
    map.set(rel, f);
  }
  if (!report) return null;
  const prefix = root;
  const access: RunAccess = {
    has: (rel) => map.has(prefix + rel) || map.has(rel),
    readBytes: async (rel) => {
      const f = map.get(prefix + rel) ?? map.get(rel);
      if (!f) throw new Error(`missing ${rel}`);
      return new Uint8Array(await f.arrayBuffer());
    },
    readText: async (rel) => {
      const f = map.get(prefix + rel) ?? map.get(rel);
      if (!f) throw new Error(`missing ${rel}`);
      return f.text();
    },
  };
  return { access, reportFile: report };
}

export function fromBaseUrl(base: string): RunAccess {
  const root = base.endsWith("/") ? base : base + "/";
  return {
    has: (rel) => rel.length > 0,
    readBytes: async (rel) => {
      const res = await fetch(root + rel);
      if (!res.ok) throw new Error(`fetch ${rel}: ${res.status}`);
      return new Uint8Array(await res.arrayBuffer());
    },
    readText: async (rel) => {
      const res = await fetch(root + rel);
      if (!res.ok) throw new Error(`fetch ${rel}: ${res.status}`);
      return res.text();
    },
  };
}

export type PanelReads = {
  gold: CallRow[];
  preds: Record<string, CallRow[]>;
  germline: Map<string, string>;
};

export async function loadPanelReads(
  access: RunAccess,
  report: RunReport,
  panel: string,
): Promise<PanelReads | null> {
  const meta = report.panels[panel] ?? {};
  const airrRel = meta.sim_airr ?? `simulations/${storeToken(panel)}.airr.tsv.gz`;
  const glRel = meta.germline_fasta ?? `germline/${storeToken(panel)}.fasta`;
  if (!access.has(airrRel)) return null;
  let goldBytes: Uint8Array;
  try {
    goldBytes = await access.readBytes(airrRel);
  } catch {
    return null;
  }
  const gold = await parseAirrBytes(goldBytes);
  if (!gold.length) return null;
  const preds: Record<string, CallRow[]> = {};
  for (const tool of report.tools) {
    const rel = predRel(panel, tool);
    try {
      const bytes = await access.readBytes(rel);
      const rows = await parseAirrBytes(bytes);
      preds[tool] = alignByGold(gold, rows);
    } catch {
      continue;
    }
  }
  let germline = new Map<string, string>();
  try {
    germline = parseFasta(await access.readText(glRel));
  } catch {
    germline = new Map();
  }
  return { gold, preds, germline };
}
