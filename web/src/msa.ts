export type MsaKind = "query" | "germline" | "trim";

export type MsaRow = {
  id: string;
  label?: string;
  kind: MsaKind;
  seq: string;
};

function baseClass(qc: string, gc: string): string {
  if (!qc) qc = " ";
  if (!gc) gc = " ";
  if (qc === gc && qc !== "-" && qc !== " ") return "b-match";
  if (qc === "-" && gc !== "-") return "b-del";
  if (gc === "-" && qc !== "-") return "b-ins";
  if (qc === " " || gc === " ") return "gutter";
  return "b-mis";
}

function msaClass(ch: string, qch: string, gch: string, kind: MsaKind): string {
  if (kind === "trim" && ch === "-" && qch && qch !== "-") return "b-trim";
  if (kind === "germline") return baseClass(qch || "-", gch || "-");
  return baseClass(ch || "-", gch || "-");
}

function padLabel(s: string, w: number): string {
  if (s.length >= w) return s;
  return s + " ".repeat(w - s.length);
}

function appendMsaSeq(
  parent: HTMLElement,
  seq: string,
  q: string,
  g: string,
  kind: MsaKind,
  col0: number,
): void {
  for (let i = 0; i < seq.length; i++) {
    const s = document.createElement("span");
    s.className = msaClass(seq[i] || "-", q[i] || "-", g[i] || "-", kind);
    s.textContent = seq[i] || "-";
    s.setAttribute("data-col", String(col0 + i));
    parent.appendChild(s);
  }
}

export function fillMsa(pre: HTMLElement, rows: MsaRow[]): void {
  const width = 80;
  let n = 0;
  let querySeq = "";
  let glSeq = "";
  for (const r of rows) {
    n = Math.max(n, r.seq.length);
    if (r.kind === "query") querySeq = r.seq;
    if (r.kind === "germline") glSeq = r.seq;
  }
  const labW = Math.max(8, ...rows.map((r) => (r.label || r.id).length));
  for (let i = 0; i < n; i += width) {
    const ruler = document.createElement("span");
    ruler.className = "gutter";
    ruler.textContent = `${padLabel("", labW)} ${String(i + 1).padStart(4, " ")}`;
    pre.appendChild(ruler);
    pre.appendChild(document.createTextNode("\n"));
    for (const r of rows) {
      const gut = document.createElement("span");
      gut.className = "gutter";
      gut.textContent = `${padLabel(r.label || r.id, labW)} `;
      pre.appendChild(gut);
      appendMsaSeq(pre, r.seq.slice(i, i + width), querySeq.slice(i, i + width), glSeq.slice(i, i + width), r.kind, i);
      pre.appendChild(document.createTextNode("\n"));
    }
    if (i + width < n) pre.appendChild(document.createTextNode("\n"));
  }
}

export function bindMsaHighlight(pre: HTMLElement, status: HTMLElement, rows: MsaRow[]): void {
  const colLabel = (col: number) => {
    const bits = [`col ${col + 1}`];
    for (const r of rows) {
      const ch = r.seq[col];
      if (ch == null) continue;
      bits.push(`${r.label || r.id} ${ch}`);
    }
    return bits.join(" · ");
  };
  const mark = (cls: string, col: string | null) => {
    pre.querySelectorAll(`[data-col].${cls}`).forEach((el) => el.classList.remove(cls));
    if (col == null) return;
    pre.querySelectorAll(`[data-col="${col}"]`).forEach((el) => el.classList.add(cls));
  };
  pre.addEventListener("mousemove", (e) => {
    const hit = (e.target as Element | null)?.closest("[data-col]");
    if (!hit || !pre.contains(hit)) {
      mark("msa-hover", null);
      return;
    }
    mark("msa-hover", hit.getAttribute("data-col"));
  });
  pre.addEventListener("mouseleave", () => mark("msa-hover", null));
  pre.addEventListener("click", (e) => {
    const hit = (e.target as Element | null)?.closest("[data-col]");
    if (!hit || !pre.contains(hit)) return;
    const col = hit.getAttribute("data-col");
    const prev = pre.getAttribute("data-hl");
    if (prev === col) {
      pre.removeAttribute("data-hl");
      mark("msa-hl", null);
      status.textContent = "click a column to highlight";
      return;
    }
    if (col == null) return;
    pre.setAttribute("data-hl", col);
    mark("msa-hl", col);
    status.textContent = colLabel(parseInt(col, 10));
  });
}
