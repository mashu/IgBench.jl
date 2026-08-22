import { colorOf, groupedBars, hBars } from "./charts";
import type { MetricRow, RunReport, TimingRow } from "./types";

const LOCI = ["v", "d", "j"] as const;

function panelLabel(report: RunReport, id: string): string {
  return report.panels[id]?.label ?? id;
}

function fmtPct(x: number): string {
  return Number.isFinite(x) ? `${(x * 100).toFixed(1)}%` : "—";
}

function unique<T>(xs: T[]): T[] {
  return [...new Set(xs)];
}

function alleleGold(report: RunReport, panel: string): MetricRow[] {
  return report.metrics.filter((r) => r.metric === "allele" && r.ref === ":gold" && r.panel === panel);
}

export function renderViewer(host: HTMLElement, report: RunReport): void {
  const panels = Object.keys(report.panels).length
    ? Object.keys(report.panels)
    : unique(report.metrics.map((r) => r.panel));
  let panel = panels[0] ?? "";
  const tools = report.tools.length ? report.tools : unique(report.metrics.map((r) => r.pred));

  host.replaceChildren();
  const shell = document.createElement("div");
  shell.className = "viewer";
  host.appendChild(shell);

  const top = document.createElement("header");
  top.className = "viewer-top";
  top.innerHTML = `
    <div>
      <p class="kicker">IgBench run</p>
      <h1>${escapeHtml(report.suite)}</h1>
      <p class="meta">${metaLine(report)}</p>
    </div>
    <div class="viewer-actions"></div>
  `;
  shell.appendChild(top);
  const actions = top.querySelector(".viewer-actions");
  if (actions && panels.length) {
    const lab = document.createElement("label");
    lab.className = "pick";
    lab.textContent = "panel";
    const sel = document.createElement("select");
    for (const p of panels) {
      const opt = document.createElement("option");
      opt.value = p;
      opt.textContent = panelLabel(report, p);
      opt.title = p;
      sel.appendChild(opt);
    }
    sel.value = panel;
    sel.addEventListener("change", () => {
      panel = sel.value;
      paint();
    });
    lab.appendChild(sel);
    actions.appendChild(lab);
  }

  const main = document.createElement("div");
  main.className = "viewer-main";
  shell.appendChild(main);

  function paint(): void {
    const rows = alleleGold(report, panel);
    const n = rows[0]?.n;
    const species = rows[0]?.species ?? report.panels[panel]?.species;
    main.replaceChildren();

    const kpis = document.createElement("section");
    kpis.className = "kpis";
    const bestV = rows.reduce<MetricRow | undefined>((a, r) => (a && a.v >= r.v ? a : r), undefined);
    const trow = report.timing.find((t) => t.panel === panel);
    addKpi(kpis, bestV ? fmtPct(bestV.v) : "—", bestV ? `${bestV.pred} · V allele` : "V allele");
    addKpi(kpis, n != null ? String(n) : "—", species ? `${species} reads` : "reads");
    addKpi(kpis, trow?.seq_per_s != null ? trow.seq_per_s.toFixed(0) : "—", "seq / s (first timed tool)");
    addKpi(kpis, String(tools.length), "tools");
    main.appendChild(kpis);

    if (rows.length) {
      const sec = document.createElement("section");
      sec.className = "hero";
      sec.innerHTML = `<h2>Allele accuracy vs gold</h2>
        <p class="blurb">Mean 1/n allele score × 100${n != null ? ` · n = ${n}` : ""}. Empty vs empty is correct; a call vs gold no-call is wrong.</p>
        <div class="chart"></div>
        <div class="legend"></div>`;
      const groups = LOCI.map((loc) => ({
        group: loc.toUpperCase(),
        series: rows.map((r) => ({
          name: r.pred,
          value: r[loc],
          color: colorOf(r.pred, tools),
        })),
      }));
      sec.querySelector(".chart")?.appendChild(groupedBars(groups));
      fillLegend(sec.querySelector(".legend"), tools.map((t) => ({ name: t, color: colorOf(t, tools) })));
      main.appendChild(sec);
    }

    const timed = report.timing.filter((t) => t.panel === panel && t.wall_s != null && Number.isFinite(t.wall_s));
    if (timed.length) {
      const sec = document.createElement("section");
      sec.className = "hero";
      sec.innerHTML = `<h2>Wall-clock runtime</h2>
        <p class="blurb">Scored annotate pass on this panel.</p>
        <div class="chart"></div>`;
      sec.querySelector(".chart")?.appendChild(
        hBars(timed.map((t) => ({
          name: t.tool,
          value: t.wall_s as number,
          color: colorOf(t.tool, tools),
          unit: "s",
        }))),
      );
      main.appendChild(sec);
    }

    main.appendChild(metricsTable(report, panel));
    main.appendChild(timingTable(report.timing.filter((t) => t.panel === panel)));

    const note = document.createElement("p");
    note.className = "foot-note";
    note.textContent =
      "This payload is compact: scores and histograms only. Per-read AIRR stays beside the run; alignments are computed on demand, not stored.";
    main.appendChild(note);
  }

  paint();
}

function addKpi(host: HTMLElement, value: string, lab: string): void {
  const el = document.createElement("div");
  el.className = "kpi";
  el.innerHTML = `<div class="val">${escapeHtml(value)}</div><div class="lab">${escapeHtml(lab)}</div>`;
  host.appendChild(el);
}

function fillLegend(el: Element | null, items: { name: string; color: string }[]): void {
  if (!el) return;
  el.replaceChildren();
  for (const it of items) {
    const s = document.createElement("span");
    s.innerHTML = `<i style="background:${it.color}"></i>${escapeHtml(it.name)}`;
    el.appendChild(s);
  }
}

function metricsTable(report: RunReport, panel: string): HTMLElement {
  const sec = document.createElement("section");
  sec.className = "plain";
  sec.innerHTML = `<h2>Metrics</h2><div class="scroll"></div>`;
  const rows = report.metrics.filter((r) => r.panel === panel);
  const table = document.createElement("table");
  table.innerHTML = `<thead><tr><th>pred</th><th>ref</th><th>metric</th><th>V</th><th>D</th><th>J</th><th>n</th></tr></thead>`;
  const body = document.createElement("tbody");
  for (const r of rows) {
    const tr = document.createElement("tr");
    tr.innerHTML = `<td>${escapeHtml(r.pred)}</td><td>${escapeHtml(r.ref)}</td><td>${escapeHtml(r.metric)}</td>
      <td class="num">${fmtPct(r.v)}</td><td class="num">${fmtPct(r.d)}</td><td class="num">${fmtPct(r.j)}</td>
      <td class="num">${r.n}</td>`;
    body.appendChild(tr);
  }
  table.appendChild(body);
  sec.querySelector(".scroll")?.appendChild(table);
  return sec;
}

function timingTable(rows: TimingRow[]): HTMLElement {
  const sec = document.createElement("section");
  sec.className = "plain";
  sec.innerHTML = `<h2>Timing</h2><div class="scroll"></div>`;
  const table = document.createElement("table");
  table.innerHTML = `<thead><tr><th>tool</th><th>wall_s</th><th>n</th><th>seq/s</th></tr></thead>`;
  const body = document.createElement("tbody");
  for (const t of rows) {
    const tr = document.createElement("tr");
    const wall = t.wall_s != null && Number.isFinite(t.wall_s) ? t.wall_s.toFixed(3) : "—";
    const sps = t.seq_per_s != null && Number.isFinite(t.seq_per_s) ? t.seq_per_s.toFixed(1) : "—";
    tr.innerHTML = `<td>${escapeHtml(t.tool)}</td><td class="num">${wall}</td>
      <td class="num">${t.n_sequences}</td><td class="num">${sps}</td>`;
    body.appendChild(tr);
  }
  table.appendChild(body);
  sec.querySelector(".scroll")?.appendChild(table);
  return sec;
}

function metaLine(r: RunReport): string {
  const bits = [`schema ${r.schema_version}`, r.mode];
  if (r.step != null) bits.push(`step ${r.step}`);
  bits.push(r.tools.join(" · "));
  return bits.join("  ·  ");
}

function escapeHtml(s: string): string {
  return s.replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c] ?? c));
}
