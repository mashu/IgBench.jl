import type { MetricRow, RunReport } from "./types";
import type { RunAccess, PanelReads } from "./run";
import { loadPanelReads } from "./run";
import { loadWasm, type WasmApi } from "./wasm";
import { groupedBars, type BarSeries, type GhostNote } from "./charts";
import {
  LOCI,
  buildContrast,
  buildSpanCell,
  extraPack,
  fewestMissTool,
  filterOffsetReads,
  lengthAxis,
  lookupGermline,
  missReads,
  missReadsFasta,
  offsetAxis,
  offsetReadsFasta,
  spanMissPack,
  starMsa,
  splitMissVsRef,
  missKindVsRef,
  unionOffsetBins,
  locusCall,
  locusSpan,
  spanLen,
  type Contrast,
  type Kind,
  type Locus,
  type MissRead,
  type OffsetHist,
  type OffsetRead,
  type SpanCell,
} from "./analysis";
import { bindMsaHighlight, fillMsa } from "./msa";
import {
  appendTh,
  bindTip,
  colorMap,
  cmp,
  countTick,
  downloadBytes,
  downloadSvg,
  downloadText,
  ensureTip,
  fileTag,
  fillLegend,
  fmtNum,
  fmtScore,
  fmtSec,
  kpiEl,
  mixHex,
  niceMax,
  pct,
  rowsToTsv,
  unique,
} from "./util";

const TEMPLATE = `
  <header>
    <a class="back" href="#/" id="back-home">← open another run</a>
    <div class="kicker">IgBench</div>
    <h1 id="suite">report</h1>
    <div class="meta" id="meta"></div>
    <div class="panel-tools" id="panel-pick" hidden>
      <label class="pick">panel
        <select id="chart-panel"></select>
      </label>
      <button type="button" id="sim-download" disabled>Download sim FASTA</button>
      <button type="button" class="link" id="sim-download-airr" hidden>AIRR</button>
      <button type="button" class="link" id="dl-metrics">Metrics TSV</button>
      <button type="button" class="link" id="dl-timing">Timing TSV</button>
    </div>
  </header>
  <main>
    <p class="load-note" id="load-note" hidden></p>
    <section id="allele-chart" class="hero" hidden>
      <div class="hero-top">
        <div>
          <h2 id="allele-title">Allele accuracy vs sim</h2>
          <p class="blurb" id="allele-blurb"></p>
        </div>
        <div class="panel-tools">
          <button type="button" class="link chart-svg" data-plot="allele-plot" data-stem="allele">Export SVG</button>
        </div>
      </div>
      <div class="chart" id="allele-plot"></div>
      <div class="legend" id="allele-legend"></div>
      <div class="kpis" id="allele-kpis"></div>
    </section>
    <section id="span-score-chart" class="hero" hidden>
      <div class="hero-top">
        <div>
          <h2 id="span-score-title">Position accuracy vs sim</h2>
          <p class="blurb" id="span-score-blurb">Published span metrics: exact (both ends), start, and stop. Empty sim spans are skipped.</p>
        </div>
        <div class="panel-tools">
          <button type="button" class="link chart-svg" data-plot="span-score-plot" data-stem="span-vs-sim">Export SVG</button>
        </div>
      </div>
      <div class="chart" id="span-score-plot"></div>
      <div class="legend" id="span-score-legend"></div>
      <div class="kpis" id="span-score-kpis"></div>
    </section>
    <section id="agree-chart" class="hero" hidden>
      <div class="hero-top">
        <div>
          <h2 id="agree-title">Allele agreement vs IgBLAST</h2>
          <p class="blurb" id="agree-blurb">Same 1/n allele score, with a freshly run IgBLAST as the reference instead of sim. Use this on real libraries.</p>
        </div>
        <div class="panel-tools">
          <button type="button" class="link chart-svg" data-plot="agree-plot" data-stem="allele-vs-igblast">Export SVG</button>
        </div>
      </div>
      <div class="chart" id="agree-plot"></div>
      <div class="legend" id="agree-legend"></div>
      <div class="kpis" id="agree-kpis"></div>
    </section>
    <section id="span-agree-chart" class="hero" hidden>
      <div class="hero-top">
        <div>
          <h2 id="span-agree-title">Position agreement vs IgBLAST</h2>
          <p class="blurb" id="span-agree-blurb">Span exact / start / stop versus IgBLAST on the same reads.</p>
        </div>
        <div class="panel-tools">
          <button type="button" class="link chart-svg" data-plot="span-agree-plot" data-stem="span-vs-igblast">Export SVG</button>
        </div>
      </div>
      <div class="chart" id="span-agree-plot"></div>
      <div class="legend" id="span-agree-legend"></div>
      <div class="kpis" id="span-agree-kpis"></div>
    </section>
    <section id="miss-call-chart" class="hero" hidden>
      <div class="hero-top">
        <div>
          <h2>Missing and extra allele calls vs sim</h2>
          <p class="blurb">Missed: sim has a call, the tool does not. Extra: sim has no call, the tool emits one. The hollow bar is how often sim itself has no call (the extra-call denominator). Darker base: also missed by the fewest-miss tool on that locus (the reference). Mid: this tool misses, the reference called an allele that does not hit sim. Brightest cap (number on the slice): this tool misses, the reference is correct vs sim. Click a missed bar for sim lengths. Length FASTA is unique misses only (or all misses when this tool is the reference). Drag or Shift-click a length range.</p>
        </div>
        <div class="panel-tools">
          <button type="button" class="link chart-svg" data-plot="miss-call-plot" data-stem="miss-call">Export SVG</button>
          <button type="button" class="link chart-svg" data-plot="miss-call-extra-plot" data-stem="extra-call">Export SVG</button>
        </div>
      </div>
      <div class="chart" id="miss-call-plot"></div>
      <div class="legend" id="miss-call-stack-legend"></div>
      <div class="chart" id="miss-call-extra-plot"></div>
      <div id="miss-call-len" hidden>
        <p class="span-head" id="miss-call-len-lab"></p>
        <div class="chart" id="miss-call-len-plot"></div>
        <div class="legend" id="miss-call-len-legend"></div>
        <p class="empty-note" id="miss-call-len-note" hidden></p>
      </div>
      <div class="legend" id="miss-call-legend"></div>
      <div class="kpis" id="miss-call-kpis"></div>
    </section>
    <section id="timing-chart" class="hero" hidden>
      <div class="hero-top">
        <div>
          <h2>Wall-clock runtime</h2>
          <p class="blurb" id="timing-blurb">Wall-clock seconds for the scored annotate pass on this panel.</p>
        </div>
        <div class="panel-tools">
          <button type="button" class="link chart-svg" data-plot="timing-plot" data-stem="timing">Export SVG</button>
        </div>
      </div>
      <div class="kpis" id="timing-kpis"></div>
      <div class="chart" id="timing-plot"></div>
      <div class="legend" id="timing-legend"></div>
    </section>
    <section id="miss-span-chart" class="hero" hidden>
      <div class="hero-top">
        <div>
          <h2>Missed spans vs sim</h2>
          <p class="blurb">Empty predicted interval when sim has that locus. Missing start and missing stop are the same empty span (no <code>sequence_start</code>/<code>end</code>). Percent of sim-present reads.</p>
        </div>
        <div class="panel-tools">
          <button type="button" class="link chart-svg" data-plot="miss-span-plot" data-stem="miss-span">Export SVG</button>
        </div>
      </div>
      <div class="chart" id="miss-span-plot"></div>
      <div class="legend" id="miss-span-legend"></div>
      <div class="kpis" id="miss-span-kpis"></div>
    </section>
    <section id="span-chart" class="hero" hidden>
      <div class="hero-top">
        <div>
          <h2>Span disagreement vs sim</h2>
          <p class="blurb">V/D/J and start/stop switch this whole section. The heatmap is the same scored reads: each off-diagonal cell is how often the row is closer to sim than the column on that edge (exact is closest). Click a hot cell for offset histograms. Alignments are computed in WASM from AIRR + germline — they are not stored in the report. Diagonal is exact vs sim and is not clickable.</p>
        </div>
      </div>
      <div class="span-controls">
        <div>
          <div class="pick">locus</div>
          <div class="toggles" id="span-locus" role="group" aria-label="Locus">
            <button type="button" data-locus="v" aria-pressed="true">V</button>
            <button type="button" data-locus="d" aria-pressed="false">D</button>
            <button type="button" data-locus="j" aria-pressed="false">J</button>
          </div>
        </div>
        <div>
          <div class="pick">edge</div>
          <div class="toggles" id="span-kind" role="group" aria-label="Edge">
            <button type="button" data-kind="start" aria-pressed="true">start</button>
            <button type="button" data-kind="stop" aria-pressed="false">stop</button>
          </div>
        </div>
      </div>
      <div class="scroll exact-summary" id="span-exact-summary"></div>
      <div class="scroll" id="span-heat"></div>
      <p class="span-head" id="span-heat-cap"></p>
      <div id="span-viewer" hidden>
        <p class="span-head" id="span-viewer-title"></p>
        <div class="offset-grid" id="span-offset" hidden>
          <div>
            <div class="span-fasta" id="span-fasta" hidden>
              <button type="button" id="span-fasta-btn">Download FASTA</button>
              <button type="button" class="link" id="span-fasta-all" hidden>all offsets</button>
              <span class="lab" id="span-fasta-lab"></span>
            </div>
            <div class="lab" id="span-offset-lab">Δ vs sim · all scored reads</div>
            <div class="chart" id="span-offset-plot"></div>
            <p class="empty-note" id="span-offset-note" hidden></p>
          </div>
        </div>
        <div class="legend" id="span-offset-legend"></div>
        <div id="span-msa">
          <p class="span-head" id="span-msa-head">Click a heatmap cell to unfold alignments</p>
          <div class="aln-legend" id="aln-legend" hidden>
            <span><i class="b-match">A</i>match vs germline</span>
            <span><i class="b-mis">C</i>mismatch vs germline</span>
            <span><i class="b-ins">A</i>query extra (gap in germline)</span>
            <span><i class="b-del">-</i>gap vs germline</span>
            <span><i class="b-trim">-</i>outside this row's start–stop</span>
          </div>
          <div id="span-pairs"></div>
        </div>
      </div>
    </section>
    <section id="headline" class="plain" hidden>
      <div class="row-head">
        <h2>Allele vs sim</h2>
        <div class="toggles" role="group" aria-label="Locus" id="headline-locus">
          <button type="button" data-locus="v" aria-pressed="true">V</button>
          <button type="button" data-locus="d" aria-pressed="false">D</button>
          <button type="button" data-locus="j" aria-pressed="false">J</button>
        </div>
      </div>
      <div class="scroll" id="headline-table"></div>
    </section>
    <section class="plain">
      <div class="row-head">
        <h2>Metrics</h2>
        <button type="button" class="link" id="dl-metrics-filtered">Download filtered TSV</button>
      </div>
      <div class="filters" id="filters"></div>
      <div class="scroll" id="metrics-table"></div>
    </section>
    <section class="plain">
      <div class="row-head">
        <h2>Timing detail</h2>
        <button type="button" class="link" id="dl-timing-table">Download TSV</button>
      </div>
      <div class="scroll" id="timing-table"></div>
    </section>
  </main>
`;

function $(root: ParentNode, id: string): HTMLElement {
  const el = root.querySelector(`#${id}`);
  if (!(el instanceof HTMLElement)) throw new Error(`missing #${id}`);
  return el;
}

function isSimRef(ref: unknown): boolean {
  return ref === ":gold" || ref === ":sim" || ref === "sim";
}

function asSimMetrics(rows: MetricRow[]): MetricRow[] {
  return rows.map((r) => (isSimRef(r.ref) ? { ...r, ref: "sim" } : r));
}

function panelLabel(report: RunReport, id: string): string {
  return report.panels[id]?.label ?? id;
}

function metaLine(d: RunReport): string {
  const parts: string[] = [];
  if (d.mode) parts.push(`mode ${d.mode}`);
  if (d.step != null) parts.push(`step ${d.step}`);
  for (const [k, v] of Object.entries(d.tags || {})) {
    if (k === "step") continue;
    parts.push(`${k} ${String(v)}`);
  }
  parts.push(`schema ${d.schema_version}`);
  return parts.join(" · ");
}

function binPhrase(bin: number | string | null, kind: Kind): string {
  if (bin === "miss") return `missing ${kind}`;
  if (String(bin) === "0") return `Δ${kind} 0 (exact)`;
  const n = Number(bin);
  if (!Number.isFinite(n)) return `Δ${kind} ${bin}`;
  return `Δ${kind} ${n > 0 ? "+" : ""}${n}`;
}

export function renderViewer(host: HTMLElement, report: RunReport, access?: RunAccess): void {
  ensureTip();
  host.replaceChildren();
  const shell = document.createElement("div");
  shell.innerHTML = TEMPLATE;
  host.appendChild(shell);
  host.querySelector("#back-home")?.addEventListener("click", (ev) => {
    ev.preventDefault();
    location.hash = "#/";
    location.search = "";
  });

  const metrics = asSimMetrics(report.metrics);
  const timing = report.timing;
  const tools = report.tools.length ? report.tools : unique(metrics.map((r) => r.pred));
  const colors = colorMap(tools);
  const headlineRows = metrics.filter((r) => r.metric === "allele" && r.ref === "sim");
  const hasSim = (panel: string) =>
    metrics.some((r) => r.panel === panel && r.ref === "sim");
  const agreementRef = (panel: string): string | null => {
    const rows = metrics.filter((r) => r.panel === panel && r.metric === "allele" && r.ref !== "sim");
    if (!rows.length) return null;
    const prefer = tools.find((t) => t.startsWith("igblast"));
    if (prefer && rows.some((r) => r.ref === prefer)) return prefer;
    return rows[0]?.ref ?? null;
  };
  const panels = (Object.keys(report.panels).length
    ? Object.keys(report.panels)
    : unique(headlineRows.map((r) => r.panel))
  ).slice().sort((a, b) => {
    const ga = hasSim(a) ? 0 : 1;
    const gb = hasSim(b) ? 0 : 1;
    if (ga !== gb) return ga - gb;
    return panelLabel(report, a).localeCompare(panelLabel(report, b));
  });

  let chartPanel = panels.find((p) => hasSim(p)) || panels[0] || "";
  let locus: Locus = "v";
  let spanKind: Kind = "start";
  let reads: PanelReads | null = null;
  let wasm: WasmApi | null = null;
  let missLenTool: string | null = null;
  let missLenLoc: Locus | null = null;
  let missLenLo: number | null = null;
  let missLenHi: number | null = null;
  let spanWinner: string | null = null;
  let spanLoser: string | null = null;
  let spanBinTool: string | null = null;
  let spanBin: number | string | null = null;
  let spanFastaBins: (number | string)[] | null = null;
  let loadGen = 0;

  $(host, "suite").textContent = report.suite || "IgBench report";
  document.title = (report.suite ? `${report.suite} — ` : "") + "IgBench report";
  $(host, "meta").textContent = metaLine(report);

  const filterKeys = ["panel", "metric", "pred", "ref"] as const;
  const filterState: Record<string, string> = {};
  const filtersEl = $(host, "filters");
  for (const key of filterKeys) {
    const label = document.createElement("label");
    label.textContent = key;
    const sel = document.createElement("select");
    const all = document.createElement("option");
    all.value = "";
    all.textContent = "all";
    sel.appendChild(all);
    for (const v of unique(metrics.map((r) => String((r as Record<string, unknown>)[key] ?? "")))) {
      if (!v) continue;
      const opt = document.createElement("option");
      opt.value = v;
      opt.textContent = v;
      sel.appendChild(opt);
    }
    sel.addEventListener("change", () => {
      filterState[key] = sel.value;
      renderMetrics();
    });
    label.appendChild(sel);
    filtersEl.appendChild(label);
    filterState[key] = "";
  }
  const metricSort = { key: "panel", dir: 1 };
  const timingSort = { key: "panel", dir: 1 };

  if (panels.length) {
    $(host, "panel-pick").hidden = false;
    const sel = $(host, "chart-panel") as HTMLSelectElement;
    for (const p of panels) {
      const opt = document.createElement("option");
      opt.value = p;
      opt.textContent = panelLabel(report, p);
      opt.title = p;
      sel.appendChild(opt);
    }
    sel.value = chartPanel;
    sel.addEventListener("change", () => {
      chartPanel = sel.value;
      clearSpanPair();
      missLenTool = missLenLoc = missLenLo = missLenHi = null;
      reads = null;
      void refresh();
    });
  }

  host.querySelectorAll("#span-locus [data-locus], #headline-locus [data-locus]").forEach((btn) => {
    btn.addEventListener("click", () => setLocus((btn.getAttribute("data-locus") || "v") as Locus));
  });
  host.querySelectorAll("#span-kind [data-kind]").forEach((btn) => {
    btn.addEventListener("click", () => {
      spanKind = (btn.getAttribute("data-kind") || "start") as Kind;
      clearSpanPair();
      host.querySelectorAll("#span-kind [data-kind]").forEach((b) => {
        b.setAttribute("aria-pressed", b.getAttribute("data-kind") === spanKind ? "true" : "false");
      });
      renderCloserHeatmap();
      showSpanSamples();
    });
  });
  $(host, "span-fasta-btn").addEventListener("click", () => {
    if (!spanWinner || !spanLoser || !reads) return;
    exportOffsetFasta();
  });
  $(host, "span-fasta-all").addEventListener("click", () => {
    spanFastaBins = null;
    $(host, "span-offset-note").hidden = true;
    showSpanSamples();
  });
  host.querySelectorAll(".chart-svg").forEach((btn) => {
    btn.addEventListener("click", () => {
      const plotId = btn.getAttribute("data-plot");
      const stem = btn.getAttribute("data-stem") || plotId || "chart";
      if (!plotId) return;
      const svg = host.querySelector(`#${plotId} svg`);
      if (!(svg instanceof SVGSVGElement)) return;
      const tag = fileTag(`${report.suite || "igbench"}_${panelLabel(report, chartPanel)}_${stem}`);
      downloadSvg(`${tag}.svg`, svg);
    });
  });
  const metricCols = ["panel", "pred", "ref", "metric", "species", "v", "d", "j", "n", "v_n", "d_n", "j_n"];
  const timingCols = ["panel", "tool", "species", "wall_s", "n_sequences", "seq_per_s"];
  const saveTsv = (rel: string, cols: string[], rows: Record<string, unknown>[]) => {
    const local = () => downloadText(rel, rowsToTsv(cols, rows));
    if (!access) {
      local();
      return;
    }
    void access.readBytes(rel).then((b) => downloadBytes(rel, b), local);
  };
  $(host, "dl-metrics").addEventListener("click", () => {
    saveTsv("metrics.tsv", metricCols, metrics as unknown as Record<string, unknown>[]);
  });
  $(host, "dl-timing").addEventListener("click", () => {
    saveTsv("timing.tsv", timingCols, timing as unknown as Record<string, unknown>[]);
  });
  $(host, "dl-metrics-filtered").addEventListener("click", () => {
    const rows = metrics.filter((r) => filterKeys.every((k) => {
      const f = filterState[k];
      return !f || String((r as Record<string, unknown>)[k]) === f;
    }));
    downloadText("metrics_filtered.tsv", rowsToTsv(metricCols, rows as unknown as Record<string, unknown>[]));
  });
  $(host, "dl-timing-table").addEventListener("click", () => {
    downloadText("timing.tsv", rowsToTsv(timingCols, timing as unknown as Record<string, unknown>[]));
  });

  function clearSpanPair() {
    spanWinner = spanLoser = spanBinTool = spanBin = null;
    spanFastaBins = null;
  }

  function setLocus(v: Locus) {
    locus = v;
    clearSpanPair();
    host.querySelectorAll("[data-locus]").forEach((b) => {
      b.setAttribute("aria-pressed", b.getAttribute("data-locus") === v ? "true" : "false");
    });
    renderHeadline();
    renderCloserHeatmap();
    showSpanSamples();
  }

  function rowsForPanel<T extends { panel: string }>(rows: T[]): T[] {
    return rows.filter((r) => r.panel === chartPanel);
  }

  async function refreshSimDownload() {
    const meta = report.panels[chartPanel] ?? {};
    const btn = $(host, "sim-download") as HTMLButtonElement;
    const airrBtn = $(host, "sim-download-airr") as HTMLButtonElement;
    const fasta = meta.sim_fasta;
    const airrPath = meta.sim_airr;
    btn.disabled = !fasta || !access;
    btn.onclick = () => {
      if (!fasta || !access) return;
      void access.readBytes(fasta).then((b) => downloadBytes(fasta.split("/").pop() || "sim.fasta", b));
    };
    if (airrPath && access) {
      airrBtn.hidden = false;
      airrBtn.onclick = () => {
        void access.readBytes(airrPath).then((b) => downloadBytes(airrPath.split("/").pop() || "sim.airr.tsv.gz", b));
      };
    } else {
      airrBtn.hidden = true;
    }
  }

  function renderAlleleChart() {
    const rows = rowsForPanel(headlineRows);
    const n = rows[0]?.n;
    const species = rows[0]?.species;
    const plab = chartPanel ? panelLabel(report, chartPanel) : "";
    $(host, "allele-title").textContent = "Allele accuracy vs sim" + (species ? ` — ${species}` : "");
    $(host, "allele-blurb").textContent =
      "Mean 1/n allele score × 100" +
      (plab && plab !== chartPanel ? ` on ${plab}` : "") +
      (n != null ? `. n = ${n} reads` : "") +
      " (empty vs empty = correct; a call vs sim no-call = wrong).";
    if (!rows.length) {
      $(host, "allele-chart").hidden = true;
      return;
    }
    $(host, "allele-chart").hidden = false;
    const groups = [
      { key: "v" as const, label: "V allele" },
      { key: "d" as const, label: "D allele" },
      { key: "j" as const, label: "J allele" },
    ];
    const series: BarSeries[] = tools.map((tool) => {
      const row = rows.find((r) => r.pred === tool);
      return {
        name: tool,
        color: colors[tool] ?? "#00CC96",
        values: groups.map((g) => {
          const v = row?.[g.key];
          return typeof v === "number" && Number.isFinite(v) ? v : null;
        }),
      };
    });
    const kpis = $(host, "allele-kpis");
    kpis.replaceChildren();
    for (const s of series) {
      if (s.values[0] == null) continue;
      const row = rows.find((r) => r.pred === s.name);
      const nV = row && (row.v_n != null ? row.v_n : row.n);
      const nLab = nV ? ` · ${Math.round((s.values[0] ?? 0) * nV)} / ${nV}` : "";
      kpis.appendChild(kpiEl(pct(s.values[0] ?? 0), `${s.name} V${nLab}`));
    }
    $(host, "allele-plot").replaceChildren(groupedBars(groups.map((g) => g.label), series, {
      yMax: 1,
      yTitle: "accuracy vs sim",
      xTitle: "locus",
      tickFmt: (v) => `${Math.round(v * 100)}%`,
      barFmt: (v) => `${(v * 100).toFixed(1)}%`,
    }));
    fillLegend($(host, "allele-legend"), series);
  }

  function renderLocusScoreChart(
    sectionId: string,
    plotId: string,
    legendId: string,
    kpisId: string,
    titleId: string,
    blurbId: string,
    title: string,
    blurb: string,
    yTitle: string,
    rows: MetricRow[],
    predTools: string[],
    stemKpi: string,
  ): void {
    const section = $(host, sectionId);
    if (!rows.length || !predTools.length) {
      section.hidden = true;
      return;
    }
    section.hidden = false;
    $(host, titleId).textContent = title;
    $(host, blurbId).textContent = blurb;
    const groups = [
      { key: "v" as const, label: "V" },
      { key: "d" as const, label: "D" },
      { key: "j" as const, label: "J" },
    ];
    const series: BarSeries[] = predTools.map((tool) => {
      const row = rows.find((r) => r.pred === tool);
      return {
        name: tool,
        color: colors[tool] ?? "#00CC96",
        values: groups.map((g) => {
          const v = row?.[g.key];
          return typeof v === "number" && Number.isFinite(v) ? v : null;
        }),
      };
    });
    const kpis = $(host, kpisId);
    kpis.replaceChildren();
    for (const s of series) {
      if (s.values[0] == null) continue;
      kpis.appendChild(kpiEl(pct(s.values[0] ?? 0), `${s.name} ${stemKpi}`));
    }
    $(host, plotId).replaceChildren(groupedBars(groups.map((g) => g.label), series, {
      yMax: 1,
      yTitle,
      xTitle: "locus",
      tickFmt: (v) => `${Math.round(v * 100)}%`,
      barFmt: (v) => `${(v * 100).toFixed(1)}%`,
    }));
    fillLegend($(host, legendId), series);
  }

  function renderSpanScoreChart(ref: string, sectionId: string, plotId: string, legendId: string,
                                kpisId: string, titleId: string, blurbId: string,
                                title: string, blurb: string): void {
    const want = ["span_exact", "span_start", "span_stop"] as const;
    const section = $(host, sectionId);
    const rows = rowsForPanel(metrics).filter((r) => r.ref === ref && (want as readonly string[]).includes(r.metric));
    const predTools = unique(rows.map((r) => r.pred)).filter((t) => t !== ref);
    if (!rows.length || !predTools.length) {
      section.hidden = true;
      return;
    }
    section.hidden = false;
    $(host, titleId).textContent = title;
    $(host, blurbId).textContent = blurb;
    const groups: { metric: (typeof want)[number]; loc: "v" | "d" | "j"; label: string }[] = [];
    for (const loc of ["v", "d", "j"] as const) {
      for (const metric of want) {
        groups.push({ metric, loc, label: `${loc.toUpperCase()} ${metric.replace("span_", "")}` });
      }
    }
    const series: BarSeries[] = predTools.map((tool) => ({
      name: tool,
      color: colors[tool] ?? "#00CC96",
      values: groups.map((g) => {
        const row = rows.find((r) => r.pred === tool && r.metric === g.metric);
        const v = row?.[g.loc];
        return typeof v === "number" && Number.isFinite(v) ? v : null;
      }),
    }));
    const kpis = $(host, kpisId);
    kpis.replaceChildren();
    for (const tool of predTools) {
      const row = rows.find((r) => r.pred === tool && r.metric === "span_exact");
      if (row && typeof row.d === "number" && Number.isFinite(row.d)) {
        kpis.appendChild(kpiEl(pct(row.d), `${tool} D exact`));
      }
    }
    $(host, plotId).replaceChildren(groupedBars(groups.map((g) => g.label), series, {
      yMax: 1,
      yTitle: "accuracy",
      xTitle: "locus · edge",
      tickFmt: (v) => `${Math.round(v * 100)}%`,
      barFmt: (v) => `${(v * 100).toFixed(1)}%`,
    }));
    fillLegend($(host, legendId), series);
  }

  function renderAgreementCharts(): void {
    const ref = agreementRef(chartPanel);
    const plab = chartPanel ? panelLabel(report, chartPanel) : "";
    const panelBit = plab && plab !== chartPanel ? ` on ${plab}` : "";
    if (!ref) {
      $(host, "agree-chart").hidden = true;
      $(host, "span-agree-chart").hidden = true;
    } else {
      const alleleRows = rowsForPanel(metrics).filter((r) => r.metric === "allele" && r.ref === ref);
      const predTools = unique(alleleRows.map((r) => r.pred)).filter((t) => t !== ref);
      renderLocusScoreChart(
        "agree-chart", "agree-plot", "agree-legend", "agree-kpis", "agree-title", "agree-blurb",
        `Allele agreement vs ${ref}` + (alleleRows[0]?.species ? ` — ${alleleRows[0].species}` : ""),
        `Mean 1/n allele score × 100 versus ${ref}${panelBit}. Same metric as vs sim; there is no sim truth on real libraries.`,
        `agreement vs ${ref}`,
        alleleRows, predTools, "V",
      );
      renderSpanScoreChart(
        ref, "span-agree-chart", "span-agree-plot", "span-agree-legend", "span-agree-kpis",
        "span-agree-title", "span-agree-blurb",
        `Position agreement vs ${ref}`,
        `Span exact / start / stop versus ${ref}${panelBit}.`,
      );
    }
    if (!hasSim(chartPanel)) {
      $(host, "span-score-chart").hidden = true;
      return;
    }
    renderSpanScoreChart(
      "sim", "span-score-chart", "span-score-plot", "span-score-legend", "span-score-kpis",
      "span-score-title", "span-score-blurb",
      "Position accuracy vs sim",
      `Published span metrics${panelBit}: exact (both ends), start, and stop. Empty sim spans are skipped.`,
    );
  }

  function renderTimingChart() {
    const rows = rowsForPanel(timing);
    const walls = tools.map((tool) => {
      let wall: number | null = null;
      for (const r of rows.filter((x) => x.tool === tool)) {
        if (typeof r.wall_s === "number" && Number.isFinite(r.wall_s)) {
          wall = (wall == null ? 0 : wall) + r.wall_s;
        }
      }
      return wall;
    });
    const present = walls.filter((v): v is number => v != null);
    if (!present.length) {
      $(host, "timing-chart").hidden = true;
      return;
    }
    $(host, "timing-chart").hidden = false;
    const slow = Math.max(...present);
    const fast = Math.min(...present);
    const kpis = $(host, "timing-kpis");
    kpis.replaceChildren();
    kpis.appendChild(kpiEl(fmtSec(slow), tools[walls.indexOf(slow)] ?? ""));
    kpis.appendChild(kpiEl(fmtSec(fast), `Fastest · ${tools[walls.indexOf(fast)] ?? ""}`, true));
    if (fast > 0 && slow > fast) kpis.appendChild(kpiEl(`${(slow / fast).toFixed(1)}×`, "slowest / fastest"));
    $(host, "timing-plot").replaceChildren(groupedBars(tools, [{
      name: "seconds",
      color: "#a1a1aa",
      colors: tools.map((t) => colors[t]),
      values: walls,
    }], {
      yMax: niceMax(slow),
      yTitle: "wall-clock time",
      xTitle: "tool",
      tickFmt: (v) => fmtSec(v),
      barFmt: (v) => fmtSec(v),
    }));
    fillLegend($(host, "timing-legend"), tools.map((t) => ({ name: t, color: colors[t] ?? "#a1a1aa" })));
  }

  function renderMissedCallChart() {
    const el = $(host, "miss-call-chart");
    if (!reads) {
      el.hidden = true;
      return;
    }
    const missGroups: { key: Locus; label: string }[] = [
      { key: "v", label: "V missed" },
      { key: "d", label: "D missed" },
      { key: "j", label: "J missed" },
    ];
    const extraGroups: { key: Locus; label: string }[] = [
      { key: "v", label: "V extra" },
      { key: "d", label: "D extra" },
      { key: "j", label: "J extra" },
    ];
    const present = tools.filter((t) => reads!.preds[t]);
    let missMax = 0;
    let extraMax = 0;
    const missPacks = present.map((tool) => missGroups.map((g) => missReads(reads!.gold, reads!.preds[tool]!, g.key)));
    const extraPacks = present.map((tool) => extraGroups.map((g) => extraPack(reads!.gold, reads!.preds[tool]!, g.key)));
    missPacks.forEach((packs) => packs.forEach((p) => {
      if (p.length > missMax) missMax = p.length;
    }));
    extraPacks.forEach((packs) => packs.forEach((p) => {
      if (p.extra > extraMax) extraMax = p.extra;
    }));
    const goldEmpty = extraGroups.map((g) => extraPack(reads!.gold, reads!.gold, g.key).n);
    goldEmpty.forEach((v) => {
      if (v > extraMax) extraMax = v;
    });
    const anyMiss = missMax > 0;
    const anyExtra = extraMax > 0 || goldEmpty.some((v) => v > 0);
    if (!anyMiss && !anyExtra) {
      el.hidden = true;
      return;
    }
    el.hidden = false;
    const kpis = $(host, "miss-call-kpis");
    kpis.replaceChildren();
    const dEmpty = goldEmpty[1];
    const nAll = reads.gold.length;
    if (dEmpty) kpis.appendChild(kpiEl(String(dEmpty), `sim no D · ${dEmpty} / ${nAll}`));
    present.forEach((tool, i) => {
      const pack = missPacks[i]?.[1];
      if (!pack) return;
      const nGold = reads!.gold.filter((g) => g.d_call && !["", "NA", "."].includes(g.d_call.trim())).length;
      kpis.appendChild(kpiEl(String(pack.length), `${tool} missed D · ${pack.length} / ${nGold}`));
    });
    const dRef = fewestMissTool(reads.gold, reads.preds, present, "d");
    if (dRef) {
      kpis.appendChild(kpiEl(dRef, "fewest missed D · reference"));
      for (const t of present) {
        if (t === dRef) continue;
        const split = splitMissVsRef(reads.gold, reads.preds, t, "d", dRef);
        const nMiss = split.shared + split.refWrong + split.refCorrect;
        kpis.appendChild(kpiEl(
          String(split.refCorrect),
          `${t} missed D · ${dRef} correct · ${split.refCorrect} / ${nMiss}`,
        ));
        kpis.appendChild(kpiEl(
          String(split.refWrong),
          `${t} missed D · ${dRef} called, not sim`,
        ));
      }
    }
    present.forEach((tool, i) => {
      const pack = extraPacks[i]?.[1];
      if (!pack) return;
      kpis.appendChild(kpiEl(String(pack.extra), `${tool} extra D · ${pack.extra} / ${pack.n}`));
    });

    const missPlot = $(host, "miss-call-plot");
    const extraPlot = $(host, "miss-call-extra-plot");
    if (anyMiss) {
      missPlot.hidden = false;
      const stacked: BarSeries[] = [];
      for (const tool of present) {
        const col = colors[tool] ?? "#a1a1aa";
        const sharedVals: number[] = [];
        const wrongVals: number[] = [];
        const correctVals: number[] = [];
        for (const g of missGroups) {
          const ref = fewestMissTool(reads.gold, reads.preds, present, g.key);
          const split = splitMissVsRef(reads.gold, reads.preds, tool, g.key, ref);
          sharedVals.push(split.shared);
          wrongVals.push(split.refWrong);
          correctVals.push(split.refCorrect);
        }
        stacked.push({ name: `${tool} ∩ fewest-miss`, stack: tool, color: col, values: sharedVals });
        stacked.push({
          name: `${tool} · fewest-miss called, not sim`,
          stack: tool,
          color: mixHex(col, 255, 0.32),
          values: wrongVals,
        });
        stacked.push({
          name: `${tool} · fewest-miss correct vs sim`,
          stack: tool,
          color: mixHex(col, 255, 0.62),
          values: correctVals,
          mark: true,
        });
      }
      fillLegend($(host, "miss-call-stack-legend"), [
        { name: "also missed by fewest-miss (reference)", color: "#3f3f46" },
        { name: "fewest-miss called, not sim", color: "#a1a1aa" },
        { name: "fewest-miss correct vs sim", color: "#e4e4e7" },
      ]);
      missPlot.replaceChildren(groupedBars(missGroups.map((g) => g.label), stacked, {
        yMax: missMax <= 0 ? 1 : niceMax(missMax),
        yTitle: "missed calls",
        xTitle: "sim has a call · darker = also missed by fewest-miss · mid = reference called wrong · bright cap = reference correct vs sim · click for lengths",
        tickFmt: countTick,
        barFmt: (v) => String(Math.round(v)),
        xs: missGroups.map((g) => g.key),
        selected: missLenTool && missLenLoc ? { tool: missLenTool, bin: missLenLoc } : null,
        onBar: (hit) => {
          const loc = missGroups[hit.gi]?.key;
          if (!loc) return;
          if (missLenTool === hit.series && missLenLoc === loc) {
            missLenTool = missLenLoc = missLenLo = missLenHi = null;
          } else {
            missLenTool = hit.series;
            missLenLoc = loc;
            missLenLo = missLenHi = null;
          }
          renderMissedCallChart();
        },
      }));
    } else {
      missPlot.hidden = true;
      missPlot.replaceChildren();
      $(host, "miss-call-stack-legend").replaceChildren();
    }
    if (anyExtra) {
      const extraSeries: BarSeries[] = present.map((tool, i) => ({
        name: tool,
        color: colors[tool] ?? "#00CC96",
        values: extraPacks[i]!.map((p) => p.extra),
      }));
      if (goldEmpty.some((v) => v > 0)) {
        extraSeries.push({
          name: "sim (no call)",
          color: "#a1a1aa",
          hollow: true,
          values: goldEmpty.map((v) => (v > 0 ? v : null)),
        });
      }
      extraPlot.hidden = false;
      extraPlot.replaceChildren(groupedBars(extraGroups.map((g) => g.label), extraSeries, {
        yMax: extraMax <= 0 ? 1 : niceMax(extraMax),
        yTitle: "extra calls",
        xTitle: "sim has no call · hollow = sim empty",
        tickFmt: countTick,
        barFmt: (v) => String(Math.round(v)),
      }));
      fillLegend($(host, "miss-call-legend"), extraSeries);
    } else {
      extraPlot.hidden = true;
      extraPlot.replaceChildren();
      fillLegend($(host, "miss-call-legend"), present.map((t) => ({ name: t, color: colors[t] ?? "#a1a1aa" })));
    }
    renderMissLenHist();
  }

  function renderMissLenHist() {
    const wrap = $(host, "miss-call-len");
    const lab = $(host, "miss-call-len-lab");
    const plot = $(host, "miss-call-len-plot");
    const lenLegend = $(host, "miss-call-len-legend");
    if (!reads || !missLenTool || !missLenLoc) {
      wrap.hidden = true;
      plot.replaceChildren();
      lenLegend.replaceChildren();
      $(host, "miss-call-len-note").hidden = true;
      return;
    }
    const pred = reads.preds[missLenTool];
    if (!pred) {
      wrap.hidden = true;
      plot.replaceChildren();
      lenLegend.replaceChildren();
      $(host, "miss-call-len-note").hidden = true;
      return;
    }
    const rs = missReads(reads.gold, pred, missLenLoc);
    const bins: [number, number][] = [];
    const occ = new Map<number, number>();
    for (const r of rs) {
      if (!(r.length > 0)) continue;
      occ.set(r.length, (occ.get(r.length) ?? 0) + 1);
    }
    for (const [x, c] of [...occ.entries()].sort((a, b) => a[0] - b[0])) bins.push([x, c]);
    const axis = lengthAxis(bins);
    const col = colors[missLenTool] ?? "#a1a1aa";
    const ref = fewestMissTool(reads.gold, reads.preds, tools.filter((t) => reads!.preds[t]), missLenLoc);
    const vsRef = !!(ref && ref !== missLenTool);
    const refRows = vsRef && ref ? reads.preds[ref]! : pred;
    const sharedOcc: Record<number, number> = {};
    const wrongOcc: Record<number, number> = {};
    const correctOcc: Record<number, number> = {};
    let nShared = 0;
    let nWrong = 0;
    let nCorrect = 0;
    const n = Math.min(reads.gold.length, pred.length, refRows.length);
    for (let i = 0; i < n; i++) {
      const kind = missKindVsRef(reads.gold[i]!, pred[i]!, refRows[i]!, missLenLoc);
      if (!kind) continue;
      const len = spanLen(locusSpan(reads.gold[i]!, missLenLoc));
      if (!(len > 0)) continue;
      if (kind === "shared") {
        sharedOcc[len] = (sharedOcc[len] ?? 0) + 1;
        nShared += 1;
      } else if (kind === "ref_wrong") {
        wrongOcc[len] = (wrongOcc[len] ?? 0) + 1;
        nWrong += 1;
      } else {
        correctOcc[len] = (correctOcc[len] ?? 0) + 1;
        nCorrect += 1;
      }
    }
    let yMax = 0;
    const totals = axis.xs.map((x) => {
      const tot = (sharedOcc[x] || 0) + (wrongOcc[x] || 0) + (correctOcc[x] || 0);
      if (tot > yMax) yMax = tot;
      return tot;
    });
    const lenSeries: BarSeries[] = vsRef ? [
      { name: `also missed by ${ref}`, stack: missLenTool, color: col, values: axis.xs.map((x) => sharedOcc[x] || 0) },
      {
        name: `${ref} called, not sim`,
        stack: missLenTool,
        color: mixHex(col, 255, 0.32),
        values: axis.xs.map((x) => wrongOcc[x] || 0),
      },
      {
        name: `${ref} correct vs sim`,
        stack: missLenTool,
        color: mixHex(col, 255, 0.62),
        values: axis.xs.map((x) => correctOcc[x] || 0),
        mark: true,
      },
    ] : [{
      name: `${missLenTool} (fewest missed)`,
      stack: missLenTool,
      color: col,
      values: totals,
    }];
    wrap.hidden = false;
    lab.textContent = `${missLenTool} · missed ${missLenLoc.toUpperCase()} · sim segment length (nt) · ${rs.filter((r) => r.length > 0).length}` +
      ` with span / ${rs.length} missed` +
      (vsRef
        ? ` · ${nCorrect} recovered by ${ref} · ${nWrong} called wrong by ${ref} · ${nShared} also missed · FASTA is unique misses (not also missed by ${ref})`
        : " · fewest-miss reference · FASTA is all of these misses") +
      " · click a bar, or drag / Shift-click a range, to download FASTA";
    const pickRange = (lo: number, hi: number, download: boolean) => {
      missLenLo = Math.min(lo, hi);
      missLenHi = Math.max(lo, hi);
      if (download) exportMissLenFasta(missLenLo, missLenHi);
      renderMissLenHist();
    };
    plot.replaceChildren(groupedBars(axis.xs.map(String), lenSeries, {
      yMax: yMax <= 0 ? 1 : niceMax(yMax),
      yTitle: "missed reads",
      xTitle: `sim ${missLenLoc.toUpperCase()} length (nt) · darker shared · mid reference wrong · bright reference correct · click or drag`,
      tickFmt: countTick,
      barFmt: (v) => String(Math.round(v)),
      xs: axis.xs,
      selectedRange: missLenLo != null ? { tool: missLenTool, lo: missLenLo, hi: missLenHi ?? missLenLo } : null,
      onBar: (hit) => {
        const len = axis.xs[hit.gi];
        if (len == null || !(totals[hit.gi]! > 0)) return;
        if (hit.shift && missLenLo != null && missLenHi != null) {
          pickRange(Math.min(missLenLo, missLenHi, len), Math.max(missLenLo, missLenHi, len), true);
          return;
        }
        pickRange(len, len, true);
      },
      onRange: (hit) => {
        const a = axis.xs[hit.gi0];
        const b = axis.xs[hit.gi1];
        if (a == null || b == null) return;
        pickRange(a, b, true);
      },
    }));
    fillLegend(lenLegend, lenSeries);
  }

  function exportMissLenFasta(lo: number, hi: number) {
    const note = $(host, "miss-call-len-note");
    if (!reads || !missLenTool || !missLenLoc) return;
    const all = missReads(reads.gold, reads.preds[missLenTool]!, missLenLoc);
    const ref = fewestMissTool(reads.gold, reads.preds, tools.filter((t) => reads!.preds[t]), missLenLoc);
    const vsRef = !!(ref && ref !== missLenTool);
    const refIds = vsRef && ref
      ? new Set(missReads(reads.gold, reads.preds[ref]!, missLenLoc).map((r) => r.sequence_id))
      : new Set<string>();
    const selected: MissRead[] = all.filter((r) => r.length >= lo && r.length <= hi && !(vsRef && refIds.has(r.sequence_id)));
    const spanLab = `sim ${missLenLoc.toUpperCase()} ${lo === hi ? `${lo} nt` : `${lo}–${hi} nt`}`;
    const kindLab = vsRef ? `unique vs ${ref}` : "all misses (fewest-miss reference)";
    if (!selected.length) {
      note.hidden = false;
      note.textContent = vsRef
        ? `No unique sequences for ${spanLab} — all also missed by ${ref}.`
        : `No sequences stored for ${spanLab}.`;
      return;
    }
    const fname = `${fileTag(missLenTool)}_missed_${missLenLoc}` +
      (vsRef ? `_unique_vs_${fileTag(ref!)}` : "") +
      `_${lo === hi ? `len${lo}` : `len${lo}-${hi}`}.fasta`;
    downloadText(fname, missReadsFasta(selected, missLenTool, missLenLoc, { vs: vsRef ? ref! : "", unique: vsRef }));
    note.hidden = false;
    note.textContent = `Downloaded ${selected.length} ${kindLab} (${spanLab}) → ${fname}`;
  }

  function renderMissedSpanChart() {
    const el = $(host, "miss-span-chart");
    if (!reads) {
      el.hidden = true;
      return;
    }
    const groups: { loc: Locus; label: string }[] = [
      { loc: "v", label: "V start" },
      { loc: "v", label: "V stop" },
      { loc: "d", label: "D start" },
      { loc: "d", label: "D stop" },
      { loc: "j", label: "J start" },
      { loc: "j", label: "J stop" },
    ];
    const present = tools.filter((t) => reads!.preds[t]);
    let maxV = 0;
    const series: BarSeries[] = present.map((tool) => {
      const packs = groups.map((g) => spanMissPack(reads!.gold, reads!.preds[tool]!, g.loc));
      return {
        name: tool,
        color: colors[tool] ?? "#00CC96",
        values: packs.map((p) => {
          if (p.rate > maxV) maxV = p.rate;
          return p.rate;
        }),
      };
    });
    if (!present.length) {
      el.hidden = true;
      return;
    }
    el.hidden = false;
    const kpis = $(host, "miss-span-kpis");
    kpis.replaceChildren();
    present.forEach((tool, i) => {
      const pack = spanMissPack(reads!.gold, reads!.preds[tool]!, "d");
      kpis.appendChild(kpiEl(pct(pack.rate), `${tool} missed D span · ${pack.miss} / ${pack.n}`));
      void i;
    });
    $(host, "miss-span-plot").replaceChildren(groupedBars(groups.map((g) => g.label), series, {
      yMax: maxV <= 0 ? 0.05 : niceMax(maxV),
      yTitle: "% missing vs sim",
      xTitle: "locus · edge",
      tickFmt: (v) => `${(v * 100).toFixed(v * 100 >= 10 ? 0 : 1)}%`,
      barFmt: (v) => `${(v * 100).toFixed(2)}%`,
    }));
    fillLegend($(host, "miss-span-legend"), series);
  }

  function currentCell(): SpanCell | null {
    if (!reads) return null;
    const present = tools.filter((t) => reads!.preds[t]);
    if (!present.length) return null;
    return buildSpanCell(reads.gold, reads.preds, present, locus, spanKind);
  }

  function currentContrast(): Contrast | null {
    if (!reads || !spanWinner || !spanLoser) return null;
    return buildContrast(reads.gold, reads.preds, spanWinner, spanLoser, locus, spanKind);
  }

  function renderExactSummary() {
    const el = $(host, "span-exact-summary");
    if (!reads) {
      el.replaceChildren();
      return;
    }
    const present = tools.filter((t) => reads!.preds[t]);
    const table = document.createElement("table");
    const cap = document.createElement("caption");
    cap.textContent = "Reads exactly matching sim — full panel, all loci. Empty calls count as not exact.";
    table.appendChild(cap);
    const thead = document.createElement("thead");
    const hr = document.createElement("tr");
    appendTh(hr, "tool");
    for (const L of ["V", "D", "J"]) {
      appendTh(hr, `${L} start`, true);
      appendTh(hr, `${L} stop`, true);
      appendTh(hr, `${L} both ends`, true);
    }
    thead.appendChild(hr);
    table.appendChild(thead);
    const tbody = document.createElement("tbody");
    for (const tool of present) {
      const tr = document.createElement("tr");
      const tdT = document.createElement("td");
      tdT.className = "tool";
      tdT.textContent = tool;
      tr.appendChild(tdT);
      for (const loc of LOCI) {
        const start = buildSpanCell(reads.gold, reads.preds, [tool], loc, "start");
        const stop = buildSpanCell(reads.gold, reads.preds, [tool], loc, "stop");
        const countCell = (exact: number, n: number) => {
          const td = document.createElement("td");
          td.className = "num";
          if (!n) {
            td.classList.add("empty");
            td.textContent = "—";
            return td;
          }
          td.textContent = `${exact} / ${n}  (${(100 * exact / n).toFixed(1)}%)`;
          return td;
        };
        const n = start.n_scored;
        tr.appendChild(countCell(Math.round((start.closer.exact[0] ?? 0) * n), n));
        tr.appendChild(countCell(Math.round((stop.closer.exact[0] ?? 0) * n), n));
        tr.appendChild(countCell(start.exactBoth[tool] ?? 0, n));
      }
      tbody.appendChild(tr);
    }
    table.appendChild(tbody);
    el.replaceChildren(table);
  }

  function renderCloserHeatmap() {
    const wrap = $(host, "span-heat");
    const cap = $(host, "span-heat-cap");
    const chart = $(host, "span-chart");
    if (!reads) {
      chart.hidden = true;
      return;
    }
    chart.hidden = false;
    renderExactSummary();
    const cell = currentCell();
    if (!cell) {
      wrap.replaceChildren();
      cap.textContent = "";
      return;
    }
    const names = cell.tools;
    const n = cell.n_scored;
    const win = cell.closer.win;
    const tie = cell.closer.tie;
    const exact = cell.closer.exact;
    const table = document.createElement("table");
    table.className = "heat";
    const capEl = document.createElement("caption");
    capEl.textContent = `same ${n} reads · cell = how often the row is closer to sim than the column on ${locus.toUpperCase()} ${spanKind}`;
    table.appendChild(capEl);
    const thead = document.createElement("thead");
    const hr = document.createElement("tr");
    const corner = document.createElement("th");
    corner.className = "corner";
    corner.textContent = "row closer than →";
    hr.appendChild(corner);
    for (const t of names) appendTh(hr, t);
    thead.appendChild(hr);
    table.appendChild(thead);
    let maxWin = 0;
    names.forEach((_, i) => {
      names.forEach((__, j) => {
        if (i === j) return;
        const r = win[i]?.[j];
        if (typeof r === "number" && r > maxWin) maxWin = r;
      });
    });
    const tbody = document.createElement("tbody");
    names.forEach((rowName, i) => {
      const tr = document.createElement("tr");
      const tdR = document.createElement("td");
      tdR.className = "tool";
      tdR.textContent = rowName;
      tr.appendChild(tdR);
      names.forEach((colName, j) => {
        const td = document.createElement("td");
        if (i === j) {
          td.className = "heat-diag";
          const ex = exact[i];
          td.textContent = typeof ex === "number" ? `${(100 * ex).toFixed(1)}% exact` : "—";
          tr.appendChild(td);
          return;
        }
        const rate = win[i]?.[j] ?? 0;
        const nWin = Math.round(rate * n);
        const nTie = Math.round((tie[i]?.[j] ?? 0) * n);
        const pack = buildContrast(reads!.gold, reads!.preds, rowName, colName, locus, spanKind);
        td.className = "heat-cell";
        td.setAttribute("role", "button");
        td.setAttribute("aria-pressed", spanWinner === rowName && spanLoser === colName ? "true" : "false");
        const pctEl = document.createElement("span");
        pctEl.textContent = `${(100 * rate).toFixed(1)}%`;
        td.appendChild(pctEl);
        const sm = document.createElement("small");
        sm.textContent = String(nWin);
        td.appendChild(sm);
        if (rate > 0) {
          const t = maxWin > 0 ? Math.max(0, Math.min(1, rate / maxWin)) : rate;
          td.style.background = `rgba(185, 28, 28, ${0.1 + 0.62 * t})`;
          td.style.color = t > 0.45 ? "#fff" : "#111";
        }
        bindTip(td, `${rowName} closer to sim than ${colName}`, [
          [`${rowName} closer`, `${nWin} / ${n}`],
          [`${rowName} exact vs sim · ${colName} not exact`, `${pack.n_exact} of ${nWin}`],
          [`neither exact vs sim · ${rowName} closer`, `${pack.n_closer_wrong} of ${nWin}`],
          ["tie · same distance to sim", `${nTie} / ${n}`],
        ]);
        td.addEventListener("click", () => {
          if (spanWinner === rowName && spanLoser === colName) clearSpanPair();
          else {
            spanWinner = rowName;
            spanLoser = colName;
            spanFastaBins = null;
            spanBinTool = pack.peak_tool;
            spanBin = pack.peak_bin;
          }
          renderCloserHeatmap();
          showSpanSamples(true);
        });
        tr.appendChild(td);
      });
      tbody.appendChild(tr);
    });
    table.appendChild(tbody);
    wrap.replaceChildren(table);
    cap.textContent = spanWinner && spanLoser
      ? contrastCaption(cell, spanWinner, spanLoser)
      : "click a cell to unfold MSA examples for that pair";
  }

  function contrastCaption(cell: SpanCell, winner: string, loser: string): string {
    const pack = currentContrast();
    const bits = [`${winner} closer than ${loser}`];
    if (pack) bits.push(`${pack.n}${cell.n_scored ? ` / ${cell.n_scored}` : ""} reads`);
    if (pack && spanBinTool != null && spanBin != null && spanBin !== "") {
      bits.push(`${spanBinTool} ${binPhrase(spanBin, spanKind)}`);
    } else if (pack?.peak) {
      bits.push(`peak ${pack.peak}${pack.peak_n ? ` (${pack.peak_n})` : ""}`);
    }
    return bits.join(" · ");
  }

  function renderOffsetPlots(
    offs: Record<string, Record<Kind, OffsetHist>>,
    nScored: number,
    which: Kind,
    label: string,
    clickOpt?: {
      tools?: string[];
      selected?: { tool: string; bin: number | string } | null;
      selectedRange?: { tool: string; bins: (number | string)[] } | null;
      onBar?: (hit: { tool: string | null; bin: number | string; gi: number; shift: boolean; xs: (number | string)[] }) => void;
      onRange?: (hit: { bins: (number | string)[] }) => void;
    },
  ) {
    const wrap = $(host, "span-offset");
    const nameSrc = clickOpt?.tools?.length ? clickOpt.tools : Object.keys(offs);
    const names = nameSrc.filter((t) => offs[t]);
    $(host, "span-offset-lab").textContent = label;
    if (!names.length) {
      wrap.hidden = true;
      $(host, "span-offset-legend").replaceChildren();
      return;
    }
    wrap.hidden = false;
    const axis = offsetAxis(offs, names, which);
    const xs = axis.xs;
    const series: BarSeries[] = names.map((t) => {
      const h = offs[t]?.[which] ?? { bins: [], missing: 0, n: 0, zeros: 0 };
      const by: Record<number, number> = {};
      for (const [x, c] of h.bins) by[x] = c;
      return {
        name: t,
        color: colors[t] ?? "#a1a1aa",
        values: xs.map((x) => (x === "miss" ? h.missing || 0 : by[x as number] ?? 0)),
      };
    });
    let yMax = 0;
    for (const s of series) for (const v of s.values) if ((v ?? 0) > yMax) yMax = v ?? 0;
    const nG = xs.length;
    const labels = xs.map((x) => {
      if (x === "miss") return "miss";
      if (x === 0) return nG <= 14 ? "0 correct" : "0";
      return `${(x as number) > 0 ? "+" : ""}${x}`;
    });
    const ghost: (GhostNote[] | null)[] = xs.map((x) => {
      if (x !== 0) return null;
      return names.map((t) => ({
        name: t,
        color: colors[t] ?? "#a1a1aa",
        count: offs[t]?.[which]?.zeros || 0,
      }));
    });
    $(host, "span-offset-plot").replaceChildren(groupedBars(labels, series, {
      yMax: yMax <= 0 ? 1 : (yMax <= 2 ? 2 : niceMax(yMax)),
      yTitle: "reads off vs sim",
      xTitle: "offset from sim (nt)",
      noBarLabels: true,
      ghost,
      xLabel: (lab, gi) => {
        if (nG <= 24) return lab;
        const x = xs[gi];
        if (x === "miss" || x === 0) return lab;
        return Number(x) % 2 === 0 ? lab : "";
      },
      tickFmt: (v) => {
        const r = Math.round(v);
        return Math.abs(v - r) < 1e-6 ? String(r) : "";
      },
      barFmt: (v) => {
        if (!(v > 0)) return "0";
        return nScored ? `${v} · ${(100 * v / nScored).toFixed(2)}% of these` : String(v);
      },
      tipAll: true,
      xs,
      selected: clickOpt?.selected ?? null,
      selectedRange: clickOpt?.selectedRange ?? null,
      onBar: clickOpt?.onBar ? (hit) => {
        clickOpt.onBar!({
          tool: hit.series,
          bin: hit.xZero ? 0 : xs[hit.gi]!,
          gi: hit.gi,
          shift: !!hit.shift,
          xs,
        });
      } : null,
      onRange: clickOpt?.onRange ? (hit) => {
        const a = Math.min(hit.gi0, hit.gi1);
        const b = Math.max(hit.gi0, hit.gi1);
        clickOpt.onRange!({ bins: xs.slice(a, b + 1) });
      } : null,
    }));
    fillLegend($(host, "span-offset-legend"), names.map((t) => {
      const h = offs[t]?.[which];
      const ns = h?.n ?? 0;
      const zs = h?.zeros ?? 0;
      return { name: `${t} · ${zs} correct / ${Math.max(0, ns - zs)} off`, color: colors[t] ?? "#a1a1aa" };
    }));
  }

  function syncSpanFastaUi(pack: Contrast | null) {
    const bar = $(host, "span-fasta");
    const btn = $(host, "span-fasta-btn") as HTMLButtonElement;
    const allBtn = $(host, "span-fasta-all");
    const lab = $(host, "span-fasta-lab");
    if (!(pack && pack.n && spanLoser && spanWinner)) {
      bar.hidden = true;
      return;
    }
    bar.hidden = false;
    const all = pack.loser_reads;
    const selected = filterOffsetReads(all, spanFastaBins);
    const range = !spanFastaBins?.length
      ? "all offsets"
      : spanFastaBins.length === 1
        ? binPhrase(spanFastaBins[0]!, spanKind)
        : `${spanFastaBins.length} offsets`;
    btn.disabled = !selected.length;
    lab.textContent = `${spanLoser} · ${range} · ${selected.length}` +
      (all.length && spanFastaBins?.length ? ` / ${all.length}` : "") + " reads";
    allBtn.hidden = !(spanFastaBins && spanFastaBins.length);
  }

  function exportOffsetFasta() {
    const pack = currentContrast();
    const note = $(host, "span-offset-note");
    if (!pack || !spanLoser || !spanWinner) return;
    const readsOut = filterOffsetReads(pack.loser_reads, spanFastaBins);
    const lab = !spanFastaBins?.length ? `all Δ${spanKind}` : `${spanFastaBins.length} offset(s)`;
    if (!readsOut.length) {
      note.hidden = false;
      note.textContent = pack.loser_reads.length
        ? `No ${spanLoser} sequences for ${lab}.`
        : `No sequences stored for ${spanLoser} on this pair.`;
      return;
    }
    const fname = `${fileTag(spanLoser)}_vs_${fileTag(spanWinner)}_${locus}_${spanKind}_` +
      (spanFastaBins?.length ? spanFastaBins.map(String).join("-") : "all") + ".fasta";
    downloadText(fname, offsetReadsFasta(readsOut, spanLoser, spanWinner, locus, spanKind));
    note.hidden = false;
    note.textContent = `Downloaded ${readsOut.length} ${spanLoser} reads (${lab} vs sim, closer pair ${spanWinner}) → ${fname}`;
  }

  function showSpanSamples(scroll = false) {
    const viewer = $(host, "span-viewer");
    const title = $(host, "span-viewer-title");
    const pairs = $(host, "span-pairs");
    const offsetWrap = $(host, "span-offset");
    const msaWrap = $(host, "span-msa");
    viewer.hidden = false;
    const cell = currentCell();
    if (!cell) {
      title.textContent = "";
      $(host, "aln-legend").hidden = true;
      offsetWrap.hidden = true;
      msaWrap.hidden = true;
      pairs.replaceChildren();
      $(host, "span-offset-note").hidden = true;
      syncSpanFastaUi(null);
      return;
    }
    const bits = [`${locus.toUpperCase()} ${spanKind}`];
    bits.push(`n = ${cell.n_scored} scored`);
    const pack = currentContrast();
    $(host, "span-offset-note").hidden = true;
    syncSpanFastaUi(pack);
    if (pack && pack.n) bits.push(`${pack.n} where ${spanWinner} is closer than ${spanLoser}`);
    if (pack && spanBinTool != null && spanBin != null && spanBin !== "") {
      bits.push(`${spanBinTool} ${binPhrase(spanBin, spanKind)}`);
    }
    title.textContent = bits.join(" — ");
    if (pack && pack.n) {
      renderOffsetPlots(pack.offsets, pack.n, spanKind,
        `Δ ${spanKind} vs sim · ${pack.n} reads where ${spanWinner} is closer than ${spanLoser} · click a bar to filter MSA · drag a range to select ${spanLoser} offsets, then Download FASTA`,
        {
          tools: [spanWinner!, spanLoser!],
          selected: spanBinTool != null && spanBin != null && spanBin !== "" ? { tool: spanBinTool, bin: spanBin } : null,
          selectedRange: spanFastaBins?.length ? { tool: spanLoser!, bins: spanFastaBins } : null,
          onBar: (hit) => {
            const tool = hit.tool || spanLoser!;
            spanBinTool = tool;
            spanBin = hit.bin;
            if (tool === spanLoser) {
              spanFastaBins = hit.shift && spanFastaBins
                ? unionOffsetBins(hit.xs, spanFastaBins, hit.bin)
                : [hit.bin];
            }
            showSpanSamples();
          },
          onRange: (hit) => {
            spanFastaBins = hit.bins.length ? hit.bins : null;
            if (spanFastaBins?.length) {
              spanBinTool = spanLoser;
              spanBin = spanFastaBins[0]!;
            }
            showSpanSamples();
          },
        });
    } else {
      syncSpanFastaUi(null);
      renderOffsetPlots(cell.offsets, cell.n_scored, spanKind,
        `Δ ${spanKind} vs sim · all ${cell.n_scored} scored · Δ=0 = correct on ${spanKind}`);
    }
    if (!spanWinner || !spanLoser || !pack) {
      msaWrap.hidden = true;
      $(host, "aln-legend").hidden = true;
      pairs.replaceChildren();
      return;
    }
    msaWrap.hidden = false;
    $(host, "span-msa-head").textContent = contrastCaption(cell, spanWinner, spanLoser);
    const binReads = spanBin == null || spanBin === ""
      ? pack.loser_reads.slice(0, 8)
      : pack.loser_reads.filter((r) => String(r.delta) === String(spanBin)).slice(0, 8);
    if (!binReads.length) {
      const p = document.createElement("p");
      p.className = "empty-note";
      p.textContent = pack.n
        ? `Click a Δ bar to unfold alignments for that offset. Peak mass is selected by default.`
        : `${spanWinner} is never closer than ${spanLoser} on this edge.`;
      pairs.replaceChildren(p);
      $(host, "aln-legend").hidden = true;
      if (scroll) offsetWrap.scrollIntoView({ behavior: "smooth", block: "nearest" });
      return;
    }
    $(host, "aln-legend").hidden = false;
    const frag = document.createDocumentFragment();
    binReads.forEach((r, i) => frag.appendChild(pairCard(r, i)));
    pairs.replaceChildren(frag);
    if (scroll) offsetWrap.scrollIntoView({ behavior: "smooth", block: "nearest" });
  }

  function pairCard(r: OffsetRead, i: number): HTMLElement {
    const d = document.createElement("div");
    d.className = "pair";
    const h = document.createElement("h3");
    const wDelta = r.winner_delta;
    const why = spanWinner && spanLoser
      ? (wDelta === 0
        ? `${spanWinner} exact vs sim · ${spanLoser} ${r.delta === "miss" ? `no ${spanKind} call` : `Δ${spanKind} ${r.delta === 0 ? "exact vs sim" : `${Number(r.delta) > 0 ? "+" : ""}${r.delta} vs sim`}`}`
        : `${spanWinner} closer · ${spanLoser} Δ${spanKind} ${r.delta}`)
      : "";
    h.textContent = `${i + 1}. ${r.sequence_id}${why ? ` · ${why}` : ""}`;
    d.appendChild(h);
    const meta = document.createElement("div");
    meta.className = "meta";
    const gs = r.gold_span ? `${r.gold_span[0]}–${r.gold_span[1]}` : "—";
    meta.textContent = `${locus.toUpperCase()} ${spanKind} · sim ${gs} · sim allele ${r.gold_call || "—"}`;
    d.appendChild(meta);
    const wrap = document.createElement("div");
    wrap.className = "aln-block";
    const lab = document.createElement("div");
    lab.className = "lab";
    const gl = lookupGermline(reads?.germline ?? new Map(), r.gold_call);
    lab.textContent = `MSA · full query × full germline ${gl.name || r.gold_call || "—"} · tool rows clipped to each caller ${locus.toUpperCase()} start–stop`;
    wrap.appendChild(lab);
    const pre = document.createElement("pre");
    pre.className = "aln";
    if (!wasm || !reads) {
      pre.textContent = "(no MSA)";
    } else {
      const g = reads.gold[r.index];
      const trims = [{ name: "sim", start: g ? locusSpan(g, locus).start : 0, stop: g ? locusSpan(g, locus).stop : -1, call: r.gold_call }];
      for (const t of tools) {
        const rec = reads.preds[t]?.[r.index];
        if (!rec) continue;
        const sp = locusSpan(rec, locus);
        trims.push({ name: t, start: sp.start, stop: sp.stop, call: locusCall(rec, locus) });
      }
      const rows = starMsa(wasm, r.sequence, gl.name, gl.seq || r.sequence, trims);
      fillMsa(pre, rows);
      const status = document.createElement("div");
      status.className = "msa-col-status";
      status.textContent = "click a column to highlight";
      wrap.appendChild(pre);
      wrap.appendChild(status);
      bindMsaHighlight(pre, status, rows);
      d.appendChild(wrap);
      return d;
    }
    wrap.appendChild(pre);
    d.appendChild(wrap);
    return d;
  }

  function renderHeadline() {
    if (!headlineRows.length) {
      $(host, "headline").hidden = true;
      return;
    }
    $(host, "headline").hidden = false;
    const lookup: Record<string, MetricRow> = {};
    for (const r of headlineRows) lookup[`${r.panel}\0${r.pred}`] = r;
    const table = document.createElement("table");
    const thead = document.createElement("thead");
    const hr = document.createElement("tr");
    appendTh(hr, "panel");
    for (const t of tools) appendTh(hr, t, true);
    thead.appendChild(hr);
    table.appendChild(thead);
    const tbody = document.createElement("tbody");
    for (const panel of panels) {
      const tr = document.createElement("tr");
      const tdP = document.createElement("td");
      tdP.className = "panel";
      tdP.textContent = panelLabel(report, panel);
      tdP.title = panel;
      tr.appendChild(tdP);
      for (const tool of tools) {
        const td = document.createElement("td");
        td.className = "num";
        const row = lookup[`${panel}\0${tool}`];
        const val = row ? row[locus] : null;
        if (typeof val !== "number") {
          td.classList.add("empty");
          td.textContent = "—";
        } else {
          const wrap = document.createElement("div");
          wrap.className = "score";
          const bar = document.createElement("div");
          bar.className = "bar";
          bar.style.width = `${(Math.max(0, Math.min(1, val)) * 100).toFixed(1)}%`;
          bar.style.background = colors[tool] || "#00CC96";
          const span = document.createElement("span");
          span.className = "val";
          span.textContent = fmtScore(val);
          wrap.appendChild(bar);
          wrap.appendChild(span);
          td.appendChild(wrap);
        }
        tr.appendChild(td);
      }
      tbody.appendChild(tr);
    }
    table.appendChild(tbody);
    $(host, "headline-table").replaceChildren(table);
  }

  function dataTable(
    cols: { key: string; label: string; num?: boolean; score?: boolean; digits?: number }[],
    rows: Record<string, unknown>[],
    sortState: { key: string; dir: number },
    rerender: () => void,
  ): HTMLTableElement {
    const table = document.createElement("table");
    const thead = document.createElement("thead");
    const hr = document.createElement("tr");
    for (const c of cols) {
      const th = document.createElement("th");
      th.className = "sort" + (c.num ? " num" : "");
      th.textContent = c.label;
      if (sortState.key === c.key) th.setAttribute("data-dir", sortState.dir > 0 ? "asc" : "desc");
      th.addEventListener("click", () => {
        if (sortState.key === c.key) sortState.dir *= -1;
        else {
          sortState.key = c.key;
          sortState.dir = 1;
        }
        rerender();
      });
      hr.appendChild(th);
    }
    thead.appendChild(hr);
    table.appendChild(thead);
    const tbody = document.createElement("tbody");
    for (const r of rows) {
      const tr = document.createElement("tr");
      for (const c of cols) {
        const td = document.createElement("td");
        if (c.num) td.className = "num";
        if (c.key === "panel") td.className = `${td.className} panel`.trim();
        const v = r[c.key];
        if (c.score) td.textContent = fmtScore(v);
        else if (c.digits != null) td.textContent = fmtNum(v, c.digits);
        else if (v == null) td.textContent = "—";
        else td.textContent = String(v);
        tr.appendChild(td);
      }
      tbody.appendChild(tr);
    }
    table.appendChild(tbody);
    return table;
  }

  function renderMetrics() {
    const rows = metrics.filter((r) => filterKeys.every((k) => {
      const f = filterState[k];
      return !f || String((r as Record<string, unknown>)[k]) === f;
    })).slice().sort((a, b) => cmp(a as unknown as Record<string, unknown>, b as unknown as Record<string, unknown>, metricSort.key, metricSort.dir));
    $(host, "metrics-table").replaceChildren(dataTable([
      { key: "panel", label: "panel" },
      { key: "pred", label: "pred" },
      { key: "ref", label: "ref" },
      { key: "metric", label: "metric" },
      { key: "v", label: "V", num: true, score: true },
      { key: "d", label: "D", num: true, score: true },
      { key: "j", label: "J", num: true, score: true },
      { key: "n", label: "n", num: true },
    ], rows as unknown as Record<string, unknown>[], metricSort, renderMetrics));
  }

  function renderTiming() {
    const rows = timing.slice().sort((a, b) =>
      cmp(a as unknown as Record<string, unknown>, b as unknown as Record<string, unknown>, timingSort.key, timingSort.dir));
    $(host, "timing-table").replaceChildren(dataTable([
      { key: "panel", label: "panel" },
      { key: "tool", label: "tool" },
      { key: "wall_s", label: "wall_s", num: true, digits: 3 },
      { key: "n_sequences", label: "n", num: true },
      { key: "seq_per_s", label: "seq/s", num: true, digits: 1 },
    ], rows as unknown as Record<string, unknown>[], timingSort, renderTiming));
  }

  async function refresh() {
    renderAlleleChart();
    renderAgreementCharts();
    renderTimingChart();
    renderHeadline();
    renderMetrics();
    renderTiming();
    void refreshSimDownload();
    const note = $(host, "load-note");
    if (!access) {
      note.hidden = false;
      note.textContent = "Scores only. Open the full run folder (or IgBench.serve + ?run=) to analyse AIRR: miss/extra bars, length FASTA, heatmap, offsets, and WASM MSA.";
      $(host, "miss-call-chart").hidden = true;
      $(host, "miss-span-chart").hidden = true;
      $(host, "span-chart").hidden = true;
      return;
    }
    note.hidden = false;
    note.textContent = "Loading AIRR + germline…";
    const gen = ++loadGen;
    try {
      wasm = await loadWasm();
      const next = await loadPanelReads(access, report, chartPanel);
      if (gen !== loadGen) return;
      let refNote = "";
      if (next && !hasSim(chartPanel)) {
        const ref = agreementRef(chartPanel);
        if (ref && next.preds[ref]) {
          next.gold = next.preds[ref];
          refNote = `No sim on this panel. Miss bars, heatmap, offsets, and MSA use ${ref} as the reference.`;
        }
      }
      reads = next;
      if (!reads) {
        note.textContent = "No AIRR for this panel in the opened run (need simulations/ + predictions/). Headline scores still come from report.json.";
        $(host, "miss-call-chart").hidden = true;
        $(host, "miss-span-chart").hidden = true;
        $(host, "span-chart").hidden = true;
        return;
      }
      if (refNote) {
        note.hidden = false;
        note.textContent = refNote;
      } else {
        note.hidden = true;
      }
      renderMissedCallChart();
      renderMissedSpanChart();
      renderCloserHeatmap();
      showSpanSamples();
    } catch (err) {
      if (gen !== loadGen) return;
      note.hidden = false;
      note.textContent = err instanceof Error ? err.message : "Could not load AIRR.";
    }
  }

  void refresh();
}
