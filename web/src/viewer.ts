import { parseCurves, type CurvePoint, type CurveSpec, type MetricRow, type RunReport, type ToolCommand } from "./types";
import type { RunAccess, PanelReads } from "./run";
import { loadPanelReads } from "./run";
import { loadWasm, type WasmApi } from "./wasm";
import { groupedBars, lineChart, type BarSeries, type GhostNote, type LineSeries } from "./charts";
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
  legendItemsFrom,
  fmtNum,
  fmtScore,
  fmtSec,
  fmtRate,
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
      <div class="pick methods-pick">
        panels
        <div class="method-list" id="panel-list"></div>
      </div>
      <button type="button" class="link" id="panels-all">all panels</button>
      <div class="pick methods-pick">
        methods
        <div class="method-list" id="method-pick"></div>
      </div>
      <button type="button" class="link" id="methods-all">all methods</button>
      <button type="button" id="sim-download" disabled>Download sim FASTA</button>
      <button type="button" class="link" id="sim-download-airr" hidden>AIRR</button>
      <button type="button" class="link" id="dl-metrics">Metrics TSV</button>
      <button type="button" class="link" id="dl-timing">Timing TSV</button>
    </div>
  </header>
  <main>
    <p class="load-note" id="load-note" hidden></p>
    <section id="commands-section" class="hero" hidden>
      <div class="hero-top">
        <div>
          <h2>Tool commands</h2>
          <p class="blurb">Paste-ready bash with absolute paths from this run. Prep is outside the timed window. Put reads in <code>query.fasta</code>, then run prep → timed → post (or download the per-tool <code>.sh</code>).</p>
        </div>
        <div class="panel-tools">
          <button type="button" class="link" id="dl-commands">Download commands.md</button>
        </div>
      </div>
      <div id="commands-list"></div>
    </section>
    <section id="allele-chart" class="hero" hidden>
      <div class="hero-top">
        <div>
          <h2 id="allele-title">Allele accuracy vs sim</h2>
          <p class="blurb" id="allele-blurb"></p>
        </div>
        <div class="panel-tools">
          <button type="button" class="link chart-svg" data-plot="allele-plot" data-legend="allele-legend" data-stem="allele">Export SVG</button>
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
          <p class="blurb" id="span-score-blurb">Start and end of each V/D/J interval vs sim. Empty sim spans are skipped.</p>
        </div>
        <div class="panel-tools">
          <button type="button" class="link chart-svg" data-plot="span-score-plot" data-legend="span-score-legend" data-stem="span-vs-sim">Export SVG</button>
        </div>
      </div>
      <div class="chart" id="span-score-plot"></div>
      <div class="legend" id="span-score-legend"></div>
      <div class="kpis" id="span-score-kpis"></div>
    </section>
    <section id="span-mae-chart" class="hero" hidden>
      <div class="hero-top">
        <div>
          <h2 id="span-mae-title">Position MAE vs sim</h2>
          <p class="blurb" id="span-mae-blurb">Mean absolute error (MAE) of V/D/J start and end versus sim (nt; lower is better). Empty predictions are skipped.</p>
        </div>
        <div class="panel-tools">
          <button type="button" class="link chart-svg" data-plot="span-mae-plot" data-legend="span-mae-legend" data-stem="span-mae-vs-sim">Export SVG</button>
        </div>
      </div>
      <div class="chart" id="span-mae-plot"></div>
      <div class="legend" id="span-mae-legend"></div>
      <div class="kpis" id="span-mae-kpis"></div>
    </section>
    <section id="agree-chart" class="hero" hidden>
      <div class="hero-top">
        <div>
          <h2 id="agree-title">Allele agreement vs IgBLAST</h2>
          <p class="blurb" id="agree-blurb">Same 1/n allele score, with a freshly run IgBLAST as the reference instead of sim. Use this on real libraries.</p>
        </div>
        <div class="panel-tools">
          <button type="button" class="link chart-svg" data-plot="agree-plot" data-legend="agree-legend" data-stem="allele-vs-igblast">Export SVG</button>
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
          <p class="blurb" id="span-agree-blurb">Span start and end versus IgBLAST on the same reads.</p>
        </div>
        <div class="panel-tools">
          <button type="button" class="link chart-svg" data-plot="span-agree-plot" data-legend="span-agree-legend" data-stem="span-vs-igblast">Export SVG</button>
        </div>
      </div>
      <div class="chart" id="span-agree-plot"></div>
      <div class="legend" id="span-agree-legend"></div>
      <div class="kpis" id="span-agree-kpis"></div>
    </section>
    <section id="span-agree-mae-chart" class="hero" hidden>
      <div class="hero-top">
        <div>
          <h2 id="span-agree-mae-title">Position MAE vs IgBLAST</h2>
          <p class="blurb" id="span-agree-mae-blurb">MAE of V/D/J start and end versus IgBLAST-aux (nt; lower is better). Empty predictions are skipped.</p>
        </div>
        <div class="panel-tools">
          <button type="button" class="link chart-svg" data-plot="span-agree-mae-plot" data-legend="span-agree-mae-legend" data-stem="span-mae-vs-igblast">Export SVG</button>
        </div>
      </div>
      <div class="chart" id="span-agree-mae-plot"></div>
      <div class="legend" id="span-agree-mae-legend"></div>
      <div class="kpis" id="span-agree-mae-kpis"></div>
    </section>
    <section id="region-agree-chart" class="hero" hidden>
      <div class="hero-top">
        <div>
          <h2 id="region-agree-title">FWR/CDR agreement vs IgBLAST</h2>
          <p class="blurb" id="region-agree-blurb">Exact IMGT FWR/CDR interval match versus IgBLAST-aux (simulators do not ship gold region coordinates).</p>
        </div>
        <div class="panel-tools">
          <button type="button" class="link chart-svg" data-plot="region-agree-plot" data-legend="region-agree-legend" data-stem="region-vs-igblast">Export SVG</button>
        </div>
      </div>
      <div class="chart" id="region-agree-plot"></div>
      <div class="legend" id="region-agree-legend"></div>
      <div class="kpis" id="region-agree-kpis"></div>
    </section>
    <section id="region-mae-chart" class="hero" hidden>
      <div class="hero-top">
        <div>
          <h2 id="region-mae-title">FWR/CDR MAE vs IgBLAST</h2>
          <p class="blurb" id="region-mae-blurb">MAE of FWR/CDR start and end versus IgBLAST-aux (nt; lower is better). Near misses (e.g. off by 3) stay visible unlike exact match.</p>
        </div>
        <div class="panel-tools">
          <button type="button" class="link chart-svg" data-plot="region-mae-plot" data-legend="region-mae-legend" data-stem="region-mae-vs-igblast">Export SVG</button>
        </div>
      </div>
      <div class="chart" id="region-mae-plot"></div>
      <div class="legend" id="region-mae-legend"></div>
      <div class="kpis" id="region-mae-kpis"></div>
    </section>
    <section id="miss-call-chart" class="hero" hidden>
      <div class="hero-top">
        <div>
          <h2>Missing and extra allele calls vs sim</h2>
          <p class="blurb">
            <strong>Missed</strong> (top chart): sim named a V/D/J allele, the tool left that locus empty.
            <strong>Extra</strong> (bottom): sim left it empty, the tool named something.
            Hollow bars = how often sim itself has no call (extra-call denominator).
            Each missed bar is split against the <em>best tool on that locus</em> (whichever shown tool has the fewest misses):
            dark = both empty;
            mid = this tool empty, best tool called an allele that is not sim’s;
            bright cap = this tool empty, best tool matches sim (a unique miss).
            Click a missed bar for sim segment lengths; FASTA is unique misses only (or all misses when you click the best tool). Drag or Shift-click a length range.
          </p>
        </div>
        <div class="panel-tools">
          <button type="button" class="link chart-svg" data-plot="miss-call-plot" data-legend="miss-call-stack-legend" data-stem="miss-call">Export SVG</button>
          <button type="button" class="link chart-svg" data-plot="miss-call-extra-plot" data-legend="miss-call-legend" data-stem="extra-call">Export SVG</button>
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
          <h2>Runtime and throughput</h2>
          <p class="blurb" id="timing-blurb">Wall-clock seconds and reads per second for the scored annotate pass.</p>
        </div>
        <div class="panel-tools">
          <button type="button" class="link chart-svg" data-plot="timing-plot" data-legend="timing-legend" data-stem="timing">Export time SVG</button>
          <button type="button" class="link chart-svg" data-plot="timing-rate-plot" data-legend="timing-legend" data-stem="throughput">Export reads/s SVG</button>
        </div>
      </div>
      <div class="kpis" id="timing-kpis"></div>
      <div class="speed-grid">
        <div>
          <div class="lab">wall-clock time</div>
          <div class="chart" id="timing-plot"></div>
        </div>
        <div>
          <div class="lab">reads per second</div>
          <div class="chart" id="timing-rate-plot"></div>
        </div>
      </div>
      <div class="legend" id="timing-legend"></div>
    </section>
    <section id="curves-section" class="hero" hidden>
      <div class="hero-top">
        <div>
          <h2>Sensitivity curves</h2>
          <p class="blurb">One knob at a time, same three methods. Allele accuracy is the mean per-read score: both empty scores 1, a call on either side only scores 0, and a matching allele among several calls scores 1/n.</p>
        </div>
      </div>
      <div id="curves-host"></div>
    </section>
    <section id="miss-span-chart" class="hero" hidden>
      <div class="hero-top">
        <div>
          <h2>Missed spans vs sim</h2>
          <p class="blurb">Empty predicted interval when sim has that locus. Missing start and missing end are the same empty span (no <code>sequence_start</code>/<code>end</code>). Percent of sim-present reads.</p>
        </div>
        <div class="panel-tools">
          <button type="button" class="link chart-svg" data-plot="miss-span-plot" data-legend="miss-span-legend" data-stem="miss-span">Export SVG</button>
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
          <p class="blurb">V/D/J and start/end switch this whole section. The heatmap is the same scored reads: each off-diagonal cell is how often the row is closer to sim than the column on that edge (exact is closest). Click a hot cell for offset histograms. Alignments are computed in WASM from AIRR + germline — they are not stored in the report. Diagonal is exact vs sim and is not clickable.</p>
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
            <button type="button" data-kind="end" aria-pressed="false">end</button>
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
            <span><i class="b-trim">-</i>outside this row's start–end</span>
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
  return rows.map((r) => ({
    ...r,
    ref: isSimRef(r.ref) ? "sim" : r.ref,
    metric: r.metric === "span_stop" ? "span_end" : r.metric,
  }));
}

function panelRank(label: string): number {
  if (/igm/i.test(label)) return 0;
  if (/igg/i.test(label)) return 1;
  return 2;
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
  const allTools = report.tools.length ? report.tools : unique(metrics.map((r) => r.pred));
  const colors = colorMap(allTools);
  let tools = allTools.slice();
  let curveSpecs = parseCurves(report.curves);
  let curvesFetched = curveSpecs.length > 0;
  let curveLocus: "v" | "d" | "j" = "d";
  const headlineRows = metrics.filter((r) => r.metric === "allele" && r.ref === "sim");
  // Prefer panel meta: Real AIRR with use_gold=false must never enter accuracy charts,
  // even if an older run wrongly wrote ref=sim rows against empty sequence-only gold.
  const hasSim = (panel: string) => {
    const meta = report.panels[panel];
    if (meta && meta.has_gold === false) return false;
    return metrics.some((r) => r.panel === panel && r.ref === "sim");
  };
  /** True when the panel simulated / scored a constant region (C stubs present). */
  const panelHasC = (panel: string) => {
    const meta = report.panels[panel];
    if (typeof meta?.constant_alleles === "number" && meta.constant_alleles > 0) return true;
    return metrics.some((r) => r.panel === panel && typeof r.c_n === "number" && r.c_n > 0);
  };
  const anyPanelHasC = (which: string[]) => which.some((p) => panelHasC(p));
  const agreementRef = (panel: string): string | null => {
    const rows = metrics.filter((r) => r.panel === panel && r.metric === "allele" && r.ref !== "sim");
    if (!rows.length) return null;
    const prefer = allTools.find((t) => t.startsWith("igblast"));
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
    const la = panelLabel(report, a);
    const lb = panelLabel(report, b);
    const ra = panelRank(la);
    const rb = panelRank(lb);
    if (ra !== rb) return ra - rb;
    return la.localeCompare(lb);
  });

  // Accuracy charts only use panels with sim gold. Agreement-only panels (e.g. Real
  // rhesus AIRR) stay available for timing + tool↔IgBLAST agreement.
  const simPanels = panels.filter((p) => hasSim(p));
  let chartPanels = (simPanels.length ? simPanels : panels).slice();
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

  if (panels.length || allTools.length) {
    $(host, "panel-pick").hidden = false;
    const panelBox = $(host, "panel-list");
    for (const p of panels) {
      const lab = document.createElement("label");
      const box = document.createElement("input");
      box.type = "checkbox";
      box.value = p;
      box.checked = chartPanels.includes(p);
      const name = document.createElement("span");
      const base = panelLabel(report, p);
      name.textContent = hasSim(p) ? base : `${base} · agreement`;
      name.title = hasSim(p)
        ? p
        : `${p} — no sim gold; tool↔IgBLAST agreement and timing only`;
      lab.append(box, name);
      box.addEventListener("change", () => applyPanelPick());
      panelBox.appendChild(lab);
    }
    const panelsAll = $(host, "panels-all");
    if (panels.length < 2) panelsAll.hidden = true;
    else panelsAll.addEventListener("click", () => {
      panelBox.querySelectorAll("input[type=checkbox]").forEach((el) => {
        (el as HTMLInputElement).checked = true;
      });
      applyPanelPick();
    });
    const methodBox = $(host, "method-pick");
    for (const t of allTools) {
      const lab = document.createElement("label");
      const box = document.createElement("input");
      box.type = "checkbox";
      box.value = t;
      box.checked = true;
      const dot = document.createElement("i");
      dot.style.background = colors[t] ?? "#00CC96";
      const name = document.createElement("span");
      name.textContent = t;
      lab.append(box, dot, name);
      box.addEventListener("change", () => applyMethodPick());
      methodBox.appendChild(lab);
    }
    const allBtn = $(host, "methods-all");
    if (allTools.length < 2) allBtn.hidden = true;
    else allBtn.addEventListener("click", () => {
      methodBox.querySelectorAll("input[type=checkbox]").forEach((el) => {
        (el as HTMLInputElement).checked = true;
      });
      applyMethodPick();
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
      const legendId = btn.getAttribute("data-legend") || plotId.replace(/-plot$/, "-legend");
      const legend = legendItemsFrom(host.querySelector(`#${legendId}`));
      const tag = fileTag(`${report.suite || "igbench"}_${panelFileTag()}_${stem}_${methodFileTag()}`);
      downloadSvg(`${tag}.svg`, svg, legend);
    });
  });
  const metricCols = ["panel", "pred", "ref", "metric", "species", "v", "d", "j", "c", "n", "v_n", "d_n", "j_n", "c_n"];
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
  const cmdBtn = host.querySelector("#dl-commands");
  if (cmdBtn) {
    cmdBtn.addEventListener("click", () => {
      const local = () => {
        const md = formatCommandsMarkdown(report.tool_commands ?? []);
        downloadText("commands.md", md);
      };
      if (!access) {
        local();
        return;
      }
      void access.readBytes("commands.md").then((b) => downloadBytes("commands.md", b), local);
    });
  }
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

  function methodFileTag(): string {
    if (!tools.length || tools.length === allTools.length) return "all";
    return tools.join("_");
  }

  function panelFileTag(): string {
    if (!chartPanels.length || chartPanels.length === panels.length) {
      return chartPanels.length > 1 ? "panels" : (panelLabel(report, airrPanel()) || "panel");
    }
    return chartPanels.map((p) => panelLabel(report, p)).join("_");
  }

  function airrPanel(): string {
    return chartPanels[0] || "";
  }

  function panelPhraseFor(ids: readonly string[]): string {
    if (!ids.length) return "";
    const labs = ids.map((p) => panelLabel(report, p));
    if (labs.length === 1) {
      const p = ids[0]!;
      return labs[0] && labs[0] !== p ? ` on ${labs[0]}` : "";
    }
    return ` on ${labs.join(", ")}`;
  }

  function panelTint(color: string, i: number, n: number): string {
    if (n <= 1) return color;
    if (n === 2) return i === 0 ? mixHex(color, 0, 0.18) : mixHex(color, 255, 0.32);
    return mixHex(color, 255, Math.min(0.5, i * (0.5 / Math.max(n - 1, 1))));
  }

  function toolPanelSeries(predTools: string[], which: string[]): { tool: string; panel: string; name: string; color: string }[] {
    const n = which.length;
    const out: { tool: string; panel: string; name: string; color: string }[] = [];
    for (const tool of predTools) {
      which.forEach((panel, i) => {
        out.push({
          tool,
          panel,
          name: n > 1 ? `${tool} · ${panelLabel(report, panel)}` : tool,
          color: panelTint(colors[tool] ?? "#00CC96", i, n),
        });
      });
    }
    return out;
  }

  function applyPanelPick(): void {
    const boxes = [...$(host, "panel-list").querySelectorAll("input[type=checkbox]")] as HTMLInputElement[];
    const prevAirr = airrPanel();
    const checked = boxes.filter((b) => b.checked).map((b) => b.value);
    const next = panels.filter((p) => checked.includes(p));
    if (!next.length) {
      const keep = chartPanels[0] ?? panels[0];
      boxes.forEach((b) => {
        b.checked = b.value === keep;
      });
      chartPanels = keep ? [keep] : [];
    } else {
      chartPanels = next;
    }
    const airrChanged = airrPanel() !== prevAirr;
    if (airrChanged) {
      clearSpanPair();
      missLenTool = missLenLoc = missLenLo = missLenHi = null;
      reads = null;
      void refresh();
      return;
    }
    redrawVisible();
  }

  function applyMethodPick(): void {
    const boxes = [...$(host, "method-pick").querySelectorAll("input[type=checkbox]")] as HTMLInputElement[];
    const checked = boxes.filter((b) => b.checked).map((b) => b.value);
    const next = allTools.filter((t) => checked.includes(t));
    if (!next.length) {
      const keep = tools[0] ?? allTools[0];
      boxes.forEach((b) => {
        b.checked = b.value === keep;
      });
      tools = keep ? [keep] : [];
    } else {
      tools = next;
    }
    if (missLenTool && !tools.includes(missLenTool)) {
      missLenTool = missLenLoc = missLenLo = missLenHi = null;
    }
    if ((spanWinner && !tools.includes(spanWinner)) || (spanLoser && !tools.includes(spanLoser))) {
      clearSpanPair();
    }
    redrawVisible();
  }

  function formatCommandsMarkdown(cmds: ToolCommand[]): string {
    const lines: string[] = ["# Tool commands (exact options used in this run)", ""];
    for (const r of cmds) {
      lines.push(`## ${r.name}`, "");
      if (r.threads != null) lines.push(`threads: ${r.threads}`, "");
      if (r.notes) lines.push(r.notes, "");
      if (r.prep?.length) {
        lines.push("### Prep (untimed)", "```bash", ...r.prep, "```", "");
      }
      lines.push("### Timed", "```bash", ...(r.timed ?? []), "```", "");
      if (r.post?.length) {
        lines.push("### Post (outside timed window unless noted)", "```bash", ...r.post, "```", "");
      }
      if (r.script) {
        lines.push("### Full script", "```bash", r.script, "```", "");
      }
    }
    return lines.join("\n");
  }

  function renderCommands(): void {
    const section = host.querySelector("#commands-section") as HTMLElement | null;
    const list = host.querySelector("#commands-list") as HTMLElement | null;
    if (!section || !list) return;
    const cmds = (report.tool_commands ?? []).filter((c) => tools.includes(c.name));
    if (!cmds.length) {
      section.hidden = true;
      return;
    }
    section.hidden = false;
    list.replaceChildren();
    for (const r of cmds) {
      const block = document.createElement("article");
      block.className = "cmd-block";
      const h = document.createElement("h3");
      h.textContent = r.name + (r.threads != null ? ` · ${r.threads} threads` : "");
      block.appendChild(h);
      if (r.notes) {
        const note = document.createElement("p");
        note.className = "blurb";
        note.textContent = r.notes;
        block.appendChild(note);
      }
      const addPre = (label: string, lines: string[] | undefined) => {
        if (!lines?.length) return;
        const lab = document.createElement("div");
        lab.className = "pick";
        lab.textContent = label;
        block.appendChild(lab);
        const pre = document.createElement("pre");
        pre.className = "cmd-pre";
        pre.textContent = lines.join("\n");
        block.appendChild(pre);
      };
      addPre("prep (untimed)", r.prep);
      addPre("timed", r.timed);
      addPre("post", r.post);
      const script = (r as ToolCommand & { script?: string }).script;
      if (script) addPre("full script", [script]);
      list.appendChild(block);
    }
  }

  function redrawVisible(): void {
    renderCommands();
    renderAlleleChart();
    renderAgreementCharts();
    renderTimingChart();
    renderCurves();
    renderHeadline();
    if (!reads) return;
    renderMissedCallChart();
    renderMissedSpanChart();
    renderCloserHeatmap();
    showSpanSamples();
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

  function rowsForPanels<T extends { panel: string }>(rows: T[]): T[] {
    const set = new Set(chartPanels);
    return rows.filter((r) => set.has(r.panel));
  }

  async function refreshSimDownload() {
    const meta = report.panels[airrPanel()] ?? {};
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

  function simChartPanels(): string[] {
    return chartPanels.filter((p) => hasSim(p));
  }

  function renderAlleleChart() {
    const which = simChartPanels();
    const rows = headlineRows.filter((r) => which.includes(r.panel));
    const nVals = unique(rows.map((r) => r.n).filter((v): v is number => typeof v === "number"));
    const labs = which.map((p) => panelLabel(report, p));
    $(host, "allele-title").textContent =
      "Allele accuracy vs sim" + (labs.length ? ` — ${labs.join(", ")}` : "");
    $(host, "allele-blurb").textContent =
      "Mean 1/n allele score × 100" +
      panelPhraseFor(which) +
      (nVals.length === 1 ? `. n = ${nVals[0]} reads` : "") +
      " (empty vs empty = correct; a call vs sim no-call = wrong)." +
      (chartPanels.some((p) => !hasSim(p))
        ? " Agreement-only panels (no sim gold) are omitted here."
        : "");
    if (!rows.length) {
      $(host, "allele-chart").hidden = true;
      return;
    }
    $(host, "allele-chart").hidden = false;
    const groups: { key: "v" | "d" | "j" | "c"; label: string }[] = [
      { key: "v", label: "V allele" },
      { key: "d", label: "D allele" },
      { key: "j", label: "J allele" },
    ];
    if (anyPanelHasC(which)) groups.push({ key: "c", label: "C allele" });
    const specs = toolPanelSeries(tools, which);
    const series: BarSeries[] = specs.map((s) => {
      const row = rows.find((r) => r.pred === s.tool && r.panel === s.panel);
      return {
        name: s.name,
        color: s.color,
        values: groups.map((g) => {
          const v = row?.[g.key];
          return typeof v === "number" && Number.isFinite(v) ? v : null;
        }),
      };
    });
    const kpis = $(host, "allele-kpis");
    kpis.replaceChildren();
    specs.forEach((s, i) => {
      const v = series[i]?.values[0];
      if (v == null) return;
      const row = rows.find((r) => r.pred === s.tool && r.panel === s.panel);
      const nV = row && (row.v_n != null ? row.v_n : row.n);
      const nLab = nV ? ` · ${Math.round(v * nV)} / ${nV}` : "";
      kpis.appendChild(kpiEl(pct(v), `${s.name} V${nLab}`));
    });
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
    const which = chartPanels.filter((p) => rows.some((r) => r.panel === p));
    if (!rows.length || !predTools.length || !which.length) {
      section.hidden = true;
      return;
    }
    section.hidden = false;
    $(host, titleId).textContent = title;
    $(host, blurbId).textContent = blurb.replace("PANEL", panelPhraseFor(which));
    const groups: { key: "v" | "d" | "j" | "c"; label: string }[] = [
      { key: "v", label: "V" },
      { key: "d", label: "D" },
      { key: "j", label: "J" },
    ];
    if (anyPanelHasC(which)) groups.push({ key: "c", label: "C" });
    const specs = toolPanelSeries(predTools, which);
    const series: BarSeries[] = specs.map((s) => {
      const row = rows.find((r) => r.pred === s.tool && r.panel === s.panel);
      return {
        name: s.name,
        color: s.color,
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

  function spanEdgeOf(metric: string): "start" | "end" | null {
    if (metric === "span_start") return "start";
    if (metric === "span_end" || metric === "span_stop") return "end";
    return null;
  }

  function spanMaeEdgeOf(metric: string): "start" | "end" | null {
    if (metric === "span_start_mae") return "start";
    if (metric === "span_end_mae") return "end";
    return null;
  }

  function renderSpanScoreChart(sectionId: string, plotId: string, legendId: string,
                                kpisId: string, titleId: string, blurbId: string,
                                title: string, blurb: string,
                                keep: (r: MetricRow) => boolean,
                                vsSim = false): void {
    const section = $(host, sectionId);
    const candidate = vsSim ? simChartPanels() : chartPanels;
    const rows = metrics.filter((r) => candidate.includes(r.panel) && keep(r) && spanEdgeOf(r.metric));
    const which = candidate.filter((p) => rows.some((r) => r.panel === p));
    const predTools = tools.filter((t) => rows.some((r) => r.pred === t && r.ref !== t));
    if (!rows.length || !predTools.length || !which.length) {
      section.hidden = true;
      return;
    }
    section.hidden = false;
    const labs = which.map((p) => panelLabel(report, p));
    $(host, titleId).textContent = title + (labs.length ? ` — ${labs.join(", ")}` : "");
    $(host, blurbId).textContent = blurb.replace("PANEL", panelPhraseFor(which)) +
      (vsSim && chartPanels.some((p) => !hasSim(p))
        ? " Agreement-only panels (no sim gold) are omitted here."
        : "");
    const loci: Array<"v" | "d" | "j" | "c"> = ["v", "d", "j"];
    if (anyPanelHasC(which)) loci.push("c");
    const groups: { loc: "v" | "d" | "j" | "c"; edge: "start" | "end"; label: string }[] = [];
    for (const loc of loci) {
      for (const edge of ["start", "end"] as const) {
        groups.push({ loc, edge, label: `${loc.toUpperCase()} ${edge}` });
      }
    }
    const specs = toolPanelSeries(predTools, which);
    const series: BarSeries[] = specs.map((s) => ({
      name: s.name,
      color: s.color,
      values: groups.map((g) => {
        const row = rows.find((r) => r.pred === s.tool && r.panel === s.panel && spanEdgeOf(r.metric) === g.edge && r.ref !== s.tool);
        const v = row?.[g.loc];
        return typeof v === "number" && Number.isFinite(v) ? v : null;
      }),
    }));
    const kpis = $(host, kpisId);
    kpis.replaceChildren();
    specs.forEach((s, i) => {
      const vStart = series[i]?.values[0];
      if (vStart == null) return;
      kpis.appendChild(kpiEl(pct(vStart), `${s.name} V start`));
    });
    $(host, plotId).replaceChildren(groupedBars(groups.map((g) => g.label), series, {
      yMax: 1,
      yTitle: "accuracy",
      xTitle: "locus · edge",
      tickFmt: (v) => `${Math.round(v * 100)}%`,
      barFmt: (v) => `${(v * 100).toFixed(1)}%`,
    }));
    fillLegend($(host, legendId), series);
  }

  function renderSpanMaeChart(sectionId: string, plotId: string, legendId: string,
                              kpisId: string, titleId: string, blurbId: string,
                              title: string, blurb: string,
                              keep: (r: MetricRow) => boolean,
                              vsSim = false): void {
    const section = $(host, sectionId);
    const candidate = vsSim ? simChartPanels() : chartPanels;
    const rows = metrics.filter((r) => candidate.includes(r.panel) && keep(r) && spanMaeEdgeOf(r.metric));
    const which = candidate.filter((p) => rows.some((r) => r.panel === p));
    const predTools = tools.filter((t) => rows.some((r) => r.pred === t && r.ref !== t));
    if (!rows.length || !predTools.length || !which.length) {
      section.hidden = true;
      return;
    }
    section.hidden = false;
    const labs = which.map((p) => panelLabel(report, p));
    const refs = unique(which.map((p) => agreementRef(p)).filter((r): r is string => !!r));
    const refLab = vsSim ? "sim" : (refs.length === 1 ? refs[0]! : refs.join("/") || "ref");
    $(host, titleId).textContent = title + (labs.length ? ` — ${labs.join(", ")}` : "");
    $(host, blurbId).textContent = blurb.replace("PANEL", panelPhraseFor(which)) +
      (vsSim && chartPanels.some((p) => !hasSim(p))
        ? " Agreement-only panels (no sim gold) are omitted here."
        : "");
    const loci: Array<"v" | "d" | "j" | "c"> = ["v", "d", "j"];
    if (anyPanelHasC(which)) loci.push("c");
    const groups: { loc: "v" | "d" | "j" | "c"; edge: "start" | "end"; label: string }[] = [];
    for (const loc of loci) {
      for (const edge of ["start", "end"] as const) {
        groups.push({ loc, edge, label: `${loc.toUpperCase()} ${edge}` });
      }
    }
    const specs = toolPanelSeries(predTools, which);
    const series: BarSeries[] = specs.map((s) => ({
      name: s.name,
      color: s.color,
      values: groups.map((g) => {
        const row = rows.find((r) => r.pred === s.tool && r.panel === s.panel && spanMaeEdgeOf(r.metric) === g.edge && r.ref !== s.tool);
        const v = row?.[g.loc];
        return typeof v === "number" && Number.isFinite(v) ? v : null;
      }),
    }));
    let yMax = 1;
    for (const s of series) {
      for (const v of s.values) {
        if (v != null && v > yMax) yMax = v;
      }
    }
    yMax = Math.max(1, Math.ceil(yMax));
    const kpis = $(host, kpisId);
    kpis.replaceChildren();
    specs.forEach((s, i) => {
      const vStart = series[i]?.values[0];
      if (vStart == null) return;
      kpis.appendChild(kpiEl(`${vStart.toFixed(2)} nt`, `${s.name} V start`));
    });
    $(host, plotId).replaceChildren(groupedBars(groups.map((g) => g.label), series, {
      yMax,
      yTitle: `MAE (nt) vs ${refLab}`,
      xTitle: "locus · edge",
      tickFmt: (v) => `${v}`,
      barFmt: (v) => `${v.toFixed(2)}`,
    }));
    fillLegend($(host, legendId), series);
  }

  function regionAgreeRows(metricName: string): MetricRow[] {
    const agreePanels = chartPanels.filter((p) => agreementRef(p));
    return metrics.filter((r) => {
      const ref = agreementRef(r.panel);
      return !!ref && r.ref === ref && r.metric === metricName && agreePanels.includes(r.panel);
    });
  }

  function renderRegionAgreeChart(): void {
    const section = $(host, "region-agree-chart");
    const regionKeys = ["fwr1", "cdr1", "fwr2", "cdr2", "fwr3", "cdr3", "fwr4"] as const;
    const rows = regionAgreeRows("region_exact");
    const which = chartPanels.filter((p) => rows.some((r) => r.panel === p));
    const predTools = tools.filter((t) => rows.some((r) => r.pred === t && r.ref !== t));
    if (!rows.length || !predTools.length || !which.length) {
      section.hidden = true;
      return;
    }
    section.hidden = false;
    const refs = unique(which.map((p) => agreementRef(p)).filter((r): r is string => !!r));
    const refLab = refs.length === 1 ? refs[0]! : refs.join("/");
    const labs = which.map((p) => panelLabel(report, p));
    $(host, "region-agree-title").textContent =
      `FWR/CDR agreement vs ${refLab}` + (labs.length ? ` — ${labs.join(", ")}` : "");
    $(host, "region-agree-blurb").textContent =
      `Exact IMGT FWR/CDR interval match versus ${refLab}` +
      panelPhraseFor(which) +
      ". Simulators do not provide gold region coordinates, so IgBLAST-aux is the reference.";
    const specs = toolPanelSeries(predTools, which);
    const series: BarSeries[] = specs.map((s) => {
      const row = rows.find((r) => r.pred === s.tool && r.panel === s.panel);
      return {
        name: s.name,
        color: s.color,
        values: regionKeys.map((k) => {
          const v = row?.[k];
          return typeof v === "number" && Number.isFinite(v) ? v : null;
        }),
      };
    });
    const kpis = $(host, "region-agree-kpis");
    kpis.replaceChildren();
    specs.forEach((s, i) => {
      const v = series[i]?.values[5]; // CDR3
      if (v == null) return;
      kpis.appendChild(kpiEl(pct(v), `${s.name} CDR3`));
    });
    $(host, "region-agree-plot").replaceChildren(groupedBars(
      ["FWR1", "CDR1", "FWR2", "CDR2", "FWR3", "CDR3", "FWR4"],
      series,
      {
        yMax: 1,
        yTitle: `exact match vs ${refLab}`,
        xTitle: "region",
        tickFmt: (v) => `${Math.round(v * 100)}%`,
        barFmt: (v) => `${(v * 100).toFixed(1)}%`,
      },
    ));
    fillLegend($(host, "region-agree-legend"), series);
  }

  function renderRegionMaeChart(): void {
    const section = $(host, "region-mae-chart");
    const regionKeys = ["fwr1", "cdr1", "fwr2", "cdr2", "fwr3", "cdr3", "fwr4"] as const;
    const rows = regionAgreeRows("region_mae");
    const which = chartPanels.filter((p) => rows.some((r) => r.panel === p));
    const predTools = tools.filter((t) => rows.some((r) => r.pred === t && r.ref !== t));
    if (!rows.length || !predTools.length || !which.length) {
      section.hidden = true;
      return;
    }
    section.hidden = false;
    const refs = unique(which.map((p) => agreementRef(p)).filter((r): r is string => !!r));
    const refLab = refs.length === 1 ? refs[0]! : refs.join("/");
    const labs = which.map((p) => panelLabel(report, p));
    $(host, "region-mae-title").textContent =
      `FWR/CDR MAE vs ${refLab}` + (labs.length ? ` — ${labs.join(", ")}` : "");
    $(host, "region-mae-blurb").textContent =
      `MAE of FWR/CDR start and end (nt) versus ${refLab}` +
      panelPhraseFor(which) +
      ". Lower is better; empty predictions are skipped.";
    const specs = toolPanelSeries(predTools, which);
    const series: BarSeries[] = specs.map((s) => {
      const row = rows.find((r) => r.pred === s.tool && r.panel === s.panel);
      return {
        name: s.name,
        color: s.color,
        values: regionKeys.map((k) => {
          const v = row?.[k];
          return typeof v === "number" && Number.isFinite(v) ? v : null;
        }),
      };
    });
    let yMax = 1;
    for (const s of series) {
      for (const v of s.values) {
        if (v != null && v > yMax) yMax = v;
      }
    }
    yMax = Math.max(1, Math.ceil(yMax));
    const kpis = $(host, "region-mae-kpis");
    kpis.replaceChildren();
    specs.forEach((s, i) => {
      const v = series[i]?.values[5]; // CDR3
      if (v == null) return;
      kpis.appendChild(kpiEl(`${v.toFixed(2)} nt`, `${s.name} CDR3`));
    });
    $(host, "region-mae-plot").replaceChildren(groupedBars(
      ["FWR1", "CDR1", "FWR2", "CDR2", "FWR3", "CDR3", "FWR4"],
      series,
      {
        yMax,
        yTitle: `MAE (nt) vs ${refLab}`,
        xTitle: "region",
        tickFmt: (v) => `${v}`,
        barFmt: (v) => `${v.toFixed(2)}`,
      },
    ));
    fillLegend($(host, "region-mae-legend"), series);
  }

  function renderAgreementCharts(): void {
    const agreePanels = chartPanels.filter((p) => agreementRef(p));
    if (!agreePanels.length) {
      $(host, "agree-chart").hidden = true;
      $(host, "span-agree-chart").hidden = true;
      $(host, "span-agree-mae-chart").hidden = true;
      $(host, "region-agree-chart").hidden = true;
      $(host, "region-mae-chart").hidden = true;
    } else {
      const refs = unique(agreePanels.map((p) => agreementRef(p)).filter((r): r is string => !!r));
      const refLab = refs.length === 1 ? refs[0]! : refs.join("/");
      const alleleRows = metrics.filter((r) => {
        const ref = agreementRef(r.panel);
        return !!ref && r.ref === ref && r.metric === "allele" && agreePanels.includes(r.panel);
      });
      const predTools = tools.filter((t) => alleleRows.some((r) => r.pred === t && r.ref !== t));
      const agreeLabs = agreePanels.map((p) => panelLabel(report, p));
      renderLocusScoreChart(
        "agree-chart", "agree-plot", "agree-legend", "agree-kpis", "agree-title", "agree-blurb",
        `Allele agreement vs ${refLab}` + (agreeLabs.length ? ` — ${agreeLabs.join(", ")}` : ""),
        `Mean 1/n allele score × 100 versus ${refLab}PANEL. Same metric as vs sim; there is no sim truth on real libraries.`,
        `agreement vs ${refLab}`,
        alleleRows, predTools, "V",
      );
      renderSpanScoreChart(
        "span-agree-chart", "span-agree-plot", "span-agree-legend", "span-agree-kpis",
        "span-agree-title", "span-agree-blurb",
        `Position agreement vs ${refLab}`,
        `Span start and end versus ${refLab}PANEL.`,
        (r) => {
          const ref = agreementRef(r.panel);
          return !!ref && r.ref === ref;
        },
        false,
      );
      renderSpanMaeChart(
        "span-agree-mae-chart", "span-agree-mae-plot", "span-agree-mae-legend", "span-agree-mae-kpis",
        "span-agree-mae-title", "span-agree-mae-blurb",
        `Position MAE vs ${refLab}`,
        `MAE of span start and end versus ${refLab}PANEL (nt; lower is better).`,
        (r) => {
          const ref = agreementRef(r.panel);
          return !!ref && r.ref === ref;
        },
        false,
      );
      renderRegionAgreeChart();
      renderRegionMaeChart();
    }
    if (!simChartPanels().length) {
      $(host, "span-score-chart").hidden = true;
      $(host, "span-mae-chart").hidden = true;
      return;
    }
    renderSpanScoreChart(
      "span-score-chart", "span-score-plot", "span-score-legend", "span-score-kpis",
      "span-score-title", "span-score-blurb",
      "Position accuracy vs sim",
      `Start and end of each V/D/J interval vs simPANEL. Empty sim spans are skipped.`,
      (r) => r.ref === "sim",
      true,
    );
    renderSpanMaeChart(
      "span-mae-chart", "span-mae-plot", "span-mae-legend", "span-mae-kpis",
      "span-mae-title", "span-mae-blurb",
      "Position MAE vs sim",
      `MAE of V/D/J start and end versus simPANEL (nt; lower is better). Empty predictions are skipped.`,
      (r) => r.ref === "sim",
      true,
    );
  }

  function renderTimingChart() {
    const rows = rowsForPanels(timing);
    const which = chartPanels.filter((p) => rows.some((r) => r.panel === p));
    const specs = toolPanelSeries(tools, which.length ? which : chartPanels);
    const stats = specs.map((s) => {
      let wall = 0;
      let n = 0;
      let hasWall = false;
      for (const r of rows.filter((x) => x.tool === s.tool && x.panel === s.panel)) {
        if (typeof r.wall_s === "number" && Number.isFinite(r.wall_s)) {
          wall += r.wall_s;
          hasWall = true;
        }
        if (typeof r.n_sequences === "number" && Number.isFinite(r.n_sequences)) n += r.n_sequences;
      }
      const rate = hasWall && wall > 0 && n > 0 ? n / wall : null;
      return { ...s, wall: hasWall ? wall : null, rate };
    });
    const walls = stats.map((s) => s.wall);
    const rates = stats.map((s) => s.rate);
    const presentWall = walls.filter((v): v is number => v != null);
    const presentRate = rates.filter((v): v is number => v != null && Number.isFinite(v));
    if (!presentWall.length && !presentRate.length) {
      $(host, "timing-chart").hidden = true;
      return;
    }
    $(host, "timing-chart").hidden = false;
    $(host, "timing-blurb").textContent =
      "Wall-clock seconds and reads per second for the scored annotate pass" + panelPhraseFor(which) + ".";
    const kpis = $(host, "timing-kpis");
    kpis.replaceChildren();
    if (presentWall.length) {
      const slow = Math.max(...presentWall);
      const fast = Math.min(...presentWall);
      kpis.appendChild(kpiEl(fmtSec(slow), `${stats[walls.indexOf(slow)]?.name ?? ""} · time`));
      kpis.appendChild(kpiEl(fmtSec(fast), `Fastest · ${stats[walls.indexOf(fast)]?.name ?? ""}`, true));
      if (fast > 0 && slow > fast) kpis.appendChild(kpiEl(`${(slow / fast).toFixed(1)}×`, "slowest / fastest"));
    }
    if (presentRate.length) {
      const hi = Math.max(...presentRate);
      const lo = Math.min(...presentRate);
      kpis.appendChild(kpiEl(fmtRate(hi), `${stats[rates.indexOf(hi)]?.name ?? ""} · reads/s`, true));
      if (hi > lo) kpis.appendChild(kpiEl(fmtRate(lo), `${stats[rates.indexOf(lo)]?.name ?? ""} · reads/s`));
    }
    const timePlot = $(host, "timing-plot");
    const ratePlot = $(host, "timing-rate-plot");
    const groupLabels = which.length > 1 ? specs.map((s) => s.name) : tools;
    const wallValues = which.length > 1 ? walls : tools.map((t) => stats.find((s) => s.tool === t)?.wall ?? null);
    const rateValues = which.length > 1 ? rates : tools.map((t) => stats.find((s) => s.tool === t)?.rate ?? null);
    const barColors = which.length > 1 ? specs.map((s) => s.color) : tools.map((t) => colors[t]);
    if (presentWall.length) {
      const slow = Math.max(...presentWall);
      timePlot.replaceChildren(groupedBars(groupLabels, [{
        name: "seconds",
        color: "#a1a1aa",
        colors: barColors,
        values: wallValues,
      }], {
        yMax: niceMax(slow),
        yTitle: "wall-clock time",
        xTitle: which.length > 1 ? "tool · panel" : "tool",
        tickFmt: (v) => fmtSec(v),
        barFmt: (v) => fmtSec(v),
      }));
    } else {
      timePlot.replaceChildren();
    }
    if (presentRate.length) {
      const hi = Math.max(...presentRate);
      ratePlot.replaceChildren(groupedBars(groupLabels, [{
        name: "reads/s",
        color: "#a1a1aa",
        colors: barColors,
        values: rateValues,
      }], {
        yMax: niceMax(hi),
        yTitle: "reads per second",
        xTitle: which.length > 1 ? "tool · panel" : "tool",
        tickFmt: (v) => fmtRate(v),
        barFmt: (v) => fmtRate(v),
      }));
    } else {
      ratePlot.replaceChildren();
    }
    fillLegend($(host, "timing-legend"),
      which.length > 1
        ? specs.map((s) => ({ name: s.name, color: s.color }))
        : tools.map((t) => ({ name: t, color: colors[t] ?? "#a1a1aa" })));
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
      kpis.appendChild(kpiEl(dRef, "best on D · fewest empty calls"));
      for (const t of present) {
        if (t === dRef) continue;
        const split = splitMissVsRef(reads.gold, reads.preds, t, "d", dRef);
        const nMiss = split.shared + split.refWrong + split.refCorrect;
        kpis.appendChild(kpiEl(
          String(split.refCorrect),
          `${t} empty D · ${dRef} matched sim · ${split.refCorrect} / ${nMiss}`,
        ));
        kpis.appendChild(kpiEl(
          String(split.refWrong),
          `${t} empty D · ${dRef} called ≠ sim`,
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
        stacked.push({ name: `${tool} · both empty`, stack: tool, color: col, values: sharedVals });
        stacked.push({
          name: `${tool} · best tool called ≠ sim`,
          stack: tool,
          color: mixHex(col, 255, 0.32),
          values: wrongVals,
        });
        stacked.push({
          name: `${tool} · best tool matched sim`,
          stack: tool,
          color: mixHex(col, 255, 0.62),
          values: correctVals,
          mark: true,
        });
      }
      fillLegend($(host, "miss-call-stack-legend"), [
        { name: "both empty (also missed by best tool)", color: "#3f3f46" },
        { name: "best tool called ≠ sim", color: "#a1a1aa" },
        { name: "best tool matched sim (unique miss)", color: "#e4e4e7" },
      ]);
      missPlot.replaceChildren(groupedBars(missGroups.map((g) => g.label), stacked, {
        yMax: missMax <= 0 ? 1 : niceMax(missMax),
        yTitle: "empty calls (sim had an allele)",
        xTitle: "dark = both empty · mid = best tool wrong · bright = best tool right · click for lengths",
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
      name: `${missLenTool} (best tool on this locus)`,
      stack: missLenTool,
      color: col,
      values: totals,
    }];
    wrap.hidden = false;
    lab.textContent = `${missLenTool} · empty ${missLenLoc.toUpperCase()} · sim segment length (nt) · ${rs.filter((r) => r.length > 0).length}` +
      ` with span / ${rs.length} empty` +
      (vsRef
        ? ` · ${nCorrect} recovered by ${ref} · ${nWrong} called ≠ sim by ${ref} · ${nShared} both empty · FASTA is unique empties (not also empty in ${ref})`
        : " · this is the best tool on this locus · FASTA is all of these empties") +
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
      xTitle: `sim ${missLenLoc.toUpperCase()} length (nt) · dark both empty · mid best wrong · bright best right · click or drag`,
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
    const kindLab = vsRef ? `unique vs ${ref}` : "all empties (best tool on this locus)";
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
      { loc: "v", label: "V end" },
      { loc: "d", label: "D start" },
      { loc: "d", label: "D end" },
      { loc: "j", label: "J start" },
      { loc: "j", label: "J end" },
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
      appendTh(hr, `${L} end`, true);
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
        const end = buildSpanCell(reads.gold, reads.preds, [tool], loc, "end");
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
        tr.appendChild(countCell(Math.round((end.closer.exact[0] ?? 0) * n), n));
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
    lab.textContent = `MSA · full query × full germline ${gl.name || r.gold_call || "—"} · tool rows clipped to each caller ${locus.toUpperCase()} start–end`;
    wrap.appendChild(lab);
    const pre = document.createElement("pre");
    pre.className = "aln";
    if (!wasm || !reads) {
      pre.textContent = "(no MSA)";
    } else {
      const g = reads.gold[r.index];
      const trims = [{ name: "sim", start: g ? locusSpan(g, locus).start : 0, end: g ? locusSpan(g, locus).end : -1, call: r.gold_call }];
      for (const t of tools) {
        const rec = reads.preds[t]?.[r.index];
        if (!rec) continue;
        const sp = locusSpan(rec, locus);
        trims.push({ name: t, start: sp.start, end: sp.end, call: locusCall(rec, locus) });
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
      { key: "c", label: "C", num: true, score: true },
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

  function curveValue(point: CurvePoint, spec: CurveSpec): number | null {
    if (spec.y_kind === "rate" || !curveHasLoci(spec)) return point.y;
    const raw = curveLocus === "v" ? point.v : curveLocus === "j" ? point.j : (point.d ?? point.y);
    return typeof raw === "number" && Number.isFinite(raw) ? raw : null;
  }

  function curveHasLoci(spec: CurveSpec): boolean {
    return spec.y_kind === "percent" && spec.panels.some((p) =>
      p.points.some((pt) => pt.v != null && pt.j != null));
  }

  function logBound(v: number, up: boolean): number {
    const exp = Math.floor(Math.log10(v));
    const base = 10 ** exp;
    const n = v / base;
    const steps = [1, 2, 5, 10];
    const pick = up
      ? (steps.find((s) => s >= n - 1e-9) ?? 10)
      : ([...steps].reverse().find((s) => s <= n + 1e-9) ?? 1);
    return pick * base;
  }

  function logDomain(values: number[]): { min: number; max: number } {
    const positive = values.filter((v) => v > 0);
    if (!positive.length) return { min: 1, max: 10 };
    const min = logBound(Math.min(...positive), false);
    let max = logBound(Math.max(...positive), true);
    if (!(max > min)) max = min * 10;
    return { min, max };
  }

  function percentDomain(values: number[]): { min: number; max: number } {
    const lo = Math.min(...values);
    let min = Math.floor((lo - 6) / 5) * 5;
    if (min < 0) min = 0;
    if (100 - min < 20) min = 80;
    return { min, max: 100 };
  }

  function renderCurves(): void {
    const section = $(host, "curves-section");
    const box = $(host, "curves-host");
    const visible = curveSpecs.filter((spec) =>
      spec.panels.some((p) => p.points.some((pt) => tools.includes(pt.tool) && curveValue(pt, spec) != null)));
    if (!visible.length) {
      section.hidden = true;
      box.replaceChildren();
      return;
    }
    section.hidden = false;
    box.replaceChildren();
    for (const spec of visible) {
      const block = document.createElement("div");
      block.className = "curve-block";
      const head = document.createElement("div");
      head.className = "hero-top";
      const titles = document.createElement("div");
      const h = document.createElement("h3");
      h.textContent = spec.title;
      const blurb = document.createElement("p");
      blurb.className = "blurb";
      blurb.textContent = spec.blurb;
      titles.append(h, blurb);
      head.appendChild(titles);
      block.appendChild(head);
      if (curveHasLoci(spec)) {
        const toggles = document.createElement("div");
        toggles.className = "toggles";
        toggles.setAttribute("role", "group");
        for (const locus of ["v", "d", "j"] as const) {
          const btn = document.createElement("button");
          btn.type = "button";
          btn.textContent = locus.toUpperCase();
          btn.setAttribute("aria-pressed", curveLocus === locus ? "true" : "false");
          btn.addEventListener("click", () => {
            curveLocus = locus;
            renderCurves();
          });
          toggles.appendChild(btn);
        }
        block.appendChild(toggles);
      }
      const yTitle = curveHasLoci(spec)
        ? `${curveLocus.toUpperCase()} allele accuracy (%)`
        : spec.y_label;
      const grid = document.createElement("div");
      grid.className = spec.panels.length > 1 ? "speed-grid" : "";
      const ys: number[] = [];
      for (const panel of spec.panels) {
        for (const pt of panel.points) {
          if (!tools.includes(pt.tool)) continue;
          const y = curveValue(pt, spec);
          if (y != null) ys.push(y);
        }
      }
      const domain = spec.y_kind === "percent" && ys.length
        ? percentDomain(ys)
        : spec.y_scale === "log"
          ? logDomain(ys)
          : { min: 0, max: niceMax(Math.max(...ys, 1) * 1.05) };
      const yFmt = (v: number) => spec.y_kind === "percent"
        ? `${Math.round(v)}%`
        : (v >= 1000 ? `${Math.round(v / 100) / 10}k` : String(Math.round(v)));
      for (const panel of spec.panels) {
        const cell = document.createElement("div");
        const labRow = document.createElement("div");
        labRow.className = "panel-tools";
        if (spec.panels.length > 1) {
          const lab = document.createElement("div");
          lab.className = "lab";
          lab.textContent = panel.label;
          labRow.appendChild(lab);
        }
        const exportBtn = document.createElement("button");
        exportBtn.type = "button";
        exportBtn.className = "link";
        exportBtn.textContent = "Export SVG";
        labRow.appendChild(exportBtn);
        cell.appendChild(labRow);
        const plot = document.createElement("div");
        plot.className = "chart";
        plot.id = `curve-${spec.id}-${panel.id}`;
        const byTool = new Map<string, LineSeries>();
        for (const tool of tools) {
          const pts = panel.points.filter((p) => p.tool === tool);
          if (!pts.length) continue;
          byTool.set(tool, {
            name: tool,
            color: colors[tool] ?? "#71717a",
            points: pts.map((p) => ({ x: p.x, y: curveValue(p, spec) })),
          });
        }
        const series = [...byTool.values()];
        const legend = document.createElement("div");
        legend.className = "legend";
        legend.id = `curve-${spec.id}-${panel.id}-legend`;
        if (series.length && ys.length) {
          plot.appendChild(lineChart(series, {
            xTitle: spec.x_label,
            yTitle,
            yMin: domain.min,
            yMax: domain.max,
            xScale: spec.x_scale ?? "linear",
            yScale: spec.y_scale ?? "linear",
            yFmt,
            tip: (name, x, y) => [
              [spec.x_label, Number.isInteger(x) ? String(x) : String(Math.round(x * 100) / 100)],
              [yTitle, spec.y_kind === "percent" ? `${y.toFixed(2)}%` : yFmt(y)],
              ["method", name],
            ],
          }));
          fillLegend(legend, series);
        }
        exportBtn.addEventListener("click", () => {
          const svg = plot.querySelector("svg");
          if (!(svg instanceof SVGSVGElement)) return;
          const locus = curveHasLoci(spec) ? `_${curveLocus}` : "";
          downloadSvg(
            `${fileTag(`${report.suite || "igbench"}_${spec.id}_${panel.id}${locus}`)}.svg`,
            svg,
            legendItemsFrom(legend),
          );
        });
        cell.append(plot, legend);
        grid.appendChild(cell);
      }
      block.appendChild(grid);
      box.appendChild(block);
    }
  }

  async function loadExtraCurves(): Promise<void> {
    if (curvesFetched || !access) return;
    curvesFetched = true;
    try {
      const raw = JSON.parse(await access.readText("curves.json")) as unknown;
      const payload = typeof raw === "object" && raw !== null && "curves" in raw
        ? (raw as { curves: unknown }).curves
        : raw;
      const parsed = parseCurves(payload);
      if (parsed.length) curveSpecs = parsed;
    } catch {
      /* curves.json is optional */
    }
  }

  async function refresh() {
    await loadExtraCurves();
    renderCommands();
    renderAlleleChart();
    renderAgreementCharts();
    renderTimingChart();
    renderCurves();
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
      const next = await loadPanelReads(access, report, airrPanel());
      if (gen !== loadGen) return;
      let refNote = "";
      if (next && !hasSim(airrPanel())) {
        const ref = agreementRef(airrPanel());
        if (ref && next.preds[ref]) {
          next.gold = next.preds[ref];
          refNote = `No sim on ${panelLabel(report, airrPanel())}. Miss bars, heatmap, offsets, and MSA use ${ref} as the reference.`;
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
