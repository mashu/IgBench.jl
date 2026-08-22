import { isRunReport, type RunReport } from "./types";
import { renderViewer } from "./viewer";

const root = document.querySelector("#app");
if (!(root instanceof HTMLElement)) throw new Error("missing #app");
const app: HTMLElement = root;

const params = new URLSearchParams(location.search);
const runUrl = params.get("run");

boot();

async function boot(): Promise<void> {
  if (runUrl) {
    await openUrl(runUrl);
    return;
  }
  if (location.hash === "#/demo") {
    await openDemo();
    return;
  }
  if (location.hash.startsWith("#/run")) {
    renderDrop(app);
    return;
  }
  renderLanding(app);
}

function renderLanding(host: Element): void {
  host.innerHTML = `
    <div class="page">
      <header class="mast">
        <p class="kicker">Julia harness · static viewer</p>
        <h1>IgBench</h1>
        <p class="lede">
          Compare V(D)J annotators on the same panels. The package writes a lean run
          directory. This page reads it. Sequences stay in AIRR; alignments are not
          precomputed.
        </p>
      </header>

      <section class="split">
        <article>
          <p class="idx">01</p>
          <h2>IgFormer, mid-train</h2>
          <p>
            Call <code>run_suite</code> with <code>DiagnosticMode</code>. You get
            <code>metrics.jsonl</code> tagged by step. No HTML, no gallery, no extra
            Julia UI dependency.
          </p>
        </article>
        <article>
          <p class="idx">02</p>
          <h2>Any other tool</h2>
          <p>
            Subtype <code>AbstractAnnotator</code> or wrap a CLI. Predictions are
            gzipped AIRR — the interchange other immunology tools already speak.
            Scores are JSON.
          </p>
        </article>
        <article>
          <p class="idx">03</p>
          <h2>Full report</h2>
          <p>
            <code>FullReportMode</code> writes compact <code>report.json</code>
            (tables, histograms) plus AIRR on disk. Open that JSON here. MSA is
            computed later from the reads, not stored twice.
          </p>
        </article>
      </section>

      <section class="open">
        <div>
          <h2>Open a run</h2>
          <p class="blurb">Drop <code>report.json</code> from a run directory, load the bundled demo, or pass <code>?run=https://…/report.json</code>.</p>
        </div>
        <div class="open-actions">
          <button type="button" class="btn" id="demo">View demo</button>
          <label class="btn ghost">
            Choose report.json
            <input id="file" type="file" accept="application/json,.json" hidden />
          </label>
        </div>
      </section>

      <p class="formats">
        JSON is for aggregates (random-access not required). Per-read data is
        <code>*.airr.tsv.gz</code>. Gzip is sequential; load one panel into memory
        (~20k rows) or use bgzip later. Do not store MSAs.
      </p>
    </div>
  `;
  host.querySelector("#demo")?.addEventListener("click", () => {
    void openDemo();
  });
  host.querySelector("#file")?.addEventListener("change", (ev) => {
    const input = ev.target as HTMLInputElement;
    const f = input.files?.[0];
    if (f) void openFile(f);
  });
}

function renderDrop(host: Element): void {
  host.innerHTML = `
    <div class="page compact">
      <p class="kicker"><a href="#/">IgBench</a></p>
      <h1>Open report.json</h1>
      <label class="drop" id="drop">
        <span>Drop a run’s report.json here</span>
        <input type="file" accept="application/json,.json" hidden />
      </label>
    </div>
  `;
  const drop = host.querySelector("#drop");
  const input = drop?.querySelector("input");
  drop?.addEventListener("click", () => input?.click());
  input?.addEventListener("change", () => {
    const f = input.files?.[0];
    if (f) void openFile(f);
  });
  drop?.addEventListener("dragover", (e) => {
    e.preventDefault();
    drop.classList.add("over");
  });
  drop?.addEventListener("dragleave", () => drop.classList.remove("over"));
  drop?.addEventListener("drop", (e) => {
    e.preventDefault();
    drop.classList.remove("over");
    const dt = (e as DragEvent).dataTransfer;
    const f = dt?.files[0];
    if (f) void openFile(f);
  });
}

async function openDemo(): Promise<void> {
  location.hash = "#/demo";
  const res = await fetch("./demo/report.json");
  if (!res.ok) throw new Error("demo report missing");
  showReport(await res.json());
}

async function openUrl(url: string): Promise<void> {
  const src = url.endsWith(".json") ? url : url.replace(/\/?$/, "/report.json");
  const res = await fetch(src);
  if (!res.ok) throw new Error(`could not fetch ${src}`);
  showReport(await res.json());
}

async function openFile(file: File): Promise<void> {
  const text = await file.text();
  showReport(JSON.parse(text) as unknown);
}

function showReport(raw: unknown): void {
  if (!isRunReport(raw)) {
    app.innerHTML = `<div class="page"><p class="lede">That file is not an IgBench report.json.</p></div>`;
    return;
  }
  document.title = `${raw.suite} — IgBench`;
  renderViewer(app as HTMLElement, raw as RunReport);
}

window.addEventListener("hashchange", () => {
  if (!location.hash || location.hash === "#/") renderLanding(app);
});
