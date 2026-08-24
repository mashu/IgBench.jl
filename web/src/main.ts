import { isRunReport } from "./types";
import { renderViewer } from "./viewer";
import { fromBaseUrl, fromFileList, type RunAccess } from "./run";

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
  renderLanding(app);
}

function renderLanding(host: Element): void {
  host.innerHTML = `
    <div class="page">
      <header>
        <div class="kicker">IgBench</div>
        <h1>Analyse a run</h1>
        <p class="lede">
          This page does not run IgBLAST, SWIG, or IgFormer. Those tools need
          germline databases and Julia. The website only <strong>reads a finished run</strong>
          and recomputes miss bars, offsets, and overlap MSA in WASM.
        </p>
      </header>

      <ol class="steps">
        <li>
          <div>
            <h2>Run the benchmark in Julia</h2>
            <p>
              <code>julia --project=. scripts/run_bench.jl --manifest examples/manifest_example.jl --mode full --out runs/full/demo</code>
              <br>Or from a library: <code>run_suite(suite; mode = FullReportMode(), store = DirectoryRunStore("runs/full/demo"))</code>
            </p>
          </div>
        </li>
        <li>
          <div>
            <h2>Open that directory here</h2>
            <p>
              Use <strong>Open run folder</strong> and pick <code>runs/full/demo</code>
              (the directory that contains <code>report.json</code>, <code>predictions/</code>,
              <code>simulations/</code>, <code>germline/</code>).
              Chrome/Edge support folder pickers; Safari may not.
            </p>
          </div>
        </li>
        <li>
          <div>
            <h2>Or serve it and pass ?run=</h2>
            <p>
              <code>IgBench.serve("runs/full/demo")</code> then open this viewer with
              <code>?run=http://127.0.0.1:8765/</code>.
              Same pattern for a run hosted on HTTP (GitHub Pages, lab server).
            </p>
          </div>
        </li>
      </ol>

      <div class="open-actions">
        <button type="button" class="btn solid" id="folder-btn">Open run folder</button>
        <input id="folder" type="file" webkitdirectory multiple hidden />
        <button type="button" class="btn" id="file-btn">Scores only (report.json)</button>
        <input id="file" type="file" accept="application/json,.json" hidden />
        <button type="button" class="btn" id="demo">Bundled scores demo</button>
      </div>
      <p class="warn">
        <strong>Scores-only</strong> <code>report.json</code> shows allele / timing tables.
        Miss histograms, length FASTA, heatmap, offset brush, and MSA need the full run folder
        (gzipped AIRR + copied germline).
      </p>
    </div>
  `;
  host.querySelector("#demo")?.addEventListener("click", () => {
    void openDemo();
  });
  const folderInput = host.querySelector("#folder") as HTMLInputElement | null;
  const fileInput = host.querySelector("#file") as HTMLInputElement | null;
  host.querySelector("#folder-btn")?.addEventListener("click", () => folderInput?.click());
  host.querySelector("#file-btn")?.addEventListener("click", () => fileInput?.click());
  fileInput?.addEventListener("change", (ev) => {
    const f = (ev.target as HTMLInputElement).files?.[0];
    if (f) void openFile(f);
  });
  folderInput?.addEventListener("change", (ev) => {
    const list = (ev.target as HTMLInputElement).files;
    if (list && list.length) void openFolder(list);
  });
}

async function openDemo(): Promise<void> {
  location.hash = "#/demo";
  const res = await fetch("./demo/report.json");
  if (!res.ok) throw new Error("demo report missing");
  showReport(await res.json());
}

async function openUrl(url: string): Promise<void> {
  const base = url.replace(/report\.json$/i, "").replace(/\/?$/, "/");
  const access = fromBaseUrl(base);
  const raw = JSON.parse(await access.readText("report.json")) as unknown;
  showReport(raw, access);
}

async function openFile(file: File): Promise<void> {
  showReport(JSON.parse(await file.text()) as unknown);
}

async function openFolder(list: FileList): Promise<void> {
  const packed = fromFileList([...list]);
  if (!packed) {
    app.innerHTML = `<div class="page"><p class="lede">That folder has no report.json. Pick the run directory IgBench wrote (it contains report.json).</p></div>`;
    return;
  }
  const raw = JSON.parse(await packed.reportFile.text()) as unknown;
  showReport(raw, packed.access);
}

function showReport(raw: unknown, access?: RunAccess): void {
  if (!isRunReport(raw)) {
    app.innerHTML = `<div class="page"><p class="lede">That file is not an IgBench report.json.</p></div>`;
    return;
  }
  document.title = `${raw.suite} — IgBench`;
  renderViewer(app, raw, access);
}

window.addEventListener("hashchange", () => {
  if (!location.hash || location.hash === "#/") {
    if (location.search) history.replaceState(null, "", `${location.pathname}${location.hash}`);
    renderLanding(app);
  }
});
