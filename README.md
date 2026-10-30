# IgBench.jl

[![Build Status](https://github.com/mashu/IgBench.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/mashu/IgBench.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/mashu/IgBench.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/mashu/IgBench.jl/badge.svg)
[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://mashu.github.io/IgBench.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://mashu.github.io/IgBench.jl/dev/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

Extensible V(D)J benchmark harness: pluggable annotators, metrics, and
species-agnostic panels. Library-first (`run_suite`) for embedding from
IgFormer; optional standalone script for full reports.

### Published metrics

**Allele calling** is [`AlleleAccuracy`](@ref) (name `"allele"`):

1. Empty / `NA` / `.` on **both** sides → `1` (correct no-call, including no D).
2. Empty sim + pred call → `0` (false positive). Empty pred + sim call → `0`.
3. Else split on **commas only** (slash is part of an IMGT dual name such as
   `IGHV3-23*01/IGHV3-23D*01`) into sets; score =
   **Jaccard** `|P ∩ G| / |P ∪ G|` (e.g. `X,Y` vs `X` → `0.5`).
Every read is scored (empty sim is **not** skipped).

**Segmentation** is independent of the allele score (headline edges are start/end):

| name | meaning |
|---|---|
| `span_iou` | intersection over union |
| `span_start` | start equals sim |
| `span_end` | end equals sim |

(`span_exact` still exists as an API metric but is not in the default set.)

Empty sim span is skipped; missing pred vs present sim scores `0`.

**Timing** is wall-clock seconds of the **scored** annotate pass, plus `n` and
reads/s. Tools are not annotated twice. For IgBLAST this is NCBI `igblastn`
only (`makeblastdb` is outside the timed window). For MiXCR this is
`mixcr align` only (`buildLibrary` / `exportAirr` outside the clock). For
vdj-assign this is the `vdj-assign` process (germline load + assignment +
AIRR stdout); Julia FASTA write and TSV parse are outside the clock.

Panel ids name the **assign FASTA** and, for IgSim, the **sim allele-set**:
`{source}__assign={db}__sim={all|minus_holdout|holdout_only}`.

**Built-in tool:** [IgBLAST.jl](https://github.com/mashu/IgBLAST.jl) via a Package
Extension (optional at load time). SwiftIG / MiXCR / vdj-assign (CLI) and
IgFormer plug in with **no** package dependency. MiXCR requires `MI_LICENSE`
(or `MI_LICENSE_FILE`) and a prepared library path (`MIXCR_LIBRARY` for
`scripts/run_bench.jl`). vdj-assign needs a release binary (`VDJ_ASSIGN_BIN`
or `vdj-assign` on `PATH`).

## Installation

```julia
using Pkg
Pkg.add(url="https://github.com/mashu/IgBench.jl")
```

## Quick start (library)

```julia
using IgBench, IgSim

gp = GermlinePaths(; v="V.fasta", d="D.fasta", j="J.fasta")
src = SimSource(; id="sim", db_label="KI+1KGP", germline=gp, species="human",
                n=256, seed=1, holdout_v=["IGHV1-69*01"])
man = DatasetManifest("demo"; sim=[src], airr=AirrSource[])

igblast = IgBLASTAnnotator(; organism_param="human")
model = CallableAnnotator("igformer") do seqs, ids, germline
    # annotate against germline (assign FASTA); return Vector{CallRecord}
    CallRecord[]
end

suite = suite_from_manifest(man, [igblast, model])
result = run_suite(suite;
                   mode = DiagnosticMode(max_sequences=128),
                   store = DirectoryRunStore("runs/diagnostic/1000"),
                   step = 1000, tags = (; epoch = 3))
```

## Standalone

```bash
julia --project=. scripts/run_bench.jl \
  --manifest examples/manifest_example.jl \
  --mode full \
  --out runs/full/demo
```

Independent GenAIRR round (bundled `rhesus_igh`, no IgSim): see
`examples/compare_igblast_swig_genairr.jl` (`pip install GenAIRR`).

IgBLAST vs SwiftIG vs MiXCR on IgSim (see `examples/compare_igblast_swig.jl`):
defaults are **rhesus**. For a parallel **human** KI+1KGP sim (IgM/IgG, no real AIRR):

```bash
export IGBENCH_V=/home/mateusz/IgHExpressed2026/database/KI+1KGP-IGHV-SHORT.fasta
export IGBENCH_D=/home/mateusz/IgHExpressed2026/database/KI+1KGP-IGHD-SHORT.fasta
export IGBENCH_J=/home/mateusz/IgHExpressed2026/database/KI+1KGP-IGHJ-SHORT.fasta
export IGBENCH_AUX=/home/mateusz/IgHExpressed2026/database/KI+1KGP_human_gl.aux
export IGBENCH_ORGANISM=human IGBENCH_SPECIES=human MIXCR_TAXON_ID=9606
export IGBENCH_AIRR=
export IGBENCH_OUT=$PWD/runs/full/igblast_swig_v0.38.10_human
julia --project=/tmp/igbench-swig examples/compare_igblast_swig.jl
```

Use a separate `IGBENCH_OUT` (and species-tagged panel ids) so human and rhesus
panel caches never collide.

## Viewer

The viewer is a **static analysis page**. It does **not** run annotators.

1. **Benchmark (Julia):** `julia --project=. scripts/run_bench.jl --manifest … --mode full --out runs/full/demo`
2. **Analyse:** `cd web && npm install && npm run dev`, then **Open run folder** on that directory.
   Or `IgBench.serve("runs/full/demo")` and open
   `https://mashu.github.io/IgBench.jl/dev/viewer/?run=http://127.0.0.1:8765/`.

Hosted with the docs at
[mashu.github.io/IgBench.jl/dev/viewer/](https://mashu.github.io/IgBench.jl/dev/viewer/).

Miss bars (stacked vs the best tool on that locus — fewest empty calls), length/offset FASTA, closer heatmap, and overlap MSA are computed in the browser from gzipped AIRR + `germline/`. Each chart has **Export SVG**; the metrics and timing tables (and `metrics.tsv` / `timing.tsv` in the run folder) are for paper figures.

## Run artifacts (dashboard-ready)

A run is a **directory**. Filenames inside it are fixed (`report.json`, `summary.md`,
`metrics.json`, …). A new report is a new `--out` directory; the same path overwrites.

```
runs/<mode>/<id>/
  manifest.json
  panels.json
  predictions/<panel>__<tool>.airr.tsv.gz
  simulations/<panel>.airr.tsv.gz   # sim
  metrics.jsonl          # one row per panel×compare×metric (+ step tags)
  metrics.json
  metrics.tsv            # same rows, figure-ready
  timing.json
  timing.tsv
  span_gallery.json      # not written; viewer analyses AIRR
  call_miss.json         # not written; viewer analyses AIRR
  germline/<panel>.fasta # assign V/D/J copied for the viewer
  report.json            # viewer payload (metrics, timing, panels)
  summary.md             # full mode
  report.html            # full mode; scores stub (analysis is the WASM viewer)
```

Per-read sequences stay in gzipped AIRR. Assign germline is copied to
`germline/`. The HTML/JSON report does **not** embed MSAs, histograms, or
sequences — the `web/` viewer computes analysis in WASM from AIRR.

IgFormer (and any other client) should keep using [`run_suite`](@ref) as a
library: [`DiagnosticMode`](@ref) writes `metrics.jsonl` only; [`FullReportMode`](@ref)
adds the compact report plus predictions for other tools to compare.

## Extending

- **Tool:** subtype `AbstractAnnotator` or use `CallableAnnotator` / `SwiftIGAnnotator` / `VdjAssignAnnotator`
- **Metric:** subtype `AbstractMetric`, implement `evaluate`
- **Panel:** subtype `AbstractPanel`, implement `load_panel`

## License

MIT — see [LICENSE](LICENSE).
