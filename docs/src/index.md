# IgBench.jl

Extensible V(D)J benchmark harness. Use as a **library** from IgFormer (or
any client) via [`run_suite`](@ref), or standalone via `scripts/run_bench.jl`.

IgBLAST.jl is the only built-in tool package dependency. SwiftIG, MiXCR,
vdj-assign, and IgFormer register through [`SwiftIGAnnotator`](@ref) /
[`MiXCRAnnotator`](@ref) / [`VdjAssignAnnotator`](@ref) /
[`CallableAnnotator`](@ref).

## Installation

```julia
using Pkg
Pkg.add(url="https://github.com/mashu/IgBench.jl")
```

## Library (embedded)

```julia
using IgBench

suite = suite_from_manifest(manifest, tools)
result = run_suite(suite;
                   mode = DiagnosticMode(max_sequences = 256),
                   store = DirectoryRunStore("runs/diagnostic/1000"),
                   step = 1000, tags = (; epoch = 3))
```

## Published metrics

[`AlleleAccuracy`](@ref) (metric name `"allele"`) is the only call score:

1. Empty / `NA` / `.` on **both** sides → `1` (correct no-call).
2. Empty gold + pred call → `0`; empty pred + gold call → `0`.
3. Else comma-split into sets (slash is part of an IMGT dual name); score =
   Jaccard `|P ∩ G| / |P ∪ G|`.

Segmentation (independent of allele): [`SpanIoU`](@ref), [`SpanExact`](@ref),
[`SpanStart`](@ref), [`SpanEnd`](@ref). Empty gold span skipped; missing pred
vs present gold = 0.

[`default_metrics`](@ref) is allele + those four span metrics.

Panel ids: `{source}__assign={db_label}__sim={all|minus_holdout|holdout_only}`.
The assign FASTA is what tools receive (`assign=`). `sim_set` is which alleles
IgSim drew from the source FASTA. They can differ: e.g. sim `minus_holdout`
with assign = train FASTA (matched closed) vs assign = full FASTA (seen
reads, extra alleles in the gallery).

AIRR gold is the file's V/D/J calls after checking every token is a name in
the gold FASTA. A TSV annotated with a different database errors on load.

## Modes

| Mode | Use |
|------|-----|
| [`DiagnosticMode`](@ref) | Mid-training: small N, untimed by default, predictions off |
| [`FullReportMode`](@ref) | End report / CI: full N, timed annotate, AIRR predictions + compact `report.json` / `report.html`. Interactive analysis is the [WASM viewer](https://mashu.github.io/IgBench.jl/dev/viewer/). |

## Viewer

The website **does not run the benchmark**. Julia writes the run; the viewer
reads it. Hosted at
[mashu.github.io/IgBench.jl/dev/viewer/](https://mashu.github.io/IgBench.jl/dev/viewer/).

```julia
IgBench.serve("runs/full/demo")
```

Then open the viewer with `?run=http://127.0.0.1:8765/`, or `cd web && npm run dev`
and use **Open run folder**.

Headline allele/span metrics stay in `metrics.jsonl` so IgFormer/CI do not need a browser.
