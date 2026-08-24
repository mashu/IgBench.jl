"""
    IgBench

Extensible VDJ benchmark harness: pluggable annotators, metrics, and panels.
Library-first API ([`run_suite`](@ref)); optional standalone `scripts/run_bench.jl`.
IgBLAST.jl is the only built-in tool package dependency — SwiftIG / IgFormer plug in
via [`SwiftIGAnnotator`](@ref) / [`CallableAnnotator`](@ref).
"""
module IgBench

using Random
using Statistics
using Dates
using JSON
using CodecZlib
using Sockets
using IgSim

include("types.jl")
include("match.jl")
include("airr_io.jl")
include("manifest.jl")
include("annotator.jl")
include("igblast.jl")
include("swiftig.jl")
include("metric.jl")
include("msa.jl")
include("span_gallery.jl")
include("call_events.jl")
include("timing.jl")
include("mode.jl")
include("panel.jl")
include("drop_d.jl")
include("store.jl")
include("report.jl")
include("report_html.jl")
include("serve.jl")
include("suite.jl")
include("defaults.jl")

export
    Span, EMPTY_SPAN, GermlinePaths, CallRecord, MetricValue,
    AirrSource, SimSource, DatasetManifest, manifest_to_dict,
    AbstractAnnotator, tool_name, annotate,
    CallableAnnotator, FakeAnnotator,
    IgBLASTAnnotator, SwiftIGAnnotator,
    AbstractMetric, metric_name, evaluate,
    AlleleAccuracy, CallPresent, CallExtra, SpanIoU, SpanExact, SpanStart, SpanStop, SpanPresent,
    default_metrics, agreement_metrics, call_metrics, call_records,
    TimingSpec, TimingResult, time_annotate, annotate_timed,
    RunMode, DiagnosticMode, FullReportMode, mode_name,
    AbstractPanel, PanelData, SimGoldPanel, AirrPanel, DropDPanel, load_panel,
    PanelCache, load_panel_cached, SIM_SETS,
    drop_d_from_record, drop_d_from_panel,
    AbstractRunStore, DirectoryRunStore, NullRunStore, SCHEMA_VERSION,
    predictions_path, write_span_gallery!, write_call_miss!,
    CompareSpec, BenchSuite, BenchResult, run_suite,
    default_compares, suite_from_manifest,
    read_airr_calls, write_airr_calls, write_fasta_calls, write_joined_calls,
    parse_allele_calls, normalize_allele, allele_gene, call_field_empty,
    primary_allele_call, allele_score,
    span_iou, span_exact, span_start, span_stop,
    SPAN_SAMPLE_N, semiglobal_align, overlap_align, query_germline_msa,
    span_gallery, span_gallery_cell,
    germline_allele_names, validate_gold_calls!,
    serve

end # module
