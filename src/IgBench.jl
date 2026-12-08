"""
    IgBench

Extensible VDJ benchmark harness: pluggable annotators, metrics, and panels.
Library-first API ([`run_suite`](@ref)); optional standalone `scripts/run_bench.jl`.
IgBLAST.jl is the only built-in tool package dependency — SwiftIG / MiXCR /
vdj-assign / IgFormer plug in via [`SwiftIGAnnotator`](@ref) /
[`MiXCRAnnotator`](@ref) / [`VdjAssignAnnotator`](@ref) /
[`CallableAnnotator`](@ref).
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
include("constant.jl")
include("match.jl")
include("airr_io.jl")
include("manifest.jl")
include("annotator.jl")
include("igblast.jl")
include("swiftig.jl")
include("mixcr.jl")
include("vdj_assign.jl")
include("metric.jl")
include("msa.jl")
include("span_gallery.jl")
include("call_events.jl")
include("timing.jl")
include("mode.jl")
include("panel.jl")
include("genairr.jl")
include("drop_d.jl")
include("store.jl")
include("tool_recipe.jl")
include("report.jl")
include("report_html.jl")
include("serve.jl")
include("suite.jl")
include("defaults.jl")

export
    Span, EMPTY_SPAN, GermlinePaths, CallRecord, MetricValue,
    RegionSpans, EMPTY_REGIONS, REGION_NAMES, RegionMetricValue, region_span,
    ConstantAllele, ConstantLibrary, PlacedConstant,
    load_constant_alleles, write_constant_fasta, place_constant,
    AirrSource, SimSource, GenAIRRSource, DatasetManifest, manifest_to_dict,
    GENAIRR_SHM_IGM, GENAIRR_SHM_IGG,
    ensure_genairr_germline!, genairr_germline_paths, genairr_aux_path,
    AbstractAnnotator, tool_name, annotate,
    CallableAnnotator, FakeAnnotator,
    IgBLASTAnnotator, SwiftIGAnnotator, MiXCRAnnotator, VdjAssignAnnotator,
    tool_recipe, format_tool_commands,
    AbstractMetric, metric_name, evaluate,
    AlleleAccuracy, CallPresent, CallExtra, SpanIoU, SpanExact, SpanStart, SpanEnd, SpanStop, SpanPresent,
    SpanMae, SpanStartMae, SpanEndMae,
    RegionIoU, RegionExact, RegionStart, RegionEnd, RegionPresent,
    RegionMae, RegionStartMae, RegionEndMae,
    default_metrics, agreement_metrics, call_metrics, call_records,
    TimingSpec, TimingResult, time_annotate, annotate_timed,
    RunMode, DiagnosticMode, FullReportMode, mode_name,
    AbstractPanel, PanelData, SimGoldPanel, GenAIRRPanel, AirrPanel, DropDPanel, load_panel,
    PanelCache, load_panel_cached, SIM_SETS,
    drop_d_from_record, drop_d_from_panel,
    AbstractRunStore, DirectoryRunStore, NullRunStore, SCHEMA_VERSION,
    predictions_path, write_span_gallery!, write_call_miss!,
    CompareSpec, BenchSuite, BenchResult, run_suite,
    default_compares, suite_from_manifest,
    read_airr_calls, read_fasta_calls, read_calls, is_fasta_path,
    write_airr_calls, write_fasta_calls, write_joined_calls,
    parse_allele_calls, normalize_allele, allele_gene, call_field_empty,
    primary_allele_call, allele_score,
    span_iou, span_exact, span_start, span_end, span_stop,
    span_mae, span_start_mae, span_end_mae,
    SPAN_SAMPLE_N, semiglobal_align, overlap_align, query_germline_msa,
    span_gallery, span_gallery_cell,
    germline_allele_names, validate_gold_calls!,
    serve

end # module
