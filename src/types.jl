# types.jl — Core records shared by panels, tools, and metrics.

"""
1-based inclusive sequence interval.

`stop` is the inclusive **end** coordinate (Julia cannot use `end` as a field).
It is not a stop codon. Empty when `stop < start`.
"""
struct Span
    start::Int
    stop::Int
end

const EMPTY_SPAN = Span(0, -1)
Base.isempty(s::Span) = s.stop < s.start
Base.length(s::Span) = isempty(s) ? 0 : s.stop - s.start + 1

"""IMGT FWR/CDR intervals on the read (1-based inclusive). Empty when unknown."""
struct RegionSpans
    fwr1::Span
    cdr1::Span
    fwr2::Span
    cdr2::Span
    fwr3::Span
    cdr3::Span
    fwr4::Span
end

const EMPTY_REGIONS = RegionSpans(EMPTY_SPAN, EMPTY_SPAN, EMPTY_SPAN, EMPTY_SPAN,
                                  EMPTY_SPAN, EMPTY_SPAN, EMPTY_SPAN)

const REGION_NAMES = (:fwr1, :cdr1, :fwr2, :cdr2, :fwr3, :cdr3, :fwr4)

region_span(r::RegionSpans, name::Symbol) = getfield(r, name)

function map_region_spans(f, r::RegionSpans)
    RegionSpans(f(r.fwr1), f(r.cdr1), f(r.fwr2), f(r.cdr2),
                f(r.fwr3), f(r.cdr3), f(r.fwr4))
end

"""Paths to V/D/J germline FASTA files (`d` may be `nothing`)."""
struct GermlinePaths
    v::String
    d::Union{String,Nothing}
    j::String
end

GermlinePaths(; v::AbstractString, d = nothing, j::AbstractString) =
    GermlinePaths(String(v), isnothing(d) ? nothing : String(d), String(j))

"""
One annotated read: sequence plus V/D/J calls and optional coordinate spans.

`c_call` / `c_span` are empty unless the read carries a constant-region label.
`regions` holds IMGT FWR/CDR intervals when the annotator (or gold) provides them.
"""
struct CallRecord
    sequence_id::String
    sequence::String
    v_call::String
    d_call::String
    j_call::String
    v_span::Span
    d_span::Span
    j_span::Span
    c_call::String
    c_span::Span
    regions::RegionSpans
end

function CallRecord(id::AbstractString, seq::AbstractString, v::AbstractString,
                    d::AbstractString, j::AbstractString,
                    v_span::Span = EMPTY_SPAN, d_span::Span = EMPTY_SPAN,
                    j_span::Span = EMPTY_SPAN,
                    c_call::AbstractString = "", c_span::Span = EMPTY_SPAN,
                    regions::RegionSpans = EMPTY_REGIONS)
    CallRecord(String(id), String(seq), String(v), String(d), String(j),
               v_span, d_span, j_span, String(c_call), c_span, regions)
end

region_span(r::CallRecord, name::Symbol) = region_span(r.regions, name)

"""Scalar bundle returned by V/D/J/C metrics (JSON-serializable)."""
struct MetricValue
    v::Float64
    d::Float64
    j::Float64
    n::Int
    d_n::Int
    v_n::Int
    j_n::Int
    c::Float64
    c_n::Int
end

MetricValue(; v, d, j, n, d_n = n, v_n = n, j_n = n, c = NaN, c_n = 0) =
    MetricValue(Float64(v), Float64(d), Float64(j), Int(n), Int(d_n), Int(v_n), Int(j_n),
                Float64(c), Int(c_n))

function metric_dict(m::MetricValue)
    Dict{String,Any}("v" => m.v, "d" => m.d, "j" => m.j, "c" => m.c, "n" => m.n,
                     "d_n" => m.d_n, "v_n" => m.v_n, "j_n" => m.j_n, "c_n" => m.c_n)
end

"""Scalar bundle for FWR/CDR region-span metrics (JSON-serializable)."""
struct RegionMetricValue
    fwr1::Float64
    cdr1::Float64
    fwr2::Float64
    cdr2::Float64
    fwr3::Float64
    cdr3::Float64
    fwr4::Float64
    n::Int
    fwr1_n::Int
    cdr1_n::Int
    fwr2_n::Int
    cdr2_n::Int
    fwr3_n::Int
    cdr3_n::Int
    fwr4_n::Int
end

function RegionMetricValue(; fwr1, cdr1, fwr2, cdr2, fwr3, cdr3, fwr4, n,
                           fwr1_n = 0, cdr1_n = 0, fwr2_n = 0, cdr2_n = 0,
                           fwr3_n = 0, cdr3_n = 0, fwr4_n = 0)
    RegionMetricValue(Float64(fwr1), Float64(cdr1), Float64(fwr2), Float64(cdr2),
                      Float64(fwr3), Float64(cdr3), Float64(fwr4), Int(n),
                      Int(fwr1_n), Int(cdr1_n), Int(fwr2_n), Int(cdr2_n),
                      Int(fwr3_n), Int(cdr3_n), Int(fwr4_n))
end

function metric_dict(m::RegionMetricValue)
    Dict{String,Any}(
        "fwr1" => m.fwr1, "cdr1" => m.cdr1, "fwr2" => m.fwr2, "cdr2" => m.cdr2,
        "fwr3" => m.fwr3, "cdr3" => m.cdr3, "fwr4" => m.fwr4, "n" => m.n,
        "fwr1_n" => m.fwr1_n, "cdr1_n" => m.cdr1_n, "fwr2_n" => m.fwr2_n,
        "cdr2_n" => m.cdr2_n, "fwr3_n" => m.fwr3_n, "cdr3_n" => m.cdr3_n,
        "fwr4_n" => m.fwr4_n,
    )
end
