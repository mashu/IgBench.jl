# timing.jl — Wall-clock throughput of the scored annotate.

"""How to time annotators on a fixed panel."""
struct TimingSpec
    warmup::Int
    repeats::Int
    threads::Int
end

TimingSpec(; warmup::Integer = 0, repeats::Integer = 1, threads::Integer = 1) =
    TimingSpec(Int(warmup), Int(repeats), Int(threads))

"""Per-tool timing of the scored annotate pass."""
struct TimingResult
    tool::String
    wall_s::Float64
    n_sequences::Int
    seq_per_s::Float64
end

function timing_to_dict(t::TimingResult)
    Dict{String,Any}(
        "tool" => t.tool,
        "wall_s" => t.wall_s,
        "n_sequences" => t.n_sequences,
        "seq_per_s" => t.seq_per_s,
    )
end

"""
Run `annotate` once and record wall-clock seconds.

This is the scored pass: callers must use the returned records for metrics.
`spec.repeats <= 0` still annotates but returns `seq_per_s = NaN` (untimed).
`spec.warmup` is ignored (kept on the struct for API stability).

[`IgBLASTAnnotator`](@ref), [`MiXCRAnnotator`](@ref), and
[`VdjAssignAnnotator`](@ref) override this: preparation (`makeblastdb` /
`buildLibrary`) and export/parse sit outside the clock. The recorded window
is NCBI `igblastn`, `mixcr align`, or the `vdj-assign` process respectively.
"""
function annotate_timed(tool::AbstractAnnotator, sequences, ids,
                        germline::GermlinePaths, spec::TimingSpec; kwargs...)
    n = length(ids)
    t0 = time_ns()
    rows = annotate(tool, sequences, ids, germline; kwargs...)
    wall = (time_ns() - t0) / 1e9
    if spec.repeats <= 0
        return rows, TimingResult(tool_name(tool), wall, n, NaN)
    end
    sps = wall > 0 ? n / wall : Inf
    rows, TimingResult(tool_name(tool), wall, n, sps)
end

"""Standalone timed annotate (discards records). Prefer [`annotate_timed`](@ref)."""
function time_annotate(tool::AbstractAnnotator, sequences, ids,
                       germline::GermlinePaths, spec::TimingSpec; kwargs...)
    _rows, tr = annotate_timed(tool, sequences, ids, germline, spec; kwargs...)
    tr
end

"""
Timed annotate for vdj-assign: wall clock is the CLI process only.

Query FASTA write and Julia AIRR parse are outside the clock. Germline load
is inside the process (there is no separate prep step).
"""
function annotate_timed(a::VdjAssignAnnotator, sequences, ids,
                        germline::GermlinePaths, spec::TimingSpec; kwargs...)
    n = length(ids)
    rows, wall = run_vdj_assign(a, sequences, ids, germline)
    if spec.repeats <= 0
        return rows, TimingResult(tool_name(a), wall, n, NaN)
    end
    sps = wall > 0 ? n / wall : Inf
    rows, TimingResult(tool_name(a), wall, n, sps)
end

"""
Timed annotate for MiXCR: wall clock is `mixcr align` only.

`buildLibrary` is done by the caller; `exportAirr` + Julia parse are outside
the clock (same fairness idea as IgBLAST excluding `makeblastdb`).
"""
function annotate_timed(a::MiXCRAnnotator, sequences, ids,
                        germline::GermlinePaths, spec::TimingSpec; kwargs...)
    n = length(ids)
    length(sequences) == n || error("sequences/ids length mismatch")
    bin = resolve_mixcr_bin(a)
    require_mixcr_license!(bin)
    lib_file = mixcr_library_file(a.library)
    lib_name = mixcr_library_name(a.library)
    mktempdir() do dir
        if !isnothing(lib_file)
            dest = joinpath(dir, basename(lib_file))
            cp(lib_file, dest)
        end
        query = joinpath(dir, "query.fasta")
        vdjca = joinpath(dir, "alignments.vdjca")
        out_tsv = joinpath(dir, "out.airr.tsv")
        open(query, "w") do io
            for (id, seq) in zip(ids, sequences)
                println(io, '>', id)
                println(io, seq)
            end
        end
        align = mixcr_align_cmd(a, bin, lib_name, query, vdjca)
        err = IOBuffer()
        t0 = time_ns()
        ok = success(pipeline(Cmd(align; dir = dir), stderr = err))
        wall = (time_ns() - t0) / 1e9
        ok || error("mixcr align failed:\n$(String(take!(err)))")
        export_cmd = `$bin exportAirr --force-overwrite $vdjca $out_tsv`
        err2 = IOBuffer()
        success(pipeline(Cmd(export_cmd; dir = dir), stderr = err2)) ||
            error("mixcr exportAirr failed:\n$(String(take!(err2)))")
        parsed = read_airr_calls(out_tsv; max_rows = nothing, skip_nonproductive = false)
        rows = remap_mixcr_records(parsed, ids, sequences)
        if spec.repeats <= 0
            return rows, TimingResult(tool_name(a), wall, n, NaN)
        end
        sps = wall > 0 ? n / wall : Inf
        rows, TimingResult(tool_name(a), wall, n, sps)
    end
end
