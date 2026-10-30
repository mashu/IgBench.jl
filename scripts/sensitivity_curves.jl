#!/usr/bin/env julia
# Sensitivity curves for the web viewer.
#
# Missing-D and minimum-D points are read from the existing d_accuracy.tsv.
# This script measures two more sweeps on the same three tools:
#   shm     — D/V/J allele accuracy vs a fixed per-base SHM rate
#   threads — timed throughput vs thread count
# and writes curves.json plus a report.json the viewer can open. When the
# v0.39.2 50k report is present, the same curves are attached to it.

using IgBench
using IgSim
using JSON
using Printf
using Random

IgBench.load_igblast_extension!()

const N = parse(Int, get(ENV, "IGBENCH_N", "8000"))
const THREADS = parse(Int, get(ENV, "IGBENCH_THREADS", "8"))
const INDEL_P = 0.003
const ROOT = dirname(@__DIR__)
const OUT = get(ENV, "IGBENCH_OUT", joinpath(ROOT, "runs", "full", "d_curves_v0.39.2"))
const D_ACCURACY = joinpath(OUT, "d_accuracy.tsv")
const SENSITIVITY = joinpath(OUT, "sensitivity.tsv")
const MAIN_REPORT = joinpath(ROOT, "runs", "full", "igblast_swig_v0.39.2_n50k_20261013", "report.json")
const V = get(ENV, "IGBENCH_V", "/home/mateusz/Mac-IgBLAST/data/Macaca_mulatta_V.fasta")
const D = get(ENV, "IGBENCH_D", "/home/mateusz/Mac-IgBLAST/data/Macaca_mulatta_D.fasta")
const J = get(ENV, "IGBENCH_J", "/home/mateusz/Mac-IgBLAST/data/Macaca_mulatta_J.fasta")
const AUX = get(ENV, "IGBENCH_AUX", "/home/mateusz/Mac-IgBLAST/data/rhesus_monkey_gl.aux")
const SWIG_BIN = joinpath(ROOT, "deps", "swig", "v0.39.2", "swig-cli-linux-x64-modern")
const SWIG_PREP = joinpath(ROOT, "deps", "swig", "refs", "v0.39.2", "rhesus_monkey.swig-reference.json")
const MIXCR_BIN = joinpath(ROOT, "deps", "mixcr", "v4.7.0", "mixcr")
const MIXCR_LIB = joinpath(ROOT, "deps", "mixcr", "libs", "v4.7.0", "rhesus_monkey", "rhesus_monkey-IGH.json.gz")

const SHM_RATES = [0.0, 0.01, 0.02, 0.05, 0.10, 0.15, 0.20]
const THREAD_COUNTS = [1, 2, 4, 8, 16, 32]
const TOOL_ORDER = ["igblast-aux", "swig", "mixcr"]
const CURVE_ORDER = ["missing", "min_length", "shm", "threads"]
const PANEL_ORDER = ["igm", "igg", "rate"]
const PANEL_LABEL = Dict("igm" => "IgM", "igg" => "IgG", "rate" => "Rhesus")

struct Point
    curve::String
    panel::String
    x::Float64
    tool::String
    y::Float64
    v::Float64
    d::Float64
    j::Float64
end

struct ScoredReads
    gold::Vector{CallRecord}
    sequences::Vector{String}
    ids::Vector{String}
end

function say(msg)
    println(msg)
    flush(stdout)
end

function xkey(x::Real)
    s = @sprintf("%.6f", Float64(x))
    s = replace(s, r"\.?0+$" => "")
    isempty(s) ? "0" : s
end

panel_label(id::AbstractString) = get(PANEL_LABEL, String(id), String(id))

function point_key(curve, panel, x, tool)
    (String(curve), String(panel), xkey(x), String(tool))
end

function indel_gate()
    rate = IgSim.train_params().indel_rate.rate
    IgSim.GatedRate(INDEL_P, rate)
end

function shm_params(rate::Real)
    IgSim.train_params(;
        body_error_rate = IgSim.shm(1.0, rate, rate),
        indel_rate = indel_gate(),
        include_dd = IgSim.Bernoulli(0.0),
    )
end

function igm_bench_params()
    IgSim.train_params(;
        body_error_rate = IgSim.shm_igm(),
        indel_rate = indel_gate(),
    )
end

function gold_record(r::IgSim.LabeledRead, id::AbstractString)
    sp = r.spans
    dcall = ismissing(r.d_call) ? "" : String(r.d_call)
    CallRecord(String(id), r.sequence, r.v_call, dcall, r.j_call,
               IgBench.Span(sp.v.start, sp.v.stop),
               IgBench.Span(sp.d.start, sp.d.stop),
               IgBench.Span(sp.j.start, sp.j.stop))
end

function pack_reads(reads::Vector{IgSim.LabeledRead}, prefix::AbstractString)
    n = length(reads)
    gold = Vector{CallRecord}(undef, n)
    seqs = Vector{String}(undef, n)
    ids = Vector{String}(undef, n)
    for i in 1:n
        ids[i] = string(prefix, "_", i)
        gold[i] = gold_record(reads[i], ids[i])
        seqs[i] = reads[i].sequence
    end
    ScoredReads(gold, seqs, ids)
end

function draw_n(gen, rng, n::Int, prefix::AbstractString)
    reads = Vector{IgSim.LabeledRead}(undef, n)
    for i in 1:n
        reads[i] = gen(rng)
    end
    pack_reads(reads, prefix)
end

function locus_accuracy(pred::Vector{CallRecord}, gold::Vector{CallRecord})
    n = length(gold)
    n == length(pred) || error("pred/gold length mismatch")
    sv = sd = sj = 0.0
    for i in 1:n
        sv += allele_score(pred[i].v_call, gold[i].v_call)
        sd += allele_score(pred[i].d_call, gold[i].d_call)
        sj += allele_score(pred[i].j_call, gold[i].j_call)
    end
    (v = sv / n, d = sd / n, j = sj / n)
end

function with_threads(a::IgBLASTAnnotator, n::Integer)
    IgBLASTAnnotator(; name = a.name, organism_param = a.organism_param,
                     aux = a.aux, num_threads = n,
                     additional_params = a.additional_params)
end

function with_threads(a::SwiftIGAnnotator, n::Integer)
    SwiftIGAnnotator(; name = a.name, bin = a.bin, threads = n, extra_args = a.extra_args)
end

function with_threads(a::MiXCRAnnotator, n::Integer)
    MiXCRAnnotator(; name = a.name, bin = a.bin, species = a.species,
                   library = a.library, preset = a.preset,
                   assemble_by = a.assemble_by, threads = n, extra_args = a.extra_args)
end

function ingest_d_accuracy(path::AbstractString)
    points = Point[]
    seen = Set{NTuple{4,String}}()
    isfile(path) || return points
    open(path) do io
        header = readline(io)
        startswith(header, "curve\t") || return points
        for line in eachline(io)
            isempty(strip(line)) && continue
            parts = split(line, '\t')
            length(parts) < 9 && continue
            curve = String(parts[1])
            (curve == "missing" || curve == "min_length") || continue
            panel = String(parts[2])
            raw_x = parse(Float64, parts[3])
            x = curve == "missing" ? 100 * raw_x : raw_x
            tool = String(parts[8])
            key = point_key(curve, panel, x, tool)
            key in seen && continue
            push!(seen, key)
            y = 100 * parse(Float64, parts[9])
            push!(points, Point(curve, panel, x, tool, y, NaN, NaN, NaN))
        end
    end
    points
end

function load_sensitivity(path::AbstractString)
    points = Point[]
    done = Set{NTuple{4,String}}()
    isfile(path) || return points, done
    open(path) do io
        header = readline(io)
        startswith(header, "curve\t") || return points, done
        for line in eachline(io)
            isempty(strip(line)) && continue
            parts = split(line, '\t')
            length(parts) < 8 && continue
            curve = String(parts[1])
            panel = String(parts[2])
            x = parse(Float64, parts[3])
            tool = String(parts[4])
            y = parse(Float64, parts[5])
            v = parse(Float64, parts[6])
            d = parse(Float64, parts[7])
            j = parse(Float64, parts[8])
            key = point_key(curve, panel, x, tool)
            key in done && continue
            push!(done, key)
            push!(points, Point(curve, panel, x, tool, y, v, d, j))
        end
    end
    points, done
end

function append_point(io, p::Point)
    vals = (p.curve, p.panel, xkey(p.x), p.tool, p.y, p.v, p.d, p.j)
    println(io, join(vals, '\t'))
    flush(io)
end

function finite_or_nothing(x::Float64)
    isfinite(x) ? round(x; digits = 4) : nothing
end

function point_dict(p::Point)
    row = Dict{String,Any}("tool" => p.tool, "x" => finite_or_nothing(p.x), "y" => finite_or_nothing(p.y))
    v = finite_or_nothing(p.v)
    d = finite_or_nothing(p.d)
    j = finite_or_nothing(p.j)
    isnothing(v) || (row["v"] = v)
    isnothing(d) || (row["d"] = d)
    isnothing(j) || (row["j"] = j)
    row
end

function curve_meta(id::AbstractString)
    if id == "missing"
        return (
            title = "D accuracy vs missing Ds",
            blurb = "Reads with no simulated D, mixed into reads whose D remnant is at least 1 nt. n = 8,000 per point. No tandem DD. IgM uses the IgM SHM prior and IgG the IgG prior; indel rate is 0.3%.",
            x_label = "Reads with no simulated D (%)",
            y_label = "D allele accuracy (%)",
            y_kind = "percent",
            x_scale = "linear",
            y_scale = "linear",
        )
    elseif id == "min_length"
        return (
            title = "D accuracy vs minimum D length",
            blurb = "Every read has a D remnant at least this long. n = 8,000. No tandem DD. IgM uses the IgM SHM prior and IgG the IgG prior; indel rate is 0.3%.",
            x_label = "Minimum remaining D length (nt)",
            y_label = "D allele accuracy (%)",
            y_kind = "percent",
            x_scale = "linear",
            y_scale = "linear",
        )
    elseif id == "shm"
        return (
            title = "Allele accuracy vs SHM rate",
            blurb = "Every read is substituted at this per-base rate (no unmutated fraction). Natural D inclusion, no tandem DD, indel rate 0.3%. n = 8,000. V, D, and J use the same score.",
            x_label = "Per-base SHM rate (%)",
            y_label = "D allele accuracy (%)",
            y_kind = "percent",
            x_scale = "linear",
            y_scale = "linear",
        )
    end
    (
        title = "Throughput vs threads",
        blurb = "The same 8,000 IgM reads at each thread count. Reads per second are the timed window only: igblastn, the swig CLI, or mixcr align.",
        x_label = "Threads",
        y_label = "reads / s",
        y_kind = "rate",
        x_scale = "index",
        y_scale = "log",
    )
end

function curves_payload(points::Vector{Point})
    curves = Dict{String,Any}[]
    for id in CURVE_ORDER
        rows = filter(p -> p.curve == id, points)
        isempty(rows) && continue
        meta = curve_meta(id)
        panels = Dict{String,Any}[]
        panel_ids = unique(p.panel for p in rows)
        sort!(panel_ids; by = panel -> something(findfirst(==(panel), PANEL_ORDER), length(PANEL_ORDER) + 1))
        for panel in panel_ids
            panel_rows = filter(p -> p.panel == panel, rows)
            ordered = Point[]
            for tool in TOOL_ORDER
                append!(ordered, filter(p -> p.tool == tool, panel_rows))
            end
            for p in panel_rows
                p.tool in TOOL_ORDER || push!(ordered, p)
            end
            sort!(ordered; by = p -> (something(findfirst(==(p.tool), TOOL_ORDER), 99), p.x))
            push!(panels, Dict{String,Any}(
                "id" => panel,
                "label" => panel_label(panel),
                "points" => [point_dict(p) for p in ordered],
            ))
        end
        push!(curves, Dict{String,Any}(
            "id" => id,
            "title" => meta.title,
            "blurb" => meta.blurb,
            "x_label" => meta.x_label,
            "y_label" => meta.y_label,
            "y_kind" => meta.y_kind,
            "x_scale" => meta.x_scale,
            "y_scale" => meta.y_scale,
            "panels" => panels,
        ))
    end
    curves
end

function write_json_atomic(path::AbstractString, obj)
    tmp = path * ".tmp"
    open(tmp, "w") do io
        JSON.print(io, obj, 2)
        print(io, '\n')
    end
    mv(tmp, path; force = true)
    path
end

function publish!(points::Vector{Point})
    mkpath(OUT)
    curves = curves_payload(points)
    write_json_atomic(joinpath(OUT, "curves.json"), Dict("curves" => curves))
    report = Dict{String,Any}(
        "schema_version" => 15,
        "suite" => "sensitivity curves",
        "mode" => "curves",
        "step" => nothing,
        "tags" => Dict{String,Any}(),
        "tools" => TOOL_ORDER,
        "panels" => Dict{String,Any}(),
        "metrics" => Any[],
        "timing" => Any[],
        "curves" => curves,
    )
    write_json_atomic(joinpath(OUT, "report.json"), report)
    if isfile(MAIN_REPORT)
        main = JSON.parsefile(MAIN_REPORT)
        main["curves"] = curves
        write_json_atomic(MAIN_REPORT, main)
    end
    say("published $(length(curves)) curves → $(joinpath(OUT, "curves.json"))")
end

function base_tools()
    isfile(SWIG_BIN) || error("missing swig binary $SWIG_BIN")
    isfile(SWIG_PREP) || error("missing prepared reference $SWIG_PREP")
    isfile(MIXCR_LIB) || error("missing MiXCR library $MIXCR_LIB")
    [
        IgBLASTAnnotator(; name = "igblast-aux", organism_param = "rhesus_monkey",
                         aux = AUX, num_threads = THREADS),
        SwiftIGAnnotator(;
            name = "swig",
            bin = SWIG_BIN,
            threads = THREADS,
            extra_args = String["--vdj", "--calling-profile", "r_optimized",
                                "--prepared-reference", SWIG_PREP],
        ),
        MiXCRAnnotator(;
            name = "mixcr",
            bin = MIXCR_BIN,
            species = "rhesus_monkey",
            library = MIXCR_LIB,
            threads = THREADS,
        ),
    ]
end

function record_tool!(io, points, done, curve, panel, x, tool, y, v, d, j)
    key = point_key(curve, panel, x, tool_name(tool))
    if key in done
        say("    skip $(tool_name(tool))")
        return
    end
    p = Point(curve, panel, Float64(x), tool_name(tool), y, v, d, j)
    push!(points, p)
    push!(done, key)
    append_point(io, p)
end

function score_accuracy!(io, points, done, tools, gp, curve, panel, x, reads::ScoredReads)
    pending = any(t -> point_key(curve, panel, x, tool_name(t)) ∉ done, tools)
    pending || (say("  skip $curve $panel x=$(xkey(x))"); return)
    say("  $curve $panel x=$(xkey(x)) n=$(length(reads.gold))")
    spec = TimingSpec(; repeats = 1)
    for tool in tools
        key = point_key(curve, panel, x, tool_name(tool))
        key in done && (say("    skip $(tool_name(tool))"); continue)
        pred, _tr = annotate_timed(tool, reads.sequences, reads.ids, gp, spec)
        acc = locus_accuracy(pred, reads.gold)
        y = 100 * acc.d
        say(@sprintf("    %s  V=%.2f  D=%.2f  J=%.2f", tool_name(tool), 100 * acc.v, y, 100 * acc.j))
        record_tool!(io, points, done, curve, panel, x, tool, y, 100 * acc.v, y, 100 * acc.j)
        publish!(points)
    end
end

function score_threads!(io, points, done, tools, gp, reads::ScoredReads, nthreads::Integer)
    x = Float64(nthreads)
    pending = any(t -> point_key("threads", "igm", x, tool_name(t)) ∉ done, tools)
    pending || (say("  skip threads x=$(xkey(x))"); return)
    say("  threads x=$(xkey(x)) n=$(length(reads.gold))")
    spec = TimingSpec(; repeats = 1)
    for tool in tools
        key = point_key("threads", "igm", x, tool_name(tool))
        key in done && (say("    skip $(tool_name(tool))"); continue)
        tuned = with_threads(tool, nthreads)
        _pred, tr = annotate_timed(tuned, reads.sequences, reads.ids, gp, spec)
        say(@sprintf("    %s  %.1f reads/s  (%.2f s)", tool_name(tool), tr.seq_per_s, tr.wall_s))
        record_tool!(io, points, done, "threads", "igm", x, tool, tr.seq_per_s, NaN, NaN, NaN)
        publish!(points)
    end
end

function open_sensitivity(path::AbstractString)
    fresh = !isfile(path) || filesize(path) == 0
    io = open(path, fresh ? "w" : "a")
    if fresh
        println(io, join(("curve", "panel", "x", "tool", "y", "v", "d", "j"), '\t'))
        flush(io)
    end
    io
end

function main()
    mkpath(OUT)
    points = ingest_d_accuracy(D_ACCURACY)
    extra, done = load_sensitivity(SENSITIVITY)
    append!(points, extra)
    say("loaded $(length(points)) points, $(length(done)) sensitivity rows already done")
    publish!(points)
    gp = GermlinePaths(; v = V, d = D, j = J)
    db = IgSim.load_germline(; v = V, d = D, j = J)
    tools = base_tools()
    io = open_sensitivity(SENSITIVITY)
    for (i, rate) in enumerate(SHM_RATES)
        x = 100 * rate
        if all(t -> point_key("shm", "rate", x, tool_name(t)) in done, tools)
            say("skip shm x=$(xkey(x))")
            continue
        end
        say("simulate SHM $(xkey(x))%")
        gen = IgSim.ReadGenerator(db; params = shm_params(rate))
        reads = draw_n(gen, MersenneTwister(100 + i), N, "shm_$(xkey(x))")
        score_accuracy!(io, points, done, tools, gp, "shm", "rate", x, reads)
    end
    thread_pending = any(n -> any(t -> point_key("threads", "igm", Float64(n), tool_name(t)) ∉ done, tools),
                         THREAD_COUNTS)
    if thread_pending
        say("simulate IgM panel for the thread sweep")
        gen = IgSim.ReadGenerator(db; params = igm_bench_params())
        reads = draw_n(gen, MersenneTwister(7), N, "threads")
        for nthreads in THREAD_COUNTS
            score_threads!(io, points, done, tools, gp, reads, nthreads)
        end
    else
        say("thread sweep already complete")
    end
    close(io)
    publish!(points)
    say("done")
end

main()
