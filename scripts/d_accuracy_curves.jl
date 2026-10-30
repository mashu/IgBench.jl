#!/usr/bin/env julia
# D allele accuracy vs missing-D rate, and vs minimum remaining D length.
#
# Same rhesus germlines, SHM, and indel gate as examples/compare_igblast_swig.jl.
# Tandem DD is off, so a present D is one allele. Missing-D mixes are built from
# two pools: reads whose D remnant survived trimming, and reads simulated with
# no D. The length curve keeps every read and rejects remnants shorter than L.

using IgBench
using IgSim
using Random

IgBench.load_igblast_extension!()

const N = parse(Int, get(ENV, "IGBENCH_N", "8000"))
const THREADS = parse(Int, get(ENV, "IGBENCH_THREADS", "8"))
const INDEL_P = 0.003
const ROOT = dirname(@__DIR__)
const OUT = get(ENV, "IGBENCH_OUT", joinpath(ROOT, "runs", "full", "d_curves_v0.39.2"))
const V = get(ENV, "IGBENCH_V", "/home/mateusz/Mac-IgBLAST/data/Macaca_mulatta_V.fasta")
const D = get(ENV, "IGBENCH_D", "/home/mateusz/Mac-IgBLAST/data/Macaca_mulatta_D.fasta")
const J = get(ENV, "IGBENCH_J", "/home/mateusz/Mac-IgBLAST/data/Macaca_mulatta_J.fasta")
const AUX = get(ENV, "IGBENCH_AUX", "/home/mateusz/Mac-IgBLAST/data/rhesus_monkey_gl.aux")
const SWIG_BIN = joinpath(ROOT, "deps", "swig", "v0.39.2", "swig-cli-linux-x64-modern")
const SWIG_PREP = joinpath(ROOT, "deps", "swig", "refs", "v0.39.2", "rhesus_monkey.swig-reference.json")
const MIXCR_BIN = joinpath(ROOT, "deps", "mixcr", "v4.7.0", "mixcr")
const MIXCR_LIB = joinpath(ROOT, "deps", "mixcr", "libs", "v4.7.0", "rhesus_monkey", "rhesus_monkey-IGH.json.gz")

const MISSING_FRAC = [0.0, 0.05, 0.10, 0.25, 0.50, 0.75, 1.0]
const MIN_D_NT = [1, 4, 8, 12, 16, 20]

struct ScoredReads
    gold::Vector{CallRecord}
    sequences::Vector{String}
    ids::Vector{String}
    missing_frac::Float64
    min_present_d::Int
    median_present_d::Int
end

function bench_params(isotype::AbstractString; include_d::Float64)
    indel = IgSim.train_params().indel_rate
    shm = isotype == "igg" ? IgSim.shm_igg() : IgSim.shm_igm()
    IgSim.train_params(;
        body_error_rate = shm,
        indel_rate = IgSim.GatedRate(INDEL_P, indel.rate),
        include_d = IgSim.Bernoulli(include_d),
        include_dd = IgSim.Bernoulli(0.0),
    )
end

function d_nt(r::IgSim.LabeledRead)
    length(r.spans.d)
end

function gold_record(r::IgSim.LabeledRead, id::AbstractString)
    sp = r.spans
    dcall = ismissing(r.d_call) ? "" : String(r.d_call)
    CallRecord(String(id), r.sequence, r.v_call, dcall, r.j_call,
               IgBench.Span(sp.v.start, sp.v.stop),
               IgBench.Span(sp.d.start, sp.d.stop),
               IgBench.Span(sp.j.start, sp.j.stop))
end

function draw_until(gen, rng, n::Int, accept)
    out = Vector{IgSim.LabeledRead}(undef, n)
    filled = 0
    attempts = 0
    limit = max(n * 40, 1000)
    while filled < n
        attempts += 1
        attempts > limit && error("rejection sampling stalled after $attempts draws")
        r = gen(rng)
        accept(r) || continue
        filled += 1
        out[filled] = r
    end
    out
end

function pack_reads(reads::Vector{IgSim.LabeledRead}, prefix::AbstractString)
    n = length(reads)
    gold = Vector{CallRecord}(undef, n)
    seqs = Vector{String}(undef, n)
    ids = Vector{String}(undef, n)
    present = Int[]
    for i in 1:n
        ids[i] = string(prefix, "_", i)
        gold[i] = gold_record(reads[i], ids[i])
        seqs[i] = reads[i].sequence
        nt = d_nt(reads[i])
        nt > 0 && push!(present, nt)
    end
    missing = n == 0 ? 0.0 : count(r -> d_nt(r) == 0, reads) / n
    if isempty(present)
        return ScoredReads(gold, seqs, ids, missing, 0, 0)
    end
    sorted = sort(present)
    ScoredReads(gold, seqs, ids, missing, sorted[1], sorted[(end + 1) ÷ 2])
end

function mix_missing(has_d, no_d, frac::Float64, rng)
    n_miss = round(Int, frac * length(has_d))
    n_miss = clamp(n_miss, 0, length(no_d))
    n_has = length(has_d) - n_miss
    n_has <= length(has_d) || error("not enough D-present reads")
    reads = vcat(has_d[1:n_has], no_d[1:n_miss])
    shuffle!(rng, reads)
    reads
end

function d_stats(pred::Vector{CallRecord}, gold::Vector{CallRecord})
    n = length(gold)
    score = 0.0
    present_score = 0.0
    n_present = 0
    n_miss = 0
    n_absent = 0
    n_fp = 0
    for i in 1:n
        g = gold[i].d_call
        p = pred[i].d_call
        s = allele_score(p, g)
        score += s
        if call_field_empty(g)
            n_absent += 1
            call_field_empty(p) || (n_fp += 1)
        else
            n_present += 1
            present_score += s
            call_field_empty(p) && (n_miss += 1)
        end
    end
    (
        accuracy = score / n,
        accuracy_present = n_present == 0 ? NaN : present_score / n_present,
        miss_rate = n_present == 0 ? NaN : n_miss / n_present,
        fp_rate = n_absent == 0 ? NaN : n_fp / n_absent,
    )
end

function write_row(io, curve, isotype, x, reads::ScoredReads, tool, stats)
    vals = (
        curve, isotype, x, reads.missing_frac, reads.min_present_d, reads.median_present_d,
        length(reads.gold), tool,
        stats.accuracy, stats.accuracy_present, stats.miss_rate, stats.fp_rate,
    )
    println(io, join(vals, '\t'))
    flush(io)
end

function completed_points(path::AbstractString)
    done = Set{Tuple{String,String,String}}()
    isfile(path) || return done
    counts = Dict{Tuple{String,String,String},Int}()
    open(path) do io
        header = readline(io)
        startswith(header, "curve\t") || return done
        for line in eachline(io)
            isempty(strip(line)) && continue
            parts = split(line, '\t')
            length(parts) < 3 && continue
            key = (String(parts[1]), String(parts[2]), String(parts[3]))
            counts[key] = get(counts, key, 0) + 1
        end
    end
    for (key, n) in counts
        n >= 3 && push!(done, key)
    end
    done
end

function score_panel(io, tools, gp, curve, isotype, x, reads::ScoredReads;
                     done = Set{Tuple{String,String,String}}())
    key = (curve, isotype, string(x))
    if key in done
        println("  skip ", curve, " ", isotype, " x=", x)
        return
    end
    println("  ", curve, " ", isotype, " x=", x,
            " missing=", round(reads.missing_frac; digits = 3),
            " minD=", reads.min_present_d, " medianD=", reads.median_present_d)
    for tool in tools
        pred = annotate(tool, reads.sequences, reads.ids, gp)
        stats = d_stats(pred, reads.gold)
        println("    ", tool_name(tool), "  D=", round(100 * stats.accuracy; digits = 2),
                "  present=", round(100 * stats.accuracy_present; digits = 2),
                "  miss=", round(100 * stats.miss_rate; digits = 2),
                "  fp=", round(100 * stats.fp_rate; digits = 2))
        write_row(io, curve, isotype, x, reads, tool_name(tool), stats)
    end
end

function main()
    isfile(SWIG_BIN) || error("missing swig binary $SWIG_BIN")
    isfile(SWIG_PREP) || error("missing prepared reference $SWIG_PREP")
    isfile(MIXCR_LIB) || error("missing MiXCR library $MIXCR_LIB")
    gp = GermlinePaths(; v = V, d = D, j = J)
    db = IgSim.load_germline(; v = V, d = D, j = J)
    tools = [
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
    mkpath(OUT)
    dest = joinpath(OUT, "d_accuracy.tsv")
    done = completed_points(dest)
    println("n ", N, " → ", dest, "  already done ", length(done))
    fresh = !isfile(dest) || filesize(dest) == 0
    open(dest, fresh ? "w" : "a") do io
        if fresh
            println(io, join((
                "curve", "isotype", "x", "missing_frac", "min_present_d", "median_present_d",
                "n", "tool", "d_accuracy", "d_accuracy_present", "miss_rate", "fp_rate",
            ), '\t'))
        end
        for isotype in ("igm", "igg")
            rng = MersenneTwister(isotype == "igm" ? 1 : 2)
            gen_has = IgSim.ReadGenerator(db; params = bench_params(isotype; include_d = 1.0))
            gen_no = IgSim.ReadGenerator(db; params = bench_params(isotype; include_d = 0.0))
            println(isotype, " pool: D present (remnant ≥ 1)")
            has_d = draw_until(gen_has, rng, N, r -> d_nt(r) >= 1)
            println(isotype, " pool: no D")
            no_d = draw_until(gen_no, rng, N, r -> d_nt(r) == 0)
            for frac in MISSING_FRAC
                reads = pack_reads(mix_missing(has_d, no_d, frac, rng),
                                   "miss_$(isotype)_$(frac)")
                score_panel(io, tools, gp, "missing", isotype, frac, reads; done)
            end
            for min_nt in MIN_D_NT
                ("min_length", isotype, string(min_nt)) in done && continue
                println(isotype, " pool: remnant ≥ ", min_nt)
                kept = draw_until(gen_has, rng, N, r -> d_nt(r) >= min_nt)
                reads = pack_reads(kept, "len_$(isotype)_$(min_nt)")
                score_panel(io, tools, gp, "min_length", isotype, min_nt, reads; done)
            end
        end
    end
    println("wrote ", dest)
end

main()
