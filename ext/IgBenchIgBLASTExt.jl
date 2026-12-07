module IgBenchIgBLASTExt

using IgBench
using IgBLAST

# Add a method to the parent hook (parent declares the function with no methods).
function IgBench.igblast_annotator_impl(;
                                        name::AbstractString = "igblast",
                                        organism_param::AbstractString = "human",
                                        num_threads::Integer = 8,
                                        additional_params::Dict{String,String} = Dict{String,String}(),
                                        aux::AbstractString = "",
                                        kwargs...)
    isempty(kwargs) ||
        error("unknown IgBLASTAnnotator keyword(s): $(join(keys(kwargs), ", "))")
    IgBench.IgBLASTAnnotator(String(name), String(organism_param), Int(num_threads),
                             additional_params, String(aux))
end

function write_query_fasta(dir::AbstractString, sequences, ids)
    query = joinpath(dir, "query.fasta")
    open(query, "w") do io
        for (id, seq) in zip(ids, sequences)
            println(io, '>', id)
            println(io, seq)
        end
    end
    query, joinpath(dir, "out.tsv")
end

function records_aligned(ids, sequences, out_tsv::AbstractString)
    n = length(ids)
    parsed = IgBench.read_airr_calls(out_tsv; max_rows = nothing, skip_nonproductive = false)
    by_id = Dict(r.sequence_id => r for r in parsed)
    out = Vector{IgBench.CallRecord}(undef, n)
    for i in 1:n
        r = get(by_id, String(ids[i]), nothing)
        if isnothing(r)
            out[i] = IgBench.CallRecord(ids[i], sequences[i], "", "", "")
        else
            out[i] = r
        end
    end
    out
end

function igblast_params(a::IgBench.IgBLASTAnnotator)
    merge(Dict("organism" => String(a.organism_param),
               "domain_system" => "imgt"),
          a.additional_params)
end

# makeblastdb rejects a 0-byte FASTA; this decoy builds a D DB that never matches.
const EMPTY_D_FASTA = joinpath(dirname(dirname(@__FILE__)), "deps", "igblast", "empty_D.fasta")

function igblast_d_fasta(germline::IgBench.GermlinePaths)
    d = germline.d
    if isnothing(d) || !isfile(d) || filesize(d) == 0
        isfile(EMPTY_D_FASTA) || error("missing empty D FASTA for light-chain IgBLAST: $EMPTY_D_FASTA")
        return EMPTY_D_FASTA
    end
    d
end

function with_prepared_igblast(f, a::IgBench.IgBLASTAnnotator, germline::IgBench.GermlinePaths)
    dbs = IgBLAST.VDJGermlines(germline.v, igblast_d_fasta(germline), germline.j)
    params = igblast_params(a)
    with_prepared_igblast(f, a, dbs, params, a.aux)
end

function with_prepared_igblast(f, a::IgBench.IgBLASTAnnotator, dbs, params, aux::AbstractString)
    isempty(aux) && return IgBLAST.prepare(IgBLAST.IgBLASTn, dbs;
                                           additional_params = params,
                                           num_threads = a.num_threads) do ig
        f(ig)
    end
    IgBLAST.prepare(IgBLAST.IgBLASTn, dbs;
                    aux = aux,
                    additional_params = params,
                    num_threads = a.num_threads) do ig
        f(ig)
    end
end

function IgBench.annotate(a::IgBench.IgBLASTAnnotator, sequences, ids,
                          germline::IgBench.GermlinePaths; kwargs...)
    n = length(ids)
    length(sequences) == n || error("sequences/ids length mismatch")
    mktempdir() do dir
        query, out_tsv = write_query_fasta(dir, sequences, ids)
        with_prepared_igblast(a, germline) do ig
            ig(query, out_tsv)
        end
        records_aligned(ids, sequences, out_tsv)
    end
end

function IgBench.annotate_timed(a::IgBench.IgBLASTAnnotator, sequences, ids,
                                germline::IgBench.GermlinePaths,
                                spec::IgBench.TimingSpec; kwargs...)
    n = length(ids)
    length(sequences) == n || error("sequences/ids length mismatch")
    mktempdir() do dir
        query, out_tsv = write_query_fasta(dir, sequences, ids)
        wall = with_prepared_igblast(a, germline) do ig
            t0 = time_ns()
            run(IgBLAST.command(ig, query, out_tsv))
            (time_ns() - t0) / 1e9
        end
        rows = records_aligned(ids, sequences, out_tsv)
        if spec.repeats <= 0
            return rows, IgBench.TimingResult(IgBench.tool_name(a), wall, n, NaN)
        end
        sps = wall > 0 ? n / wall : Inf
        rows, IgBench.TimingResult(IgBench.tool_name(a), wall, n, sps)
    end
end

end # module
