# vdj_assign.jl — vdj-assign CLI annotator (no Julia package dependency).

"""
Annotate by shelling out to a `vdj-assign` binary.

Binary path: constructor argument, else `ENV["VDJ_ASSIGN_BIN"]`, else
`vdj-assign` on `PATH`. The package loads without the binary present;
`annotate` errors if it is missing.

Reads are written as FASTA. The timed window is the `vdj-assign` process
only (germline load, assignment, AIRR on stdout). Writing the query FASTA
and parsing the TSV in Julia sit outside the clock. There is no separate
database-prep step.

`--profile` defaults to `truth` (the CLI default). Other shipped profiles:
`r`, `igblast`, `sensitive-d`. `--threads 0` uses every core.
"""
struct VdjAssignAnnotator <: AbstractAnnotator
    name::String
    bin::String
    threads::Int
    profile::String
    extra_args::Vector{String}
end

const VDJ_ASSIGN_FIXED_OPTIONS = ("--v", "--d", "--j", "--profile", "--threads")

function reject_fixed_vdj_args(extra_args)
    for arg in extra_args
        flag = String(arg)
        for owned in VDJ_ASSIGN_FIXED_OPTIONS
            (flag == owned || startswith(flag, owned * "=")) &&
                error("VdjAssignAnnotator: pass $owned via keyword arguments, not extra_args")
        end
    end
end

function VdjAssignAnnotator(;
                            name::AbstractString = "vdj-assign",
                            bin::AbstractString = get(ENV, "VDJ_ASSIGN_BIN", "vdj-assign"),
                            threads::Integer = 8,
                            profile::AbstractString = get(ENV, "VDJ_ASSIGN_PROFILE", "truth"),
                            extra_args = String[])
    threads < 0 && error("VdjAssignAnnotator threads must be >= 0 (0 = all cores)")
    isempty(strip(String(profile))) && error("VdjAssignAnnotator profile must be non-empty")
    extras = String[String(a) for a in extra_args]
    reject_fixed_vdj_args(extras)
    VdjAssignAnnotator(String(name), String(bin), Int(threads), String(profile), extras)
end

tool_name(a::VdjAssignAnnotator) = a.name

function resolve_vdj_assign_bin(a::VdjAssignAnnotator)
    if isfile(a.bin)
        return abspath(a.bin)
    end
    found = Sys.which(a.bin)
    isnothing(found) &&
        error("vdj-assign binary not found at '$(a.bin)' (set VDJ_ASSIGN_BIN or pass bin=)")
    found
end

"""Binary path for a paste-ready recipe; does not require the file to exist."""
function vdj_assign_bin_for_recipe(a::VdjAssignAnnotator)
    isfile(a.bin) && return abspath(a.bin)
    found = Sys.which(a.bin)
    isnothing(found) ? a.bin : found
end

function append_germline_d!(args::Vector{String}, ::Nothing)
    args
end

function append_germline_d!(args::Vector{String}, d::AbstractString)
    push!(args, "--d", String(d))
    args
end

"""CLI argv for one `vdj-assign` invocation (stdout is the AIRR TSV)."""
function vdj_assign_args(a::VdjAssignAnnotator, bin::AbstractString,
                         germline::GermlinePaths, query::AbstractString)
    args = String[String(bin),
                  "--v", germline.v,
                  "--j", germline.j,
                  "--profile", a.profile,
                  "--threads", string(a.threads)]
    append_germline_d!(args, germline.d)
    append!(args, a.extra_args)
    push!(args, String(query))
    args
end

vdj_assign_command(a::VdjAssignAnnotator, bin::AbstractString,
                   germline::GermlinePaths, query::AbstractString) =
    Cmd(vdj_assign_args(a, bin, germline, query))

function write_vdj_query_fasta(path::AbstractString, sequences, ids)
    open(path, "w") do io
        for (id, seq) in zip(ids, sequences)
            println(io, '>', id)
            println(io, seq)
        end
    end
    path
end

"""Place parsed AIRR rows back onto the input ids (missing calls stay empty)."""
function align_vdj_records(parsed::Vector{CallRecord}, ids, sequences)
    n = length(ids)
    by_id = Dict(r.sequence_id => r for r in parsed)
    out = Vector{CallRecord}(undef, n)
    for i in 1:n
        key = String(ids[i])
        r = get(by_id, key, nothing)
        if isnothing(r)
            out[i] = CallRecord(key, sequences[i], "", "", "")
        else
            out[i] = CallRecord(key, sequences[i], r.v_call, r.d_call, r.j_call,
                                r.v_span, r.d_span, r.j_span, r.c_call, r.c_span, r.regions)
        end
    end
    out
end

"""
Run `vdj-assign` once. Returns records and the process wall-clock seconds
(query FASTA write and Julia parse excluded).
"""
function run_vdj_assign(a::VdjAssignAnnotator, sequences, ids, germline::GermlinePaths)
    n = length(ids)
    length(sequences) == n || error("sequences/ids length mismatch")
    bin = resolve_vdj_assign_bin(a)
    mktempdir() do dir
        query = joinpath(dir, "query.fasta")
        out_tsv = joinpath(dir, "calls.tsv")
        write_vdj_query_fasta(query, sequences, ids)
        cmd = vdj_assign_command(a, bin, germline, query)
        err = IOBuffer()
        t0 = time_ns()
        ok = success(pipeline(cmd, stdout = out_tsv, stderr = err))
        wall = (time_ns() - t0) / 1e9
        ok || error("vdj-assign failed:\n$(String(take!(err)))")
        parsed = read_airr_calls(out_tsv; max_rows = nothing, skip_nonproductive = false)
        align_vdj_records(parsed, ids, sequences), wall
    end
end

function annotate(a::VdjAssignAnnotator, sequences, ids, germline::GermlinePaths; kwargs...)
    first(run_vdj_assign(a, sequences, ids, germline))
end
