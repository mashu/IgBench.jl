# mixcr.jl — MiXCR CLI annotator (no Julia package dependency).

"""
Annotate by shelling out to a MiXCR binary (`align` → `exportAirr`).

Binary path: constructor argument, else `ENV["MIXCR_BIN"]`, else `"mixcr"` on
`PATH`. Package loads without the binary present; `annotate` errors if missing.

Requires a MiXCR license via `ENV["MI_LICENSE"]` or `ENV["MI_LICENSE_FILE"]`
(or a `mi.license` file next to the binary / in the home directory). Library build
(`buildLibrary`) is the caller's responsibility — pass a prepared `library`
name or path (same pattern as SwiftIG prepared-reference).

MiXCR ≥4.7 `generic-amplicon` requires material (`--rna`/`--dna`), left/right
alignment boundaries, and `--assemble-clonotypes-by` even for align-only runs
(we never run `assemble`; the flag only satisfies preset validation).
Default material is `--rna` (enables CExon1 C calling). Boundaries default to
floating left and floating right J unless `extra_args` sets them (IGH+C panels
pass `--floating-right-alignment-boundary C`).
AIRR `sequence_id` values are remapped from MiXCR `read.N` indices back to
the input ids (order-preserving).
"""
struct MiXCRAnnotator <: AbstractAnnotator
    name::String
    bin::String
    species::String
    library::String
    preset::String
    assemble_by::String
    threads::Int
    extra_args::Vector{String}
end

function MiXCRAnnotator(;
                        name::AbstractString = "mixcr",
                        bin::AbstractString = get(ENV, "MIXCR_BIN", "mixcr"),
                        species::AbstractString = "human",
                        library::AbstractString = "",
                        preset::AbstractString = "generic-amplicon",
                        assemble_by::AbstractString = "CDR3",
                        threads::Integer = 8,
                        extra_args = String[])
    isempty(strip(String(library))) &&
        error("MiXCRAnnotator requires library= (name or path to .json[.gz])")
    MiXCRAnnotator(String(name), String(bin), String(species), String(library),
                   String(preset), String(assemble_by), Int(threads),
                   String[String(a) for a in extra_args])
end

tool_name(a::MiXCRAnnotator) = a.name

function resolve_mixcr_bin(a::MiXCRAnnotator)
    if isfile(a.bin) || ispath(a.bin)
        return a.bin
    end
    path_env = get(ENV, "PATH", "")
    for dir in split(path_env, ':')
        cand = joinpath(dir, a.bin)
        isfile(cand) && return cand
    end
    error("MiXCR binary not found at '$(a.bin)' (set MIXCR_BIN or pass bin=)")
end

"""True if MiXCR can find a license via env or common license file locations."""
function mixcr_license_configured(bin::AbstractString = "")
    !isempty(strip(get(ENV, "MI_LICENSE", ""))) && return true
    lic_file = strip(get(ENV, "MI_LICENSE_FILE", ""))
    !isempty(lic_file) && isfile(lic_file) && return true
    isfile(joinpath(homedir(), "mi.license")) && return true
    isfile(joinpath(homedir(), ".mi.license")) && return true
    if !isempty(bin)
        d = isfile(bin) ? dirname(abspath(bin)) : ""
        !isempty(d) && isfile(joinpath(d, "mi.license")) && return true
    end
    false
end

function require_mixcr_license!(bin::AbstractString)
    mixcr_license_configured(bin) && return
    error("MiXCR license not found. Set MI_LICENSE or MI_LICENSE_FILE " *
          "(see https://mixcr.com/mixcr/getting-started/milm/).")
end

"""Library basename without `.json` / `.json.gz` (MiXCR `--library` name)."""
function mixcr_library_name(library::AbstractString)
    p = String(library)
    endswith(lowercase(p), ".json.gz") && return basename(p)[1:end - 8]
    endswith(lowercase(p), ".json") && return basename(p)[1:end - 5]
    basename(p)
end

function mixcr_library_file(library::AbstractString)
    p = String(library)
    isfile(p) && return abspath(p)
    for ext in (".json.gz", ".json")
        cand = p * ext
        isfile(cand) && return abspath(cand)
    end
    nothing
end

"""Map MiXCR AIRR `read.N` ids back to input ids by 0-based index."""
function remap_mixcr_records(parsed::Vector{CallRecord}, ids, sequences)
    n = length(ids)
    out = Vector{CallRecord}(undef, n)
    for i in 1:n
        out[i] = CallRecord(ids[i], sequences[i], "", "", "")
    end
    by_id = Dict(r.sequence_id => r for r in parsed)
    for i in 1:n
        key = String(ids[i])
        r = get(by_id, key, nothing)
        isnothing(r) || (out[i] = CallRecord(key, sequences[i], r.v_call, r.d_call, r.j_call,
                                             r.v_span, r.d_span, r.j_span, r.c_call, r.c_span,
                                             r.regions); continue)
        r = get(by_id, "read.$(i - 1)", nothing)
        isnothing(r) && continue
        out[i] = CallRecord(key, sequences[i], r.v_call, r.d_call, r.j_call,
                            r.v_span, r.d_span, r.j_span, r.c_call, r.c_span, r.regions)
    end
    out
end

function mixcr_align_cmd(a::MiXCRAnnotator, bin::AbstractString, lib_name::AbstractString,
                         query::AbstractString, vdjca::AbstractString)
    # Required generic-amplicon mixins only (--rna enables C; no trim override).
    align = `$bin align --preset $(a.preset) --species $(a.species) --library $lib_name --rna --threads $(a.threads) --write-all --assemble-clonotypes-by $(a.assemble_by)`
    has_left = any(arg -> startswith(arg, "--rigid-left") || startswith(arg, "--floating-left"),
                   a.extra_args)
    has_right = any(arg -> startswith(arg, "--rigid-right") || startswith(arg, "--floating-right"),
                    a.extra_args)
    has_left || (align = `$align --floating-left-alignment-boundary`)
    has_right || (align = `$align --floating-right-alignment-boundary J`)
    for arg in a.extra_args
        align = `$align $arg`
    end
    `$align --force-overwrite $query $vdjca`
end

function annotate(a::MiXCRAnnotator, sequences, ids, germline::GermlinePaths; kwargs...)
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
        success(pipeline(Cmd(align; dir = dir), stderr = err)) ||
            error("mixcr align failed:\n$(String(take!(err)))")
        # --from-alignment fills AIRR fwr/cdr sequences and coordinates.
        export_cmd = `$bin exportAirr --force-overwrite --from-alignment $vdjca $out_tsv`
        err2 = IOBuffer()
        success(pipeline(Cmd(export_cmd; dir = dir), stderr = err2)) ||
            error("mixcr exportAirr failed:\n$(String(take!(err2)))")
        isfile(out_tsv) || error("mixcr exportAirr did not write $out_tsv")
        parsed = read_airr_calls(out_tsv; max_rows = nothing, skip_nonproductive = false)
        remap_mixcr_records(parsed, ids, sequences)
    end
end
