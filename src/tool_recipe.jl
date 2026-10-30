# tool_recipe.jl — Exact CLI recipes for report / viewer / manual replay.

"""
    tool_recipe(tool; query, out, germline, workdir) -> Dict

Paste-ready shell commands for one annotator (absolute paths, no placeholders).

Keys: `name`, `threads`, `prep`, `timed`, `post`, `notes`, `script` (full
bash script joining prep+timed+post).
"""
function tool_recipe end

"""Shell-quote one argument for paste-ready bash."""
function sh_quote(s::AbstractString)
    t = String(s)
    return occursin(r"[^\w@%+=:,./-]", t) ? "'" * replace(t, "'" => "'\\''") * "'" : t
end

sh_join(parts) = join(sh_quote.(string.(parts)), ' ')

function resolve_on_path(name::AbstractString)
    p = Sys.which(String(name))
    isnothing(p) && return String(name)
    return p
end

function resolve_igblast_bins()
    ig = resolve_on_path("igblastn")
    mb = resolve_on_path("makeblastdb")
    # Prefer Julia artifact next to a known igblastn if PATH has a stub.
    for root in readdir(joinpath(homedir(), ".julia", "artifacts"); join = true)
        cand = joinpath(root, "ncbi-igblast-1.22.0", "bin", "igblastn")
        if isfile(cand)
            ig = cand
            mb = joinpath(dirname(cand), "makeblastdb")
            break
        end
    end
    ig, mb
end

tool_recipe(a::AbstractAnnotator; kwargs...) = Dict{String,Any}(
    "name" => tool_name(a),
    "threads" => nothing,
    "prep" => String[],
    "timed" => String["# no CLI recipe for $(typeof(a))"],
    "post" => String[],
    "notes" => "",
    "script" => "",
)

function tool_recipe(a::CallableAnnotator; kwargs...)
    Dict{String,Any}(
        "name" => tool_name(a),
        "threads" => nothing,
        "prep" => String[],
        "timed" => String["# CallableAnnotator($(tool_name(a))) — Julia callback"],
        "post" => String[],
        "notes" => "Custom Julia callable; no shell command.",
        "script" => "",
    )
end

function tool_recipe(a::FakeAnnotator; kwargs...)
    Dict{String,Any}(
        "name" => tool_name(a),
        "threads" => nothing,
        "prep" => String[],
        "timed" => String["# FakeAnnotator"],
        "post" => String[],
        "notes" => "Test stub.",
        "script" => "",
    )
end

function recipe_script(name, prep, timed, post, notes)
    io = IOBuffer()
    println(io, "#!/usr/bin/env bash")
    println(io, "set -euo pipefail")
    println(io, "# IgBench recipe: ", name)
    isempty(notes) || println(io, "# ", notes)
    println(io)
    println(io, "# --- prep (outside timed window) ---")
    for line in prep
        println(io, line)
    end
    println(io)
    println(io, "# --- timed ---")
    for line in timed
        println(io, line)
    end
    if !isempty(post)
        println(io)
        println(io, "# --- post (outside timed window) ---")
        for line in post
            println(io, line)
        end
    end
    String(take!(io))
end

function finalize_recipe(name, threads, prep, timed, post, notes)
    Dict{String,Any}(
        "name" => name,
        "threads" => threads,
        "prep" => prep,
        "timed" => timed,
        "post" => post,
        "notes" => notes,
        "script" => recipe_script(name, prep, timed, post, notes),
    )
end

function tool_recipe(a::SwiftIGAnnotator;
                     query::AbstractString = "query.fasta",
                     out::AbstractString = "out.tsv",
                     germline::Union{Nothing,GermlinePaths} = nothing, kwargs...)
    bin = try
        resolve_swiftig_bin(a)
    catch
        abspath(a.bin)
    end
    parts = String[String(x) for x in a.extra_args]
    prep = String[]
    timed = String[]
    if any(==("--prepared-reference"), parts)
        i = findfirst(==("--prepared-reference"), parts)
        pref = (!isnothing(i) && i < length(parts)) ? parts[i + 1] : ""
        if !isnothing(germline) && !isempty(pref)
            push!(prep, sh_join([bin, "prepare-reference",
                                 "-germline_db_V", germline.v,
                                 "-germline_db_D", something(germline.d, ""),
                                 "-germline_db_J", germline.j,
                                 "-organism", "rhesus_monkey",
                                 "-ig_seqtype", "Ig",
                                 "--out-prefix", replace(pref, r"\.swig-reference\.json$" => "")]))
            push!(prep, "# writes $pref (skip if already present)")
        elseif !isempty(pref)
            push!(prep, "# prepared-reference already at $pref")
        end
        cmd_parts = String[bin]
        append!(cmd_parts, parts)
        append!(cmd_parts, ["-query", String(query), "-out", String(out),
                            "-outfmt", "19", "-num_threads", string(a.threads)])
        push!(timed, sh_join(cmd_parts))
    else
        isnothing(germline) &&
            return finalize_recipe(tool_name(a), a.threads, String[],
                                   String["# need germline= for SwiftIG recipe"],
                                   String[], "")
        cmd_parts = String[bin]
        append!(cmd_parts, parts)
        append!(cmd_parts, ["-query", String(query),
                            "-germline_db_V", germline.v,
                            "-germline_db_D", something(germline.d, ""),
                            "-germline_db_J", germline.j,
                            "-out", String(out), "-outfmt", "19",
                            "-num_threads", string(a.threads)])
        push!(timed, sh_join(cmd_parts))
    end
    finalize_recipe(tool_name(a), a.threads, prep, timed, String[],
                    "Wall clock = this CLI (Julia AIRR parse is tiny). Prep is outside the clock.")
end

function tool_recipe(a::MiXCRAnnotator;
                     query::AbstractString = "query.fasta",
                     out::AbstractString = "out.airr.tsv",
                     germline::Union{Nothing,GermlinePaths} = nothing,
                     taxon_id::Integer = 9544, kwargs...)
    bin = try
        resolve_mixcr_bin(a)
    catch
        abspath(a.bin)
    end
    lib_name = mixcr_library_name(a.library)
    lib_file = something(mixcr_library_file(a.library), abspath(a.library))
    prep = String[]
    if !isnothing(germline)
        push!(prep, "mkdir -p $(sh_quote(dirname(lib_file)))")
        push!(prep, sh_join([bin, "buildLibrary",
                             "--v-genes-from-fasta", germline.v,
                             "--v-gene-feature", "VRegion",
                             "--d-genes-from-fasta", something(germline.d, ""),
                             "--j-genes-from-fasta", germline.j,
                             "--chain", "IGH",
                             "--taxon-id", string(taxon_id),
                             "--species", a.species,
                             lib_file]))
        push!(prep, "# skip buildLibrary if $(lib_file) already exists")
    else
        push!(prep, "# library file: $lib_file")
    end
    # MiXCR finds libraries by name in the cwd — copy then align.
    push!(prep, "cp -f $(sh_quote(lib_file)) ./$(sh_quote(basename(lib_file)))")
    align_parts = String[bin, "align",
                         "--preset", a.preset,
                         "--species", a.species,
                         "--library", lib_name,
                         "--dna",
                         "--threads", string(a.threads),
                         "--write-all",
                         "--assemble-clonotypes-by", a.assemble_by,
                         "--trimming-quality-threshold", "0"]
    has_left = any(arg -> startswith(arg, "--rigid-left") || startswith(arg, "--floating-left"),
                   a.extra_args)
    has_right = any(arg -> startswith(arg, "--rigid-right") || startswith(arg, "--floating-right"),
                    a.extra_args)
    has_left || push!(align_parts, "--floating-left-alignment-boundary")
    has_right || append!(align_parts, ["--floating-right-alignment-boundary", "J"])
    append!(align_parts, String.(a.extra_args))
    append!(align_parts, ["--force-overwrite", String(query), "alignments.vdjca"])
    timed = String[sh_join(align_parts)]
    post = String[sh_join([bin, "exportAirr", "--force-overwrite",
                           "alignments.vdjca", String(out)])]
    finalize_recipe(tool_name(a), a.threads, prep, timed, post,
                    "Wall clock = mixcr align only. buildLibrary + exportAirr are outside the clock. Needs MI_LICENSE / MI_LICENSE_FILE.")
end

function tool_recipe(a::VdjAssignAnnotator;
                     query::AbstractString = "query.fasta",
                     out::AbstractString = "calls.tsv",
                     germline::Union{Nothing,GermlinePaths} = nothing, kwargs...)
    bin = vdj_assign_bin_for_recipe(a)
    isnothing(germline) &&
        return finalize_recipe(tool_name(a), a.threads, String[],
                               String["# need germline= for vdj-assign recipe"],
                               String[], "")
    timed = String[sh_join(vdj_assign_args(a, bin, germline, String(query))) *
                   " > " * sh_quote(String(out))]
    finalize_recipe(tool_name(a), a.threads, String[], timed, String[],
                    "Wall clock = the vdj-assign process (germline load + assignment + AIRR stdout). Julia FASTA write and TSV parse are outside the clock.")
end

function tool_recipe(a::IgBLASTAnnotator;
                     query::AbstractString = "query.fasta",
                     out::AbstractString = "out.tsv",
                     germline::Union{Nothing,GermlinePaths} = nothing, kwargs...)
    igblastn, makeblastdb = resolve_igblast_bins()
    org = a.organism_param
    aux = a.aux
    th = a.num_threads
    params = merge(Dict("organism" => String(org), "domain_system" => "imgt"),
                   a.additional_params)
    isnothing(germline) &&
        return finalize_recipe(tool_name(a), th, String[],
                               String["# need germline= for IgBLAST recipe"],
                               String[], "")
    dbdir = "igblast_dbs"
    prep = String[
        "mkdir -p $dbdir",
        sh_join([makeblastdb, "-in", germline.v, "-dbtype", "nucl",
                 "-parse_seqids", "-out", "$dbdir/V"]),
        sh_join([makeblastdb, "-in", something(germline.d, ""), "-dbtype", "nucl",
                 "-parse_seqids", "-out", "$dbdir/D"]),
        sh_join([makeblastdb, "-in", germline.j, "-dbtype", "nucl",
                 "-parse_seqids", "-out", "$dbdir/J"]),
    ]
    parts = String[igblastn,
                   "-germline_db_V", "$dbdir/V",
                   "-germline_db_D", "$dbdir/D",
                   "-germline_db_J", "$dbdir/J",
                   "-query", String(query),
                   "-outfmt", "19",
                   "-num_threads", string(th),
                   "-out", String(out)]
    isempty(aux) || append!(parts, ["-auxiliary_data", aux])
    for (k, v) in sort!(collect(params); by = first)
        append!(parts, ["-$k", v])
    end
    timed = String[sh_join(parts)]
    finalize_recipe(tool_name(a), th, prep, timed, String[],
                    "Wall clock = igblastn only. makeblastdb lines are prep (outside the clock).")
end

"""Format recipes as a shell-oriented markdown document."""
function format_tool_commands(recipes::AbstractVector)
    io = IOBuffer()
    println(io, "# Tool commands (paste-ready)")
    println(io)
    println(io, "Each block is a real bash command with absolute paths from this run.")
    println(io, "Put your reads in `query.fasta` (or edit `-query`), then paste prep → timed → post.")
    println(io, "Per-tool scripts: `commands/<tool>.sh`.")
    println(io)
    for r in recipes
        println(io, "## ", r["name"])
        println(io)
        th = r["threads"]
        !isnothing(th) && println(io, "threads: ", th)
        notes = String(get(r, "notes", ""))
        !isempty(notes) && println(io, "\n", notes, "\n")
        prep = get(r, "prep", String[])
        if !isempty(prep)
            println(io, "### Prep (untimed)")
            println(io, "```bash")
            for line in prep
                println(io, line)
            end
            println(io, "```")
            println(io)
        end
        println(io, "### Timed")
        println(io, "```bash")
        for line in get(r, "timed", String[])
            println(io, line)
        end
        println(io, "```")
        println(io)
        post = get(r, "post", String[])
        if !isempty(post)
            println(io, "### Post (outside timed window)")
            println(io, "```bash")
            for line in post
                println(io, line)
            end
            println(io, "```")
            println(io)
        end
        script = String(get(r, "script", ""))
        if !isempty(script)
            println(io, "### Full script")
            println(io, "```bash")
            print(io, script)
            println(io, "```")
            println(io)
        end
    end
    String(take!(io))
end

function write_tool_commands!(store::DirectoryRunStore, recipes::AbstractVector)
    dest = joinpath(store.root, "commands.md")
    open(dest, "w") do io
        write(io, format_tool_commands(recipes))
    end
    cdir = joinpath(store.root, "commands")
    mkpath(cdir)
    for r in recipes
        script = String(get(r, "script", ""))
        isempty(script) && continue
        safe = replace(String(r["name"]), r"[^\w\.-]" => "_")
        path = joinpath(cdir, safe * ".sh")
        open(path, "w") do io
            write(io, script)
        end
        chmod(path, 0o755)
    end
    dest
end

write_tool_commands!(::NullRunStore, _) = nothing
