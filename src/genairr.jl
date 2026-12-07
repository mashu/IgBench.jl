# genairr.jl — GenAIRR panel load (Python helper → AIRR gold).

function genairr_panel_id(source::GenAIRRSource)
    sim_panel_id(source.id, source.db_label, :all) * constant_panel_tag(source.constant)
end

function genairr_germline_paths(source::GenAIRRSource)
    dpath = joinpath(source.germline_dir, "D.fasta")
    # Light-chain configs export an empty D.fasta; treat as absent.
    d = (isfile(dpath) && filesize(dpath) > 0) ? dpath : nothing
    GermlinePaths(;
        v = joinpath(source.germline_dir, "V.fasta"),
        d = d,
        j = joinpath(source.germline_dir, "J.fasta"),
    )
end

function genairr_aux_path(source::GenAIRRSource)
    joinpath(source.germline_dir, "gl.aux")
end

function run_genairr_cmd(src::GenAIRRSource, args::Vector{String})
    isfile(src.script) ||
        error("GenAIRR helper missing: $(src.script). Expected scripts/genairr_simulate.py")
    cmd = Cmd(String[src.python, src.script, args...])
    err = IOBuffer()
    ok = success(pipeline(cmd; stderr = err))
    ok || error("GenAIRR helper failed ($(src.python) $(src.script)):\n$(String(take!(err)))")
    nothing
end

"""Export V/D/J (+ aux) once into `source.germline_dir`."""
function ensure_genairr_germline!(source::GenAIRRSource)
    stamp = joinpath(source.germline_dir, "manifest.txt")
    gp = genairr_germline_paths(source)
    if isfile(gp.v) && isfile(gp.j) && isfile(stamp)
        return gp
    end
    mkpath(source.germline_dir)
    run_genairr_cmd(source, String[
        "export-germline",
        "--config", source.config,
        "--out-dir", source.germline_dir,
    ])
    # Recompute after export (D may have been absent before the write).
    gp = genairr_germline_paths(source)
    isfile(gp.v) && isfile(gp.j) ||
        error("GenAIRR export-germline did not write FASTA under $(source.germline_dir)")
    gp
end

"""Simulate AIRR TSV.gz for this source into `out_path`."""
function simulate_genairr_airr!(source::GenAIRRSource, out_path::AbstractString;
                                n::Integer = source.n)
    mkpath(dirname(out_path))
    args = String[
        "simulate",
        "--config", source.config,
        "--n", string(Int(n)),
        "--seed", string(source.seed),
        "--shm-rate", string(source.shm_rate),
        "--indel-p", string(source.indel_p),
        "--mutation-model", source.mutation_model,
        "--flank3", string(source.flank3),
        "--out", String(out_path),
    ]
    if !isempty(source.scenario)
        push!(args, "--scenario", source.scenario)
    end
    if source.productive_only
        push!(args, "--productive-only")
    else
        push!(args, "--no-productive-only")
    end
    run_genairr_cmd(source, args)
    isfile(out_path) || error("GenAIRR simulate did not write $out_path")
    nothing
end

function apply_constant_to_records(rows::Vector{CallRecord}, lib,
                                   seed::Integer)
    rng = MersenneTwister(seed ⊻ CONSTANT_STREAM)
    out = Vector{CallRecord}(undef, length(rows))
    for i in eachindex(rows)
        r = rows[i]
        placed = place_constant(r.sequence, r.j_span, lib, rng)
        out[i] = CallRecord(r.sequence_id, placed.sequence,
                            r.v_call, r.d_call, r.j_call,
                            r.v_span, r.d_span, r.j_span,
                            placed.allele, placed.span, r.regions)
    end
    out
end

"""
GenAIRR gold panel: simulate via Python, validate alleles against exported
FASTA, optionally place secreted C (IgBench `place_constant`).
"""
struct GenAIRRPanel <: AbstractPanel
    id::String
    source::GenAIRRSource
    n::Int
end

function GenAIRRPanel(source::GenAIRRSource; n::Union{Nothing,Integer} = nothing)
    GenAIRRPanel(genairr_panel_id(source), source, isnothing(n) ? source.n : Int(n))
end

function load_panel(p::GenAIRRPanel)
    src = p.source
    gp = ensure_genairr_germline!(src)
    airr_path = joinpath(mktempdir(), "genairr_$(src.id).airr.tsv.gz")
    simulate_genairr_airr!(src, airr_path; n = p.n)
    rows = read_airr_calls(airr_path; max_rows = p.n, skip_nonproductive = false)
    length(rows) == p.n ||
        error("GenAIRR panel $(p.id): expected $(p.n) rows, got $(length(rows))")
    renamed = Vector{CallRecord}(undef, length(rows))
    for i in eachindex(rows)
        r = rows[i]
        renamed[i] = CallRecord("$(p.id)_$i", r.sequence, r.v_call, r.d_call, r.j_call,
                                r.v_span, r.d_span, r.j_span, r.c_call, r.c_span, r.regions)
    end
    gold = apply_constant_to_records(renamed, src.constant, src.seed)
    names = germline_allele_names(gp)
    validate_gold_calls!(gold, names, p.id)
    seqs = String[r.sequence for r in gold]
    ids = String[r.sequence_id for r in gold]
    meta = Dict{String,Any}(
        "kind" => "genairr",
        "sim_set" => "all",
        "db_label" => src.db_label,
        "assign_v" => gp.v,
        "assign_d" => gp.d,
        "assign_j" => gp.j,
        "sim_v" => gp.v,
        "sim_d" => gp.d,
        "sim_j" => gp.j,
        "species" => src.species,
        "organism_param" => src.organism_param,
        "n" => length(seqs),
        "seed" => src.seed,
        "source_id" => src.id,
        "has_gold" => true,
        "genairr_config" => src.config,
        "shm_rate" => src.shm_rate,
        "indel_p" => src.indel_p,
        "scenario" => src.scenario,
        "mutation_model" => src.mutation_model,
        "flank3" => src.flank3,
        "germline_dir" => src.germline_dir,
    )
    !isempty(src.label) && (meta["label"] = src.label)
    write_constant_meta!(meta, src.constant)
    PanelData(p.id, src.species, gp, seqs, ids, gold, meta)
end

function panel_for_mode(p::GenAIRRPanel, mode::RunMode)
    n_eff = effective_n(mode, p.n)
    n_eff == p.n ? p : GenAIRRPanel(p.source; n = n_eff)
end

panel_germline(p::GenAIRRPanel) = genairr_germline_paths(p.source)
panel_species(p::GenAIRRPanel) = p.source.species
panel_report_label(p::GenAIRRPanel) = p.source.label
