# manifest.jl — Species-agnostic dataset description (paths only; nothing bundled).

"""
Real AIRR library: path + assign germlines + optional gold germlines.

`germline` is the FASTA given to tools (assign_db). `gold_germline` defaults to
the same paths; gold call tokens must be names in that FASTA.
"""
struct AirrSource
    id::String
    db_label::String
    path::String
    germline::GermlinePaths
    gold_germline::GermlinePaths
    species::String
    organism_param::String
    max_rows::Union{Nothing,Int}
    label::String
    use_gold::Bool
end

function AirrSource(;
                    id::AbstractString,
                    path::AbstractString,
                    germline::GermlinePaths,
                    species::AbstractString,
                    db_label::AbstractString = id,
                    gold_germline = nothing,
                    organism_param::AbstractString = species,
                    max_rows = nothing,
                    label::AbstractString = "",
                    use_gold::Bool = true)
    gold = isnothing(gold_germline) ? germline : gold_germline
    AirrSource(String(id), String(db_label), String(path), germline, gold,
               String(species), String(organism_param),
               isnothing(max_rows) ? nothing : Int(max_rows),
               String(label), use_gold)
end

"""
Simulated source: assign FASTA + holdout list + sample size.

`germline` is the FASTA given to tools (assign_db) and the parent DB IgSim
samples from. `sim_set` on the panel chooses which alleles are drawn.
"""
struct SimSource{F,C}
    id::String
    db_label::String
    germline::GermlinePaths
    species::String
    holdout_v::Vector{String}
    n::Int
    seed::Int
    label::String
    params_factory::F
    constant::C
end

function SimSource(;
                   id::AbstractString,
                   germline::GermlinePaths,
                   species::AbstractString,
                   db_label::AbstractString = id,
                   holdout_v = String[],
                   n::Integer = 512,
                   seed::Integer = 1,
                   label::AbstractString = "",
                   params_factory = IgSim.train_params,
                   constant = nothing)
    SimSource(String(id), String(db_label), germline, String(species),
              String[String(x) for x in holdout_v],
              Int(n), Int(seed), String(label), params_factory, constant)
end

"""
External GenAIRR simulation source (Python helper).

`config` is a GenAIRR Experiment name (default `rhesus_igh`). Germline FASTA
for tools is exported from that config into `germline_dir`.
"""
struct GenAIRRSource{C}
    id::String
    db_label::String
    config::String
    species::String
    organism_param::String
    n::Int
    seed::Int
    shm_rate::Float64
    indel_p::Float64
    scenario::String
    mutation_model::String
    flank3::Int
    productive_only::Bool
    label::String
    germline_dir::String
    python::String
    script::String
    constant::C
end

"""Default SHM rates approximating IgSim isotype body error means."""
const GENAIRR_SHM_IGM = 0.015
const GENAIRR_SHM_IGG = 0.07

function default_genairr_script()
    root = pkgdir(@__MODULE__)
    isnothing(root) && error("pkgdir(IgBench) is nothing; pass script= explicitly")
    joinpath(root, "scripts", "genairr_simulate.py")
end

function default_genairr_python()
    get(ENV, "IGBENCH_PYTHON", "python3")
end

function GenAIRRSource(;
                       id::AbstractString,
                       config::AbstractString = "rhesus_igh",
                       species::AbstractString = "rhesus",
                       organism_param::AbstractString = "rhesus_monkey",
                       db_label::AbstractString = "genairr_$(config)",
                       n::Integer = 512,
                       seed::Integer = 1,
                       shm_rate::Real = GENAIRR_SHM_IGM,
                       indel_p::Real = 0.003,
                       scenario::AbstractString = "",
                       mutation_model::AbstractString = "s5f",
                       flank3::Integer = 80,
                       # Default false: high SHM + productive_only rejection-samples for a long time.
                       productive_only::Bool = false,
                       label::AbstractString = "",
                       germline_dir = nothing,
                       python::AbstractString = default_genairr_python(),
                       script::AbstractString = default_genairr_script(),
                       constant = nothing)
    (0 <= shm_rate) || error("shm_rate must be >= 0, got $shm_rate")
    (0 <= indel_p <= 1) || error("indel_p must be in [0, 1], got $indel_p")
    flank3 >= 0 || error("flank3 must be >= 0, got $flank3")
    gdir = if isnothing(germline_dir)
        root = pkgdir(@__MODULE__)
        isnothing(root) && error("pkgdir(IgBench) is nothing; pass germline_dir=")
        joinpath(root, "deps", "genairr", String(config))
    else
        String(germline_dir)
    end
    GenAIRRSource(String(id), String(db_label), String(config), String(species),
                  String(organism_param), Int(n), Int(seed), Float64(shm_rate),
                  Float64(indel_p), String(scenario), String(mutation_model), Int(flank3),
                  productive_only, String(label), gdir, String(python),
                  String(script), constant)
end

"""Named collection of sim + GenAIRR + AIRR sources."""
struct DatasetManifest
    name::String
    sim::Vector{<:SimSource}
    genairr::Vector{<:GenAIRRSource}
    airr::Vector{AirrSource}
end

DatasetManifest(name::AbstractString;
                sim = SimSource[],
                genairr = GenAIRRSource[],
                airr = AirrSource[]) =
    DatasetManifest(String(name), collect(sim), collect(genairr), collect(airr))

function germline_to_dict(g::GermlinePaths)
    Dict{String,Any}("v" => g.v, "d" => g.d, "j" => g.j)
end

function manifest_to_dict(m::DatasetManifest)
    Dict{String,Any}(
        "name" => m.name,
        "sim" => [Dict{String,Any}(
            "id" => s.id,
            "db_label" => s.db_label,
            "species" => s.species,
            "n" => s.n,
            "seed" => s.seed,
            "label" => s.label,
            "holdout_v" => s.holdout_v,
            "germline" => germline_to_dict(s.germline),
        ) for s in m.sim],
        "genairr" => [Dict{String,Any}(
            "id" => s.id,
            "db_label" => s.db_label,
            "config" => s.config,
            "species" => s.species,
            "organism_param" => s.organism_param,
            "n" => s.n,
            "seed" => s.seed,
            "shm_rate" => s.shm_rate,
            "indel_p" => s.indel_p,
            "scenario" => s.scenario,
            "mutation_model" => s.mutation_model,
            "flank3" => s.flank3,
            "label" => s.label,
            "germline_dir" => s.germline_dir,
        ) for s in m.genairr],
        "airr" => [Dict{String,Any}(
            "id" => a.id,
            "db_label" => a.db_label,
            "path" => a.path,
            "species" => a.species,
            "organism_param" => a.organism_param,
            "max_rows" => a.max_rows,
            "label" => a.label,
            "use_gold" => a.use_gold,
            "germline" => germline_to_dict(a.germline),
            "gold_germline" => germline_to_dict(a.gold_germline),
        ) for a in m.airr],
    )
end
