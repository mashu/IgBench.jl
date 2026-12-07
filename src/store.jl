# store.jl — Dashboard-ready run artifacts (JSON / JSONL / AIRR).

const SCHEMA_VERSION = 16

"""Persistence backend for a single suite run."""
abstract type AbstractRunStore end

"""Write under a filesystem directory."""
struct DirectoryRunStore <: AbstractRunStore
    root::String
end

DirectoryRunStore(root::AbstractString) = DirectoryRunStore(String(root))

store_root(s::DirectoryRunStore) = s.root

function ensure_store!(s::DirectoryRunStore)
    mkpath(s.root)
    mkpath(joinpath(s.root, "predictions"))
    s
end

"""Replace NaN/Inf with `nothing` so JSON stays portable for dashboards."""
json_sanitize(x::Float64) = isfinite(x) ? x : nothing
json_sanitize(x::AbstractDict) = Dict{String,Any}(String(k) => json_sanitize(v) for (k, v) in x)
json_sanitize(x::AbstractVector) = Any[json_sanitize(v) for v in x]
json_sanitize(x) = x

function write_json(path::AbstractString, obj)
    open(path, "w") do io
        JSON.print(io, json_sanitize(obj), 2)
    end
    path
end

function write_manifest!(s::DirectoryRunStore, obj::AbstractDict)
    ensure_store!(s)
    write_json(joinpath(s.root, "manifest.json"), obj)
end

function write_panels_meta!(s::DirectoryRunStore, obj::AbstractDict)
    ensure_store!(s)
    write_json(joinpath(s.root, "panels.json"), obj)
end

store_token(id::AbstractString) = replace(String(id), r"[^\w\.-]" => "_")

predictions_path(::AbstractRunStore, ::AbstractString, ::AbstractString) = ""

function predictions_path(s::DirectoryRunStore, panel_id::AbstractString,
                          tool::AbstractString)
    joinpath(s.root, "predictions",
             "$(store_token(panel_id))__$(store_token(tool)).airr.tsv.gz")
end

write_simulation!(::AbstractRunStore, ::AbstractString, ::AbstractVector{CallRecord}) =
    Dict{String,String}()

"""Gold sequences for one panel: FASTA + gzipped AIRR under `simulations/`."""
function write_simulation!(s::DirectoryRunStore, panel_id::AbstractString,
                           rows::AbstractVector{CallRecord})
    ensure_store!(s)
    mkpath(joinpath(s.root, "simulations"))
    tok = store_token(panel_id)
    fasta_rel = "simulations/" * tok * ".fasta"
    airr_rel = "simulations/" * tok * ".airr.tsv.gz"
    write_fasta_calls(joinpath(s.root, fasta_rel), rows)
    write_airr_calls(joinpath(s.root, airr_rel), rows)
    Dict{String,String}("sim_fasta" => fasta_rel, "sim_airr" => airr_rel)
end

write_germline!(::AbstractRunStore, ::AbstractString, ::GermlinePaths) =
    Dict{String,String}()

"""Copy assign V/D/J FASTA into the run so the viewer can align without host paths."""
function write_germline!(s::DirectoryRunStore, panel_id::AbstractString, gp::GermlinePaths)
    ensure_store!(s)
    mkpath(joinpath(s.root, "germline"))
    tok = store_token(panel_id)
    rel = "germline/" * tok * ".fasta"
    dest = joinpath(s.root, rel)
    open(dest, "w") do io
        for path in (gp.v, gp.d, gp.j)
            isnothing(path) && continue
            isfile(path) || continue
            bytes = read(path)
            write(io, bytes)
            (isempty(bytes) || bytes[end] == UInt8('\n')) || write(io, UInt8('\n'))
        end
    end
    Dict{String,String}("germline_fasta" => rel)
end

function write_predictions!(s::DirectoryRunStore, panel_id::AbstractString,
                            tool::AbstractString, rows::AbstractVector{CallRecord})
    ensure_store!(s)
    write_airr_calls(predictions_path(s, panel_id, tool), rows)
end

const METRIC_TSV_COLS = ("panel", "pred", "ref", "metric", "species",
                         "v", "d", "j", "c", "n", "v_n", "d_n", "j_n", "c_n",
                         "fwr1", "cdr1", "fwr2", "cdr2", "fwr3", "cdr3", "fwr4",
                         "fwr1_n", "cdr1_n", "fwr2_n", "cdr2_n", "fwr3_n", "cdr3_n", "fwr4_n")
const TIMING_TSV_COLS = ("panel", "tool", "species", "wall_s", "n_sequences", "seq_per_s")

tsv_cell(::Nothing) = ""
tsv_cell(x::AbstractFloat) = isfinite(x) ? string(x) : ""
tsv_cell(x::AbstractString) = replace(x, r"[\t\r\n]" => " ")
tsv_cell(x) = string(x)

function write_dict_tsv(path::AbstractString, rows, cols)
    open(path, "w") do io
        println(io, join(cols, '\t'))
        for row in rows
            println(io, join((tsv_cell(get(row, String(c), "")) for c in cols), '\t'))
        end
    end
    path
end

function write_metrics_bundle!(s::DirectoryRunStore, rows::AbstractVector{<:AbstractDict},
                               nested::AbstractDict)
    ensure_store!(s)
    open(joinpath(s.root, "metrics.jsonl"), "w") do io
        for row in rows
            println(io, JSON.json(json_sanitize(row)))
        end
    end
    write_json(joinpath(s.root, "metrics.json"), nested)
    write_dict_tsv(joinpath(s.root, "metrics.tsv"), rows, METRIC_TSV_COLS)
end

function write_timing!(s::DirectoryRunStore, obj)
    ensure_store!(s)
    write_json(joinpath(s.root, "timing.json"), obj)
    write_dict_tsv(joinpath(s.root, "timing.tsv"), obj, TIMING_TSV_COLS)
end

"""Prior `(panel, tool)` timing rows from `timing.json`, if present."""
function stored_timing_map(::AbstractRunStore)
    Dict{Tuple{String,String},Dict{String,Any}}()
end

function stored_timing_map(s::DirectoryRunStore)
    path = joinpath(s.root, "timing.json")
    isfile(path) || return Dict{Tuple{String,String},Dict{String,Any}}()
    rows = JSON.parsefile(path)
    out = Dict{Tuple{String,String},Dict{String,Any}}()
    for t in rows
        out[(String(t["panel"]), String(t["tool"]))] = t
    end
    out
end

function write_span_gallery!(s::DirectoryRunStore, obj)
    ensure_store!(s)
    write_json(joinpath(s.root, "span_gallery.json"), obj)
end

function write_call_miss!(s::DirectoryRunStore, obj)
    ensure_store!(s)
    write_json(joinpath(s.root, "call_miss.json"), obj)
end

"""Compact viewer payload (metrics, timing, histogram stats — no sequences / MSA)."""
function write_report_json!(s::DirectoryRunStore, obj)
    ensure_store!(s)
    write_json(joinpath(s.root, "report.json"), obj)
end

function write_summary!(s::DirectoryRunStore, text::AbstractString)
    ensure_store!(s)
    open(joinpath(s.root, "summary.md"), "w") do io
        print(io, text)
    end
end

"""No-op store for in-process diagnostic embedding."""
struct NullRunStore <: AbstractRunStore end
store_root(::NullRunStore) = ""
ensure_store!(s::NullRunStore) = s
write_manifest!(::NullRunStore, _) = nothing
write_panels_meta!(::NullRunStore, _) = nothing
write_predictions!(::NullRunStore, _, _, _) = nothing
write_metrics_bundle!(::NullRunStore, _, _) = nothing
write_timing!(::NullRunStore, _) = nothing
write_span_gallery!(::NullRunStore, _) = nothing
write_call_miss!(::NullRunStore, _) = nothing
write_report_json!(::NullRunStore, _) = nothing
write_summary!(::NullRunStore, _) = nothing
