# Real rhesus IgM/IgG FASTA → swig / IgBLAST / MiXCR against KIMDB 1.1.
#
# No gold alleles (use_gold=false). Metrics are tool↔IgBLAST agreement
# (Jaccard allele, span MAE, FWR/CDR region MAE) plus wall-clock timing.
#
#   export IGBENCH_N=50000 IGBENCH_THREADS=8
#   export SWIG_VERSION=0.39.8
#   export MIXCR_VERSION=4.7.0 MI_LICENSE=...
#   export IGBENCH_OUT=$PWD/runs/full/igblast_swig_real_rhesus_kimdb_v0.39.8_n50k
#   julia --project=. examples/compare_igblast_swig_real_rhesus_kimdb.jl
#
# Inputs (override with env):
#   IGBENCH_IGM_FASTA  ERR4238104 IgM FASTA(.gz)
#   IGBENCH_IGG_FASTA  ERR2856339 IgG FASTA(.gz)
#   IGBENCH_V/D/J      KIMDB Macaca-mulatta Ig Heavy 1-1
#   IGBENCH_AUX        IgBLAST J aux covering KIMDB J names

using IgBench
using Downloads
using JSON

IgBench.load_igblast_extension!()
import IgBLAST

const ROOT = dirname(@__DIR__)
const SWIG_VERSION = lstrip(get(ENV, "SWIG_VERSION", get(ENV, "SWIG_NEW", "0.39.8")), 'v')
const MIXCR_VERSION_RAW = get(ENV, "MIXCR_VERSION", "4.7.0")
const MIXCR_ENABLED = lowercase(get(ENV, "IGBENCH_MIXCR", "1")) ∉ ("0", "false", "no", "off")
const N_RAW = strip(get(ENV, "IGBENCH_N", "50000"))
const N = N_RAW in ("", "0", "all", "ALL") ? nothing : parse(Int, N_RAW)
const THREADS = parse(Int, get(ENV, "IGBENCH_THREADS", "8"))
const ORGANISM = get(ENV, "IGBENCH_ORGANISM", "rhesus_monkey")
const SPECIES = get(ENV, "IGBENCH_SPECIES", "rhesus")
const MIXCR_TAXON_ID = parse(Int, get(ENV, "MIXCR_TAXON_ID", "9544"))
const SWIG_ONLY = lowercase(strip(get(ENV, "IGBENCH_SWIG_ONLY", "1"))) in
    ("1", "true", "yes", "on")
const N_TAG = isnothing(N) ? "all" : "n$(N)"
const OUT = get(ENV, "IGBENCH_OUT",
                joinpath(ROOT, "runs", "full",
                         "igblast_swig_real_rhesus_kimdb_v$(SWIG_VERSION)_$(N_TAG)"))

const DEFAULT_IGM = "/home/mateusz/Mac-IgBLAST/data/ERR4238104.fasta.gz"
const DEFAULT_IGG = "/home/mateusz/Mac-IgBLAST/data/ERR2856339.fasta.gz"
const DEFAULT_V = joinpath(ROOT, "deps", "kimdb", "V.fasta")
const DEFAULT_D = joinpath(ROOT, "deps", "kimdb", "D.fasta")
const DEFAULT_J = joinpath(ROOT, "deps", "kimdb", "J.fasta")
const DEFAULT_AUX = joinpath(ROOT, "deps", "kimdb", "gl.aux")

const IGM_FASTA = get(ENV, "IGBENCH_IGM_FASTA", DEFAULT_IGM)
const IGG_FASTA = get(ENV, "IGBENCH_IGG_FASTA", DEFAULT_IGG)

function swig_release_asset(version::AbstractString)
    ver = lstrip(String(version), 'v')
    if Sys.islinux() && Sys.ARCH === :x86_64
        cpu = isfile("/proc/cpuinfo") ? read("/proc/cpuinfo", String) : ""
        return occursin("avx2", cpu) ? "swig-cli-linux-x64-modern" : "swig-cli-linux-x64"
    elseif Sys.islinux() && Sys.ARCH === :aarch64
        return "swig-cli-linux-arm64"
    elseif Sys.isapple() && Sys.ARCH === :aarch64
        return "swig-cli-macos-arm64"
    elseif Sys.isapple()
        return "swig-cli-macos-x64"
    elseif Sys.iswindows()
        return "swig-cli-windows-x64.exe"
    end
    error("no swig-cli build for $(Sys.KERNEL) $(Sys.ARCH)")
end

function ensure_swig_cli(version::AbstractString)
    ver = lstrip(String(version), 'v')
    asset = swig_release_asset(ver)
    dest = joinpath(ROOT, "deps", "swig", "v$ver", asset)
    if isfile(dest)
        println("using $dest")
        return dest
    end
    mkpath(dirname(dest))
    for repo in ("mashu/swig", "MurrellGroup/swig")
        url = "https://github.com/$repo/releases/download/v$ver/$asset"
        println("downloading $url")
        resp = Downloads.request(url; output = dest, throw = false)
        if resp.status == 200 && isfile(dest) && filesize(dest) > 1000
            chmod(dest, 0o755)
            return dest
        end
        isfile(dest) && rm(dest)
    end
    error("could not download swig-cli v$ver ($asset)")
end

function swig_default_profile(name, bin, prep)
    SwiftIGAnnotator(;
        name,
        bin,
        threads = THREADS,
        extra_args = String["--vdj", "--calling-profile", "r_optimized",
                            "--prepared-reference", prep],
    )
end

function ensure_prepared_reference(bin, gp::GermlinePaths, organism::AbstractString,
                                   version::AbstractString)
    tag = organism * "_kimdb1.1"
    prefix = joinpath(ROOT, "deps", "swig", "refs", "v$version", tag)
    manifest = prefix * ".swig-reference.json"
    if isfile(manifest)
        println("using prepared reference $manifest")
        return manifest
    end
    mkpath(dirname(prefix))
    cmd = `$bin prepare-reference -germline_db_V $(gp.v) -germline_db_D $(gp.d) -germline_db_J $(gp.j) -organism $organism -ig_seqtype Ig --out-prefix $prefix`
    println("prepare-reference → $prefix")
    success(cmd) || error("prepare-reference failed")
    isfile(manifest) || error("prepare-reference did not write $manifest")
    manifest
end

function require_java!()
    err = IOBuffer()
    success(pipeline(`java -version`; stderr = err, stdout = err)) ||
        error("java not found on PATH (MiXCR requires a JRE):\n$(String(take!(err)))")
end

function resolve_mixcr_version(raw::AbstractString)
    ver = strip(String(raw))
    lowercase(ver) == "latest" || return lstrip(ver, 'v')
    buf = IOBuffer()
    Downloads.download("https://api.github.com/repos/milaboratory/mixcr/releases/latest", buf)
    meta = JSON.parse(String(take!(buf)))
    tag = String(get(meta, "tag_name", ""))
    isempty(tag) && error("could not resolve MIXCR_VERSION=latest from GitHub API")
    lstrip(tag, 'v')
end

function find_mixcr_launcher(root::AbstractString)
    isdir(root) || return nothing
    for (dir, _, files) in walkdir(root)
        for f in files
            f == "mixcr" || continue
            p = joinpath(dir, f)
            isfile(p) && return p
        end
    end
    nothing
end

function ensure_mixcr(version::AbstractString)
    require_java!()
    ver = resolve_mixcr_version(version)
    dest_dir = joinpath(ROOT, "deps", "mixcr", "v$ver")
    launcher = find_mixcr_launcher(dest_dir)
    if !isnothing(launcher)
        println("using $launcher")
        return launcher, ver
    end
    mkpath(dest_dir)
    zip_path = joinpath(dest_dir, "mixcr-$ver.zip")
    url = "https://github.com/milaboratory/mixcr/releases/download/v$ver/mixcr-$ver.zip"
    println("downloading $url")
    Downloads.download(url, zip_path)
    println("unzipping $zip_path")
    success(`unzip -o -q $zip_path -d $dest_dir`) || error("unzip failed for $zip_path")
    launcher = find_mixcr_launcher(dest_dir)
    isnothing(launcher) && error("mixcr launcher not found under $dest_dir after unzip")
    chmod(launcher, 0o755)
    launcher, ver
end

function ensure_mixcr_library(bin, gp::GermlinePaths, species::AbstractString,
                              taxon_id::Integer, version::AbstractString)
    IgBench.require_mixcr_license!(bin)
    isnothing(gp.d) && error("MiXCR library build requires a D germline FASTA")
    ver = lstrip(String(version), 'v')
    tag = species * "-kimdb1.1"
    out_dir = joinpath(ROOT, "deps", "mixcr", "libs", "v$ver", tag)
    mkpath(out_dir)
    lib_name = "$tag-IGH"
    out_json = joinpath(out_dir, "$lib_name.json.gz")
    if isfile(out_json)
        println("using MiXCR library $out_json")
        return out_json
    end
    cmd = `$bin buildLibrary --v-genes-from-fasta $(gp.v) --v-gene-feature VRegion --d-genes-from-fasta $(gp.d) --j-genes-from-fasta $(gp.j) --chain IGH --taxon-id $taxon_id --species $species $out_json`
    println("mixcr buildLibrary → $out_json")
    err = IOBuffer()
    success(pipeline(Cmd(cmd; dir = out_dir), stderr = err)) ||
        error("mixcr buildLibrary failed:\n$(String(take!(err)))")
    isfile(out_json) || error("mixcr buildLibrary did not write $out_json")
    out_json
end

function format_metric_cell(r::AbstractDict, metric::AbstractString)
    as_pct = metric in ("allele", "span_start", "span_end", "span_iou", "span_present",
                        "region_exact", "region_iou", "region_present")
    if haskey(r, "v")
        fmt = x -> as_pct ? round(100 * Float64(x); digits = 2) : round(Float64(x); digits = 3)
        return "V=$(fmt(r["v"])) D=$(fmt(r["d"])) J=$(fmt(r["j"]))"
    end
    parts = String[]
    for k in ("fwr1", "cdr1", "fwr2", "cdr2", "fwr3", "cdr3", "fwr4")
        haskey(r, k) || continue
        val = r[k]
        val isa Real || continue
        push!(parts, "$(uppercase(k))=$(round(Float64(val); digits=3))")
    end
    isempty(parts) ? "—" : join(parts, " ")
end

function print_metric_by_panel(metrics, metric::AbstractString, ref::AbstractString, title::AbstractString)
    want = String(ref)
    rows = [r for r in metrics if r["metric"] == metric && String(r["ref"]) == want]
    isempty(rows) && return
    panels = unique(String(r["panel"]) for r in rows)
    println()
    println(title)
    println(rpad("tool", 36), join((rpad(p, 52) for p in panels), " "))
    tools = unique(String(r["pred"]) for r in rows)
    for tool in tools
        print(rpad(tool, 36))
        for p in panels
            found = false
            for r in rows
                String(r["panel"]) == p && String(r["pred"]) == tool || continue
                print(rpad(format_metric_cell(r, metric), 52))
                found = true
                break
            end
            found || print(rpad("—", 52))
        end
        println()
    end
end

function lookup_metric(metrics, panel, pred, ref, metric)
    for r in metrics
        String(r["panel"]) == panel && String(r["pred"]) == pred &&
            String(r["ref"]) == ref && String(r["metric"]) == metric && return r
    end
    nothing
end

function lookup_timing(timing, panel, tool)
    for t in timing
        String(t["panel"]) == panel && String(t["tool"]) == tool && return t
    end
    nothing
end

function write_figure_tables(store::DirectoryRunStore, metrics, timing, tools, panels_meta)
    fig = joinpath(store.root, "figures")
    mkpath(fig)
    isfile(joinpath(store.root, "metrics.tsv")) &&
        cp(joinpath(store.root, "metrics.tsv"), joinpath(fig, "metrics.tsv"); force = true)
    isfile(joinpath(store.root, "timing.tsv")) &&
        cp(joinpath(store.root, "timing.tsv"), joinpath(fig, "timing.tsv"); force = true)
    panels = unique(String(r["panel"]) for r in metrics)
    isempty(panels) && (panels = unique(String(t["panel"]) for t in timing))
    refs = unique(String(r["ref"]) for r in metrics)
    cols = ("panel", "label", "tool", "ref",
            "allele_v", "allele_d", "allele_j", "allele_c",
            "span_start_v", "span_start_d", "span_start_j", "span_start_c",
            "span_end_v", "span_end_d", "span_end_j", "span_end_c",
            "span_mae_v", "span_mae_d", "span_mae_j", "span_mae_c",
            "region_exact_fwr1", "region_exact_cdr1", "region_exact_fwr2",
            "region_exact_cdr2", "region_exact_fwr3", "region_exact_cdr3",
            "region_exact_fwr4",
            "region_mae_fwr1", "region_mae_cdr1", "region_mae_fwr2",
            "region_mae_cdr2", "region_mae_fwr3", "region_mae_cdr3",
            "region_mae_fwr4",
            "wall_s", "seq_per_s", "n")
    rows = Dict{String,Any}[]
    for panel in panels
        meta = get(panels_meta, panel, Dict{String,Any}())
        label = string(get(meta, "label", panel))
        for tool in tools
            tm = lookup_timing(timing, panel, tool)
            wrote = false
            for ref in refs
                al = lookup_metric(metrics, panel, tool, ref, "allele")
                isnothing(al) && continue
                st = lookup_metric(metrics, panel, tool, ref, "span_start")
                sp = lookup_metric(metrics, panel, tool, ref, "span_end")
                isnothing(sp) && (sp = lookup_metric(metrics, panel, tool, ref, "span_stop"))
                sm = lookup_metric(metrics, panel, tool, ref, "span_mae")
                rg = lookup_metric(metrics, panel, tool, ref, "region_exact")
                rm = lookup_metric(metrics, panel, tool, ref, "region_mae")
                ref_out = String(ref) in ("sim", ":sim", ":gold") ? "sim" : String(ref)
                push!(rows, Dict{String,Any}(
                    "panel" => panel, "label" => label, "tool" => tool, "ref" => ref_out,
                    "allele_v" => al["v"], "allele_d" => al["d"], "allele_j" => al["j"],
                    "allele_c" => get(al, "c", ""),
                    "span_start_v" => isnothing(st) ? "" : st["v"],
                    "span_start_d" => isnothing(st) ? "" : st["d"],
                    "span_start_j" => isnothing(st) ? "" : st["j"],
                    "span_start_c" => isnothing(st) ? "" : get(st, "c", ""),
                    "span_end_v" => isnothing(sp) ? "" : sp["v"],
                    "span_end_d" => isnothing(sp) ? "" : sp["d"],
                    "span_end_j" => isnothing(sp) ? "" : sp["j"],
                    "span_end_c" => isnothing(sp) ? "" : get(sp, "c", ""),
                    "span_mae_v" => isnothing(sm) ? "" : sm["v"],
                    "span_mae_d" => isnothing(sm) ? "" : sm["d"],
                    "span_mae_j" => isnothing(sm) ? "" : sm["j"],
                    "span_mae_c" => isnothing(sm) ? "" : get(sm, "c", ""),
                    "region_exact_fwr1" => isnothing(rg) ? "" : get(rg, "fwr1", ""),
                    "region_exact_cdr1" => isnothing(rg) ? "" : get(rg, "cdr1", ""),
                    "region_exact_fwr2" => isnothing(rg) ? "" : get(rg, "fwr2", ""),
                    "region_exact_cdr2" => isnothing(rg) ? "" : get(rg, "cdr2", ""),
                    "region_exact_fwr3" => isnothing(rg) ? "" : get(rg, "fwr3", ""),
                    "region_exact_cdr3" => isnothing(rg) ? "" : get(rg, "cdr3", ""),
                    "region_exact_fwr4" => isnothing(rg) ? "" : get(rg, "fwr4", ""),
                    "region_mae_fwr1" => isnothing(rm) ? "" : get(rm, "fwr1", ""),
                    "region_mae_cdr1" => isnothing(rm) ? "" : get(rm, "cdr1", ""),
                    "region_mae_fwr2" => isnothing(rm) ? "" : get(rm, "fwr2", ""),
                    "region_mae_cdr2" => isnothing(rm) ? "" : get(rm, "cdr2", ""),
                    "region_mae_fwr3" => isnothing(rm) ? "" : get(rm, "fwr3", ""),
                    "region_mae_cdr3" => isnothing(rm) ? "" : get(rm, "cdr3", ""),
                    "region_mae_fwr4" => isnothing(rm) ? "" : get(rm, "fwr4", ""),
                    "wall_s" => isnothing(tm) ? "" : tm["wall_s"],
                    "seq_per_s" => isnothing(tm) ? "" : tm["seq_per_s"],
                    "n" => isnothing(tm) ? al["n"] : get(tm, "n_sequences", al["n"]),
                ))
                wrote = true
            end
            # Timing-only row when agreement metrics are absent for a tool.
            if !wrote && !isnothing(tm)
                push!(rows, Dict{String,Any}(
                    "panel" => panel, "label" => label, "tool" => tool, "ref" => "",
                    "allele_v" => "", "allele_d" => "", "allele_j" => "", "allele_c" => "",
                    "span_start_v" => "", "span_start_d" => "", "span_start_j" => "", "span_start_c" => "",
                    "span_end_v" => "", "span_end_d" => "", "span_end_j" => "", "span_end_c" => "",
                    "span_mae_v" => "", "span_mae_d" => "", "span_mae_j" => "", "span_mae_c" => "",
                    "region_exact_fwr1" => "", "region_exact_cdr1" => "", "region_exact_fwr2" => "",
                    "region_exact_cdr2" => "", "region_exact_fwr3" => "", "region_exact_cdr3" => "",
                    "region_exact_fwr4" => "",
                    "region_mae_fwr1" => "", "region_mae_cdr1" => "", "region_mae_fwr2" => "",
                    "region_mae_cdr2" => "", "region_mae_fwr3" => "", "region_mae_cdr3" => "",
                    "region_mae_fwr4" => "",
                    "wall_s" => tm["wall_s"], "seq_per_s" => tm["seq_per_s"],
                    "n" => get(tm, "n_sequences", get(tm, "n", "")),
                ))
            end
        end
    end
    IgBench.write_dict_tsv(joinpath(fig, "summary.tsv"), rows, cols)
    # Dedicated timing export for real-read speed plots / paper figures.
    tcols = ("panel", "label", "tool", "wall_s", "seq_per_s", "n_sequences")
    trows = Dict{String,Any}[]
    for t in timing
        panel = String(t["panel"])
        meta = get(panels_meta, panel, Dict{String,Any}())
        push!(trows, Dict{String,Any}(
            "panel" => panel,
            "label" => string(get(meta, "label", panel)),
            "tool" => String(t["tool"]),
            "wall_s" => t["wall_s"],
            "seq_per_s" => t["seq_per_s"],
            "n_sequences" => get(t, "n_sequences", get(t, "n", "")),
        ))
    end
    IgBench.write_dict_tsv(joinpath(fig, "timing_by_panel.tsv"), trows, tcols)
    fig
end

function write_run_joined_calls(store::DirectoryRunStore, suite::BenchSuite)
    names = tool_name.(suite.tools)
    parts = Tuple{String, Vector{CallRecord}, Vector{Pair{String, Vector{CallRecord}}}}[]
    for p in suite.panels
        cache = PanelCache(joinpath(store.root, "panel_cache"))
        paths = IgBench.cache_paths(cache, p.id)
        backbone = isfile(paths.airr) ? read_airr_calls(paths.airr) :
                   read_calls(p.source.path; max_rows = p.n, skip_nonproductive = false)
        gold = CallRecord[CallRecord(r.sequence_id, r.sequence, "", "", "") for r in backbone]
        named = Pair{String, Vector{CallRecord}}[
            n => read_airr_calls(predictions_path(store, p.id, n)) for n in names
        ]
        push!(parts, (p.id, gold, named))
    end
    dest = joinpath(store.root, "comparisons", "all_methods.calls.tsv.gz")
    mkpath(dirname(dest))
    write_joined_calls(dest, parts)
    dest
end

isfile(IGM_FASTA) || error("IgM FASTA missing: $IGM_FASTA")
isfile(IGG_FASTA) || error("IgG FASTA missing: $IGG_FASTA")

gp = GermlinePaths(;
    v = get(ENV, "IGBENCH_V", DEFAULT_V),
    d = get(ENV, "IGBENCH_D", DEFAULT_D),
    j = get(ENV, "IGBENCH_J", DEFAULT_J),
)
const AUX = get(ENV, "IGBENCH_AUX", DEFAULT_AUX)
isfile(gp.v) || error("V germline missing: $(gp.v)")
isfile(gp.d) || error("D germline missing: $(gp.d)")
isfile(gp.j) || error("J germline missing: $(gp.j)")
isfile(AUX) || error("IGBENCH_AUX is not a file: $AUX")

const BIN = ensure_swig_cli(SWIG_VERSION)
println("swig-cli v$SWIG_VERSION → $BIN")
PREP = ensure_prepared_reference(BIN, gp, ORGANISM, SWIG_VERSION)
println("prepared-reference ", PREP)

println("KIMDB V ", gp.v)
println("KIMDB D ", gp.d)
println("KIMDB J ", gp.j)
println("aux ", AUX)
println("IgM ", IGM_FASTA)
println("IgG ", IGG_FASTA)
println("n ", isnothing(N) ? "all" : N)
println("threads ", THREADS)
println("out ", OUT)
println("mixcr enabled ", MIXCR_ENABLED)

airr = AirrSource[
    AirrSource(;
        id = "real_err4238104_igm_kimdb1.1",
        db_label = "kimdb1.1",
        path = IGM_FASTA,
        germline = gp,
        species = SPECIES,
        organism_param = ORGANISM,
        max_rows = N,
        label = "Real rhesus IgM (ERR4238104)",
        use_gold = false,
    ),
    AirrSource(;
        id = "real_err2856339_igg_kimdb1.1",
        db_label = "kimdb1.1",
        path = IGG_FASTA,
        germline = gp,
        species = SPECIES,
        organism_param = ORGANISM,
        max_rows = N,
        label = "Real rhesus IgG (ERR2856339)",
        use_gold = false,
    ),
]

man = DatasetManifest("igblast_swig_real_rhesus_kimdb"; airr)

tools = AbstractAnnotator[
    IgBLASTAnnotator(; name = "igblast-aux", organism_param = ORGANISM,
                     aux = AUX, num_threads = THREADS),
]
if SWIG_ONLY
    push!(tools, swig_default_profile("swig", BIN, PREP))
    println("swig v$SWIG_VERSION → $BIN  profile r_optimized")
else
    push!(tools, swig_default_profile("swig", BIN, PREP))
end

if MIXCR_ENABLED
    MIXCR_BIN, MIXCR_VER = ensure_mixcr(MIXCR_VERSION_RAW)
    println("mixcr v$MIXCR_VER → $MIXCR_BIN")
    MIXCR_LIB = ensure_mixcr_library(MIXCR_BIN, gp, ORGANISM, MIXCR_TAXON_ID, MIXCR_VER)
    println("mixcr library ", MIXCR_LIB)
    push!(tools, MiXCRAnnotator(;
        name = "mixcr",
        bin = MIXCR_BIN,
        species = ORGANISM,
        library = MIXCR_LIB,
        threads = THREADS,
    ))
end

store = DirectoryRunStore(OUT)
cache_dir = joinpath(OUT, "panel_cache")
suite = suite_from_manifest(man, tools)
result = run_suite(suite;
                   mode = FullReportMode(),
                   store,
                   cache = PanelCache(cache_dir),
                   reuse_predictions = true)
println("wrote $(length(result.metrics)) metric rows → $(result.store_path)")
println("tools: ", join(tool_name.(tools), ", "))
print_metric_by_panel(result.metrics, "allele", "igblast-aux", "allele Jaccard vs igblast-aux")
print_metric_by_panel(result.metrics, "span_mae", "igblast-aux", "span MAE vs igblast-aux")
print_metric_by_panel(result.metrics, "region_mae", "igblast-aux", "region MAE vs igblast-aux")
for t in result.timing
    println(t["panel"], "  ", t["tool"], "  ", round(Float64(t["wall_s"]); digits = 3), " s  ",
            round(Float64(t["seq_per_s"]); digits = 1), " seq/s")
end
println(joinpath(result.store_path, "report.json"))
println(joinpath(result.store_path, "metrics.tsv"))
println(joinpath(result.store_path, "timing.tsv"))
joined = write_run_joined_calls(store, suite)
println("joined calls ", joined)
labels = Dict{String,Any}()
for p in suite.panels
    lab = IgBench.panel_report_label(p)
    labels[p.id] = Dict{String,Any}("label" => isempty(lab) ? p.id : lab)
end
fig = write_figure_tables(store, result.metrics, result.timing, tool_name.(tools), labels)
println("figure tables ", fig)
println("commands ", joinpath(result.store_path, "commands.md"))
println("viewer: IgBench.serve(\"" * result.store_path * "\")")
