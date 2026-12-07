# Paper GenAIRR human matrix (11 sets) through IgBench.
#
# Loci/scenarios match swig/benchmarks/genairr/run_matrix.sh:
#   igh:naive,shm2,shm5,shm10,realistic
#   igk:shm5,realistic
#   igl:shm5,realistic
#   tcrb:naive,tcr_realistic
#
# IGH panels: 40 nt C stubs on reads; full IMGT 202632-7 IGHC for tools.
# IGK/IGL/TRB: no IGH C.
#
#   export IGBENCH_N=10000 SWIG_VERSION=0.39.7 IGBENCH_THREADS=8
#   export IGBENCH_OUT=$PWD/runs/full/igblast_swig_genairr_human_...
#   julia --project=. examples/compare_igblast_swig_genairr_human.jl

using IgBench
using Downloads
using JSON

IgBench.load_igblast_extension!()
import IgBLAST

const ROOT = dirname(@__DIR__)
const SWIG_VERSION = lstrip(get(ENV, "SWIG_VERSION", "0.39.7"), 'v')
const MIXCR_VERSION_RAW = get(ENV, "MIXCR_VERSION", "4.7.0")
const MIXCR_ENABLED = lowercase(get(ENV, "IGBENCH_MIXCR", "1")) ∉ ("0", "false", "no", "off")
const N = parse(Int, get(ENV, "IGBENCH_N", "10000"))
const THREADS = parse(Int, get(ENV, "IGBENCH_THREADS", "8"))
const SEED = parse(Int, get(ENV, "IGBENCH_SEED", "7"))
const OUT = get(ENV, "IGBENCH_OUT",
                joinpath(ROOT, "runs", "full",
                         "igblast_swig_genairr_human_v$(SWIG_VERSION)_n$(N)_cstubs_assignfull"))

const DEFAULT_C_SIM = joinpath(ROOT, "deps", "c", "human_ighc_ch1_stubs40.fasta")
const DEFAULT_C_ASSIGN = joinpath(ROOT, "deps", "c", "human_ighc_assign_full.fasta")
const C_SIM_FASTA = get(ENV, "IGBENCH_C_SIM", DEFAULT_C_SIM)
const C_ASSIGN_SRC = get(ENV, "IGBENCH_C_ASSIGN", DEFAULT_C_ASSIGN)

# locus => scenarios (paper matrix)
const MATRIX = [
    ("igh", "human_igh", ["naive", "shm2", "shm5", "shm10", "realistic"]),
    ("igk", "human_igk", ["shm5", "realistic"]),
    ("igl", "human_igl", ["shm5", "realistic"]),
    ("tcrb", "human_tcrb", ["naive", "tcr_realistic"]),
]

const INCLUDE_C = parse(Float64, get(ENV, "IGBENCH_INCLUDE_C", "1.0"))
const WHOLE_FLANK = parse(Float64, get(ENV, "IGBENCH_C_WHOLE_FLANK", "1.0"))
const CONSTANT_IGH = ConstantLibrary(load_constant_alleles(C_SIM_FASTA);
                                     include_c = INCLUDE_C,
                                     whole_flank = WHOLE_FLANK)
const C_ASSIGN_ALLELES = load_constant_alleles(C_ASSIGN_SRC)
# Plain headers for tools — do not overwrite the IMGT-style source FASTA.
const C_ASSIGN_FASTA = write_constant_fasta(
    joinpath(ROOT, "deps", "c", "human_ighc_assign_tools.fasta"), C_ASSIGN_ALLELES)
const C_TAG = "simstubs40_assignfull"

function swig_release_asset(version::AbstractString)
    ver = lstrip(String(version), 'v')
    Sys.islinux() && Sys.ARCH === :x86_64 || error("need linux x64 for this recipe")
    cpu = isfile("/proc/cpuinfo") ? read("/proc/cpuinfo", String) : ""
    return occursin("avx2", cpu) ? "swig-cli-linux-x64-modern" : "swig-cli-linux-x64"
end

function ensure_swig_cli(version::AbstractString)
    ver = lstrip(String(version), 'v')
    asset = swig_release_asset(ver)
    dest = joinpath(ROOT, "deps", "swig", "v$ver", asset)
    if isfile(dest)
        return dest
    end
    mkpath(dirname(dest))
    for repo in ("mashu/swig", "MurrellGroup/swig")
        url = "https://github.com/$repo/releases/download/v$ver/$asset"
        resp = Downloads.request(url; output = dest, throw = false)
        if resp.status == 200 && isfile(dest) && filesize(dest) > 1000
            chmod(dest, 0o755)
            return dest
        end
        isfile(dest) && rm(dest)
    end
    error("could not download swig-cli v$ver")
end

function require_java!()
    err = IOBuffer()
    success(pipeline(`java -version`; stderr = err, stdout = err)) ||
        error("java not found:\n$(String(take!(err)))")
end

function resolve_mixcr_version(raw::AbstractString)
    ver = strip(String(raw))
    lowercase(ver) == "latest" || return lstrip(ver, 'v')
    buf = IOBuffer()
    Downloads.download("https://api.github.com/repos/milaboratory/mixcr/releases/latest", buf)
    meta = JSON.parse(String(take!(buf)))
    lstrip(String(get(meta, "tag_name", "")), 'v')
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
    !isnothing(launcher) && return launcher, ver
    mkpath(dest_dir)
    zip_path = joinpath(dest_dir, "mixcr-$ver.zip")
    url = "https://github.com/milaboratory/mixcr/releases/download/v$ver/mixcr-$ver.zip"
    Downloads.download(url, zip_path)
    success(`unzip -o -q $zip_path -d $dest_dir`) || error("unzip failed")
    launcher = find_mixcr_launcher(dest_dir)
    isnothing(launcher) && error("mixcr not found after unzip")
    chmod(launcher, 0o755)
    launcher, ver
end

function ensure_mixcr_library_human(bin, gp::GermlinePaths, locus::AbstractString,
                                    version::AbstractString; c_fasta::AbstractString = "")
    IgBench.require_mixcr_license!(bin)
    ver = lstrip(String(version), 'v')
    tag = isempty(c_fasta) ? "human-$(locus)-genairr" : "human-$(locus)-genairr-$C_TAG-cexon1"
    out_dir = joinpath(ROOT, "deps", "mixcr", "libs", "v$ver", tag)
    mkpath(out_dir)
    out_json = joinpath(out_dir, "human-$(locus)-IGH.json.gz")
    # MiXCR names the chain from genes; keep a stable filename.
    if locus == "igk"
        out_json = joinpath(out_dir, "human-igk-IGK.json.gz")
    elseif locus == "igl"
        out_json = joinpath(out_dir, "human-igl-IGL.json.gz")
    elseif locus == "tcrb"
        out_json = joinpath(out_dir, "human-tcrb-TRB.json.gz")
    end
    if isfile(out_json)
        println("using MiXCR library $out_json")
        return out_json
    end
    chain = locus == "igk" ? "IGK" : locus == "igl" ? "IGL" : locus == "tcrb" ? "TRB" : "IGH"
    cmd = `$bin buildLibrary --v-genes-from-fasta $(gp.v) --v-gene-feature VRegion --j-genes-from-fasta $(gp.j) --chain $chain --taxon-id 9606 --species human`
    if !isnothing(gp.d) && isfile(gp.d) && filesize(gp.d) > 0
        cmd = `$cmd --d-genes-from-fasta $(gp.d)`
    end
    isempty(c_fasta) || (cmd = `$cmd --c-genes-from-fasta $c_fasta --c-gene-feature CExon1`)
    cmd = `$cmd $out_json`
    println("mixcr buildLibrary → $out_json")
    err = IOBuffer()
    success(pipeline(Cmd(cmd; dir = out_dir), stderr = err)) ||
        error("mixcr buildLibrary failed:\n$(String(take!(err)))")
    out_json
end

function ensure_igblast_c_db(fasta::AbstractString)
    prefix = joinpath(ROOT, "deps", "igblast", "c", "human_ighc_$C_TAG")
    stamp = prefix * ".nin"
    if isfile(stamp) && mtime(stamp) >= mtime(fasta)
        return prefix
    end
    mkpath(dirname(prefix))
    makeblastdb = IgBLAST.makeblastdb_path()
    success(`$makeblastdb -in $fasta -dbtype nucl -parse_seqids -out $prefix`) ||
        error("makeblastdb failed")
    prefix
end

function ensure_prepared_reference(bin, gp::GermlinePaths, locus::AbstractString)
    tag = "human_$(locus)_genairr" * (locus == "igh" ? "_$C_TAG" : "")
    prefix = joinpath(ROOT, "deps", "swig", "refs", "v$SWIG_VERSION", tag)
    manifest = prefix * ".swig-reference.json"
    isfile(manifest) && return manifest
    mkpath(dirname(prefix))
    cmd = `$bin prepare-reference -germline_db_V $(gp.v) -germline_db_J $(gp.j) -organism human --out-prefix $prefix`
    if !isnothing(gp.d) && isfile(gp.d) && filesize(gp.d) > 0
        cmd = `$cmd -germline_db_D $(gp.d)`
    end
    ig_seqtype = startswith(locus, "tcr") ? "TCR" : "Ig"
    cmd = `$cmd -ig_seqtype $ig_seqtype`
    if locus == "igh"
        cmd = `$cmd -c_region_db $C_ASSIGN_FASTA`
    end
    println("prepare-reference → $prefix")
    success(cmd) || error("prepare-reference failed for $locus")
    manifest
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

function print_metric_by_panel(metrics, metric::AbstractString, ref::AbstractString, title::AbstractString)
    want = String(ref)
    sim = want in ("sim", ":sim", ":gold")
    rows = [r for r in metrics if r["metric"] == metric &&
            (sim ? String(r["ref"]) in ("sim", ":sim", ":gold") : String(r["ref"]) == want)]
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
                cell = "V=$(round(100 * Float64(r["v"]); digits=2)) D=$(round(100 * Float64(r["d"]); digits=2)) J=$(round(100 * Float64(r["j"]); digits=2))"
                if haskey(r, "c") && r["c"] isa Real
                    cell *= " C=$(round(100 * Float64(r["c"]); digits=2))"
                end
                print(rpad(cell, 52))
                found = true
                break
            end
            found || print(rpad("—", 52))
        end
        println()
    end
end

print_allele_by_panel(metrics) = print_metric_by_panel(metrics, "allele", "sim", "allele vs sim")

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
    refs = unique(String(r["ref"]) for r in metrics)
    cols = ("panel", "label", "tool", "ref",
            "allele_v", "allele_d", "allele_j", "allele_c",
            "span_start_v", "span_start_d", "span_start_j", "span_start_c",
            "span_end_v", "span_end_d", "span_end_j", "span_end_c",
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
            for ref in refs
                al = lookup_metric(metrics, panel, tool, ref, "allele")
                isnothing(al) && continue
                st = lookup_metric(metrics, panel, tool, ref, "span_start")
                sp = lookup_metric(metrics, panel, tool, ref, "span_end")
                isnothing(sp) && (sp = lookup_metric(metrics, panel, tool, ref, "span_stop"))
                rg = lookup_metric(metrics, panel, tool, ref, "region_exact")
                rm = lookup_metric(metrics, panel, tool, ref, "region_mae")
                tm = lookup_timing(timing, panel, tool)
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
                    "n" => al["n"],
                ))
            end
        end
    end
    for name in ("accuracy_by_panel.tsv", "summary.tsv")
        open(joinpath(fig, name), "w") do io
            println(io, join(cols, '\t'))
            for r in rows
                println(io, join((string(get(r, c, "")) for c in cols), '\t'))
            end
        end
    end
    fig
end

const BIN = ensure_swig_cli(SWIG_VERSION)
println("swig-cli v$SWIG_VERSION → $BIN")
println("n ", N, " seed ", SEED)
println("out ", OUT)
println("IGH C sim ", C_SIM_FASTA, " assign ", C_ASSIGN_FASTA)

store = DirectoryRunStore(OUT)
cache_dir = joinpath(OUT, "panel_cache")
mkpath(cache_dir)

all_metrics = Dict{String,Any}[]
all_timing = Dict{String,Any}[]
all_labels = Dict{String,Any}()
all_tool_names = String[]
all_panels = AbstractPanel[]

C_DB = ensure_igblast_c_db(C_ASSIGN_FASTA)

for (locus, config, scenarios) in MATRIX
    println("\n=== locus $locus ($config) ===")
    gdir = joinpath(ROOT, "deps", "genairr", config)
    # Force re-export if aux may be stale (chain type fix).
    if isfile(joinpath(gdir, "manifest.txt"))
        # keep cache unless IGBENCH_FORCE_EXPORT=1
        if lowercase(get(ENV, "IGBENCH_FORCE_EXPORT", "0")) in ("1", "true", "yes")
            rm(gdir; recursive = true, force = true)
        end
    end
    use_c = locus == "igh"
    const_for_locus = use_c ? CONSTANT_IGH : nothing
    sources = [GenAIRRSource(;
                   id = "sim_genairr_human_$(locus)_$(scen)_n$(N)",
                   config = config,
                   db_label = "genairr_$(config)",
                   species = "human",
                   organism_param = "human",
                   germline_dir = gdir,
                   n = N,
                   seed = SEED,
                   scenario = scen,
                   shm_rate = 0.0,
                   indel_p = 0.0,
                   flank3 = use_c ? 80 : 0,
                   label = "human $(locus) $(scen)",
                   constant = const_for_locus)
               for scen in scenarios]
    probe = sources[1]
    gp = ensure_genairr_germline!(probe)
    aux = genairr_aux_path(probe)
    isfile(aux) || error("aux missing: $aux")
    println("V ", gp.v)
    println("D ", something(gp.d, "(none)"))
    println("J ", gp.j)

    prep = ensure_prepared_reference(BIN, gp, locus)
    igblast_params = Dict{String,String}()
    use_c && (igblast_params["c_region_db"] = C_DB)
    # Without ig_seqtype=TCR, IgBLAST finds TRBV but leaves j_call empty.
    startswith(locus, "tcr") && (igblast_params["ig_seqtype"] = "TCR")
    tools = AbstractAnnotator[
        IgBLASTAnnotator(;
            name = "igblast-aux",
            organism_param = "human",
            aux = aux,
            num_threads = THREADS,
            additional_params = igblast_params,
        ),
        swig_default_profile("swig", BIN, prep),
    ]
    if MIXCR_ENABLED
        mixcr_bin, mixcr_ver = ensure_mixcr(MIXCR_VERSION_RAW)
        lib = ensure_mixcr_library_human(mixcr_bin, gp, locus, mixcr_ver;
                                         c_fasta = use_c ? C_ASSIGN_FASTA : "")
        push!(tools, MiXCRAnnotator(;
            name = "mixcr",
            bin = mixcr_bin,
            species = "human",
            library = lib,
            threads = THREADS,
            extra_args = use_c ?
                String["--floating-right-alignment-boundary", "C"] :
                String[],
        ))
    end
    if isempty(all_tool_names)
        global all_tool_names = tool_name.(tools)
    end

    man = DatasetManifest("genairr_human_$(locus)"; genairr = sources)
    suite = suite_from_manifest(man, tools)
    append!(all_panels, suite.panels)
    result = run_suite(suite;
                       mode = FullReportMode(),
                       store,
                       cache = PanelCache(cache_dir),
                       reuse_predictions = true)
    append!(all_metrics, result.metrics)
    append!(all_timing, result.timing)
    for p in suite.panels
        lab = IgBench.panel_report_label(p)
        all_labels[p.id] = Dict{String,Any}("label" => isempty(lab) ? p.id : lab)
    end
    println("locus $locus: $(length(result.metrics)) metric rows")
end

# Rewrite merged metrics/timing so figures see all loci (last run_suite overwrote).
IgBench.write_metrics_bundle!(store, all_metrics, Dict{String,Any}())
IgBench.write_timing!(store, all_timing)

println("\n=== merged $(length(all_metrics)) metric rows ===")
print_allele_by_panel(all_metrics)
for t in all_timing
    println(t["panel"], "  ", t["tool"], "  ", round(Float64(t["wall_s"]); digits = 3), " s")
end

fig = write_figure_tables(store, all_metrics, all_timing, all_tool_names, all_labels)
println("figure tables ", fig)
println("metrics ", joinpath(OUT, "metrics.tsv"))
println("viewer: IgBench.serve(\"$OUT\")")
