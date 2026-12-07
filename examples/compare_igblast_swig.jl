# Compare IgBLAST vs swig-cli vs MiXCR vs vdj-assign on IgSim (IgM / IgG) and real AIRR.
#
# Annotated grid: IgBLAST + aux, swig-cli with prepare-reference, MiXCR align
# (optional; IGBENCH_MIXCR=0 to skip), vdj-assign (optional; IGBENCH_VDJ_ASSIGN=0
# to skip, or auto when the binary is missing). All tools are timed and scored
# on the same reads (allele + spans). IgBLAST timing is NCBI igblastn only
# (makeblastdb in IgBLAST.prepare, outside the clock). MiXCR library build is
# outside the clock; timed window is `mixcr align`. vdj-assign
# timing is the process wall clock (germline load + assignment + AIRR stdout);
# Julia FASTA write and TSV parse are outside the clock.
# After the run: gzipped per-read TSV, metrics.tsv / timing.tsv, and
# figures/*.tsv for paper plots. Viewer charts export SVG.
#
# Default tools (SWIG v0.38.10 AER-R default-choice):
#   igblast-aux                       IgBLAST + J/CDR3 aux
#   swig-aer-robust-r-optimized       v0.38.10 AER-R + --calling-profile r_optimized
#   swig-v0.39.0                      v0.39.0 --calling-profile r_optimized (no --assigner)
#   mixcr                             MiXCR align + exportAirr (latest zip)
#   vdj-assign                        vdj-assign --profile (VDJ_ASSIGN_PROFILE, default truth)
# IGBENCH_SWIG_GRID=aer_r also runs sensitive_d.
# IGBENCH_SWIG_GRID=full also runs riat_mp, aer, aer+igblast_balanced, sensitive_d.
#
# Real AIRR (optional): sequences only, scored as tool↔IgBLAST agreement
# (no sim labels). Default: first IGBENCH_N rows of ERR2856339.
#
# IgSim is GitHub `main` (https://github.com/mashu/IgSim.jl). This script
# overrides `indel_rate` (default 0.3% of reads) and SHM isotype
# (`shm_igm` / `shm_igg`). C policy matches the GenAIRR recipe (see deps/c/PAPER.md):
# simulate with short CH1 stubs; assign against full IMGT/GENE-DB secreted IGHC.
# `IGBENCH_C_SIM` / `IGBENCH_C` = stubs; `IGBENCH_C_ASSIGN` = full exon FASTA.
#
#   # Rhesus (defaults)
#   export IGBENCH_V=... IGBENCH_D=... IGBENCH_J=... IGBENCH_AUX=...
#   export IGBENCH_N=20000 IGBENCH_THREADS=8
#   export IGBENCH_INDEL_P=0.003
#   export IGBENCH_ISOTYPES=igm,igg
#   export IGBENCH_AIRR=/path/to/real.airr.tsv.gz   # empty to skip
#   export SWIG_VERSION=0.38.10
#   export IGBENCH_SWIG_ADD=0.39.0   # extra swig releases, comma-separated; empty to skip
#   export IGBENCH_SWIG_ONLY=1       # one swig: v$SWIG_VERSION --calling-profile r_optimized
#   export MIXCR_VERSION=4.7.0   # or "latest"
#   export MI_LICENSE=...        # required when IGBENCH_MIXCR≠0
#   export IGBENCH_MIXCR=1       # set 0 to skip MiXCR
#   export VDJ_ASSIGN_BIN=/path/to/vdj-assign   # release build; PATH is also searched
#   export VDJ_ASSIGN_PROFILE=truth             # truth | r | igblast | sensitive-d
#   export VDJ_ASSIGN_EXTRA="--no-posterior"    # extra CLI flags, space-separated
#   export IGBENCH_VDJ_ASSIGN=auto              # auto | 1 (require) | 0 (skip)
#
#   # Human KI+1KGP (sim IgM/IgG only; separate OUT so caches do not collide)
#   export IGBENCH_V=/home/mateusz/IgHExpressed2026/database/KI+1KGP-IGHV-SHORT.fasta
#   export IGBENCH_D=/home/mateusz/IgHExpressed2026/database/KI+1KGP-IGHD-SHORT.fasta
#   export IGBENCH_J=/home/mateusz/IgHExpressed2026/database/KI+1KGP-IGHJ-SHORT.fasta
#   export IGBENCH_AUX=/home/mateusz/IgHExpressed2026/database/KI+1KGP_human_gl.aux
#   export IGBENCH_ORGANISM=human IGBENCH_SPECIES=human MIXCR_TAXON_ID=9606
#   export IGBENCH_AIRR=          # no real human AIRR in this recipe
#   export IGBENCH_OUT=$PWD/runs/full/igblast_swig_v0.38.10_human
#   Pkg.add(url="https://github.com/mashu/IgBLAST.jl", rev="main")  # weakdep
#   julia --project=/tmp/igblast-env examples/compare_igblast_swig.jl
#
# Never commit MI_LICENSE; pass it only via the environment.

using IgBench
using IgSim
using Downloads
using JSON

IgBench.load_igblast_extension!()
import IgBLAST

const DEFAULT_V = "/home/mateusz/Mac-IgBLAST/data/Macaca_mulatta_V.fasta"
const DEFAULT_D = "/home/mateusz/Mac-IgBLAST/data/Macaca_mulatta_D.fasta"
const DEFAULT_J = "/home/mateusz/Mac-IgBLAST/data/Macaca_mulatta_J.fasta"
const DEFAULT_AUX = "/home/mateusz/Mac-IgBLAST/data/rhesus_monkey_gl.aux"
const DEFAULT_AIRR = "/home/mateusz/Mac-IgBLAST/data/ERR2856339.tsv.gz"

const ROOT = dirname(@__DIR__)
# Same C set as GenAIRR: stubs for sim, full IMGT/GENE-DB IGHC for assign.
const DEFAULT_C_SIM = joinpath(ROOT, "deps", "c", "rhesus_ighc_ch1_stubs40.fasta")
const DEFAULT_C_ASSIGN = "/home/mateusz/IgHExpressed2026/database/Macaca_mullata-IGHC.fasta"
const SWIG_VERSION = lstrip(get(ENV, "SWIG_VERSION", get(ENV, "SWIG_NEW", "0.38.10")), 'v')
const MIXCR_VERSION_RAW = get(ENV, "MIXCR_VERSION", "4.7.0")
const MIXCR_ENABLED = lowercase(get(ENV, "IGBENCH_MIXCR", "1")) ∉ ("0", "false", "no", "off")
const VDJ_ASSIGN_MODE = lowercase(strip(get(ENV, "IGBENCH_VDJ_ASSIGN", "auto")))
const N = parse(Int, get(ENV, "IGBENCH_N", "20000"))
const THREADS = parse(Int, get(ENV, "IGBENCH_THREADS", "8"))
const INDEL_P = parse(Float64, get(ENV, "IGBENCH_INDEL_P", "0.003"))
const ORGANISM = get(ENV, "IGBENCH_ORGANISM", "rhesus_monkey")
const SPECIES = get(ENV, "IGBENCH_SPECIES", "rhesus")
const MIXCR_TAXON_ID = parse(Int, get(ENV, "MIXCR_TAXON_ID",
                                      ORGANISM == "human" || SPECIES == "human" ? "9606" : "9544"))
const AUX = get(ENV, "IGBENCH_AUX", DEFAULT_AUX)
# Human recipe has no default real AIRR; rhesus keeps ERR2856339 unless overridden.
const AIRR_PATH = if haskey(ENV, "IGBENCH_AIRR")
    ENV["IGBENCH_AIRR"]
elseif ORGANISM == "human" || SPECIES == "human"
    ""
else
    DEFAULT_AIRR
end
const SWIG_GRID = lowercase(get(ENV, "IGBENCH_SWIG_GRID", "aer_r"))
const SWIG_ONLY = lowercase(strip(get(ENV, "IGBENCH_SWIG_ONLY", "0"))) in
    ("1", "true", "yes", "on")
const OUT = get(ENV, "IGBENCH_OUT", begin
    base = joinpath(ROOT, "runs", "full",
                    "igblast_swig_igsim_v$(SWIG_VERSION)_n$(N)_cstubs_assignfull")
    (SPECIES == "rhesus" || ORGANISM == "rhesus_monkey") ? base : "$(base)_$(SPECIES)"
end)

function parse_isotypes(raw::AbstractString)
    out = String[]
    for part in split(raw, ',')
        s = lowercase(strip(String(part)))
        isempty(s) && continue
        (s == "igm" || s == "igg") ||
            error("IGBENCH_ISOTYPES entries must be igm or igg, got $(part)")
        s in out || push!(out, s)
    end
    isempty(out) && error("IGBENCH_ISOTYPES is empty")
    out
end

const ISOTYPES = parse_isotypes(get(ENV, "IGBENCH_ISOTYPES", "igm,igg"))

function panel_source_id(isotype::AbstractString)
    # Keep legacy rhesus ids so existing panel_cache / predictions still hit.
    if SPECIES == "rhesus" || ORGANISM == "rhesus_monkey"
        return isotype == "igm" ?
            "sim_igsim_indelp$(INDEL_P)_n$(N)" :
            "sim_igsim_$(isotype)_indelp$(INDEL_P)_n$(N)"
    end
    "sim_$(SPECIES)_igsim_$(isotype)_indelp$(INDEL_P)_n$(N)"
end

function comparison_params(isotype::AbstractString)
    (0 <= INDEL_P <= 1) || error("IGBENCH_INDEL_P must be in [0, 1], got $INDEL_P")
    default_indel = IgSim.train_params().indel_rate
    shm = isotype == "igg" ? IgSim.shm_igg() : IgSim.shm_igm()
    IgSim.train_params(; body_error_rate = shm,
                       indel_rate = IgSim.GatedRate(INDEL_P, default_indel.rate))
end

function isotype_label(isotype::AbstractString)
    isotype == "igg" ? "IgG" : "IgM"
end

function seed_panel_cache!(dest::AbstractString, src::AbstractString)
    isdir(src) || return
    mkpath(dest)
    for f in readdir(src)
        dst = joinpath(dest, f)
        isfile(dst) && continue
        srcf = joinpath(src, f)
        isfile(srcf) && cp(srcf, dst)
    end
end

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

"""Extra swig releases from `IGBENCH_SWIG_ADD` (comma-separated)."""
function extra_swig_versions()
    raw = strip(get(ENV, "IGBENCH_SWIG_ADD", "0.39.0"))
    out = String[]
    for part in split(raw, ',')
        ver = lstrip(strip(String(part)), 'v')
        isempty(ver) && continue
        ver == SWIG_VERSION && continue
        ver in out || push!(out, ver)
    end
    out
end

"""v0.39+ default V(D)J call: `r_optimized`, with no `--assigner` flag."""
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
                                   version::AbstractString;
                                   c_fasta::AbstractString = "",
                                   c_tag::AbstractString = "c")
    tag = isempty(c_fasta) ? organism : organism * "_" * c_tag
    prefix = joinpath(ROOT, "deps", "swig", "refs", "v$version", tag)
    manifest = prefix * ".swig-reference.json"
    if isfile(manifest)
        println("using prepared reference $manifest")
        return manifest
    end
    mkpath(dirname(prefix))
    cmd = `$bin prepare-reference -germline_db_V $(gp.v) -germline_db_D $(gp.d) -germline_db_J $(gp.j) -organism $organism -ig_seqtype Ig --out-prefix $prefix`
    isempty(c_fasta) || (cmd = `$cmd -c_region_db $c_fasta`)
    println("prepare-reference → $prefix")
    success(cmd) || error("prepare-reference failed")
    isfile(manifest) || error("prepare-reference did not write $manifest")
    manifest
end

"""Space-separated extra `vdj-assign` flags from `VDJ_ASSIGN_EXTRA`."""
function vdj_assign_extra_args()
    raw = strip(get(ENV, "VDJ_ASSIGN_EXTRA", ""))
    isempty(raw) && return String[]
    String[String(a) for a in split(raw) if !isempty(strip(String(a)))]
end

"""Release `vdj-assign`, or empty when this run should skip it."""
function locate_vdj_assign_bin()
    raw = strip(get(ENV, "VDJ_ASSIGN_BIN", ""))
    if !isempty(raw)
        isfile(raw) && return abspath(raw)
        found = Sys.which(raw)
        isnothing(found) && error("VDJ_ASSIGN_BIN not found: $raw")
        return found
    end
    found = Sys.which("vdj-assign")
    isnothing(found) || return found
    for local_build in (
        joinpath(homedir(), "Downloads", "vdj_assign", "target", "release", "vdj-assign"),
        joinpath(homedir(), "Downloads", "vdj_assign (1)", "vdj_assign",
                 "target", "release", "vdj-assign"),
    )
        isfile(local_build) && return local_build
    end
    ""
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
                              taxon_id::Integer, version::AbstractString;
                              c_fasta::AbstractString = "",
                              c_tag::AbstractString = "c")
    IgBench.require_mixcr_license!(bin)
    isnothing(gp.d) && error("MiXCR library build requires a D germline FASTA")
    ver = lstrip(String(version), 'v')
    # cexon1 tag: RNA C aligner needs CExon1 feature (not the old CRegion libs).
    tag = isempty(c_fasta) ? species : species * "-" * c_tag * "-cexon1"
    out_dir = joinpath(ROOT, "deps", "mixcr", "libs", "v$ver", tag)
    mkpath(out_dir)
    lib_name = "$species-IGH"
    out_json = joinpath(out_dir, "$lib_name.json.gz")
    if isfile(out_json)
        println("using MiXCR library $out_json")
        return out_json
    end
    cmd = `$bin buildLibrary --v-genes-from-fasta $(gp.v) --v-gene-feature VRegion --d-genes-from-fasta $(gp.d) --j-genes-from-fasta $(gp.j) --chain IGH --taxon-id $taxon_id --species $species`
    isempty(c_fasta) || (cmd = `$cmd --c-genes-from-fasta $c_fasta --c-gene-feature CExon1`)
    cmd = `$cmd $out_json`
    println("mixcr buildLibrary → $out_json")
    err = IOBuffer()
    success(pipeline(Cmd(cmd; dir = out_dir), stderr = err)) ||
        error("mixcr buildLibrary failed:\n$(String(take!(err)))")
    isfile(out_json) || error("mixcr buildLibrary did not write $out_json")
    out_json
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

function print_allele_by_panel(metrics)
    print_metric_by_panel(metrics, "allele", "sim", "allele vs sim")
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
    IgBench.write_dict_tsv(joinpath(fig, "summary.tsv"), rows, cols)
    fig
end

function simulation_airr_path(store::DirectoryRunStore, panel_id::AbstractString)
    joinpath(store.root, "simulations",
             replace(String(panel_id), r"[^\w\.-]" => "_") * ".airr.tsv.gz")
end

function write_run_joined_calls(store::DirectoryRunStore, suite::BenchSuite)
    names = tool_name.(suite.tools)
    parts = Tuple{String, Vector{CallRecord}, Vector{Pair{String, Vector{CallRecord}}}}[]
    for p in suite.panels
        gold = read_airr_calls(simulation_airr_path(store, p.id))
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

const BIN = ensure_swig_cli(SWIG_VERSION)
println("swig-cli v$SWIG_VERSION → $BIN")
println("grid ", SWIG_GRID)
println("V ", get(ENV, "IGBENCH_V", DEFAULT_V))
println("D ", get(ENV, "IGBENCH_D", DEFAULT_D))
const C_SIM_FASTA = get(ENV, "IGBENCH_C_SIM", get(ENV, "IGBENCH_C", DEFAULT_C_SIM))
# Rhesus default = full IMGT IGHC. Human recipes must set IGBENCH_C_ASSIGN
# (or legacy IGBENCH_C alone, used for both sim and assign).
const C_ASSIGN_SRC = if haskey(ENV, "IGBENCH_C_ASSIGN")
    ENV["IGBENCH_C_ASSIGN"]
elseif ORGANISM == "human" || SPECIES == "human"
    get(ENV, "IGBENCH_C", "")
else
    DEFAULT_C_ASSIGN
end
isfile(C_SIM_FASTA) || error("IGBENCH_C_SIM is not a file: $C_SIM_FASTA")
isfile(C_ASSIGN_SRC) || error("IGBENCH_C_ASSIGN is not a file: $C_ASSIGN_SRC")
const INCLUDE_C = parse(Float64, get(ENV, "IGBENCH_INCLUDE_C", "1.0"))
const WHOLE_FLANK = parse(Float64, get(ENV, "IGBENCH_C_WHOLE_FLANK", "1.0"))
const CONSTANT = ConstantLibrary(load_constant_alleles(C_SIM_FASTA);
                                 include_c = INCLUDE_C,
                                 whole_flank = WHOLE_FLANK)
const C_ASSIGN_ALLELES = load_constant_alleles(C_ASSIGN_SRC)

println("J ", get(ENV, "IGBENCH_J", DEFAULT_J))
println("aux ", AUX)
println("airr ", AIRR_PATH)
println("n ", N)
println("threads ", THREADS)
println("indel_p ", INDEL_P, " (", round(100 * INDEL_P; digits = 2), "% of reads)")
println("C sim ", C_SIM_FASTA, " alleles ", length(CONSTANT.alleles),
        " stub_len≈", isempty(CONSTANT.alleles) ? 0 : length(CONSTANT.alleles[1].sequence),
        " include_c ", CONSTANT.include_c, " whole_flank ", CONSTANT.whole_flank)
println("C assign ", C_ASSIGN_SRC, " alleles ", length(C_ASSIGN_ALLELES),
        " mean_len≈",
        isempty(C_ASSIGN_ALLELES) ? 0 :
        round(sum(length(a.sequence) for a in C_ASSIGN_ALLELES) / length(C_ASSIGN_ALLELES); digits = 1))
println("isotypes ", join(ISOTYPES, ", "))
println("IgSim ", pkgdir(IgSim))
println("mixcr enabled ", MIXCR_ENABLED)

gp = GermlinePaths(;
    v = get(ENV, "IGBENCH_V", DEFAULT_V),
    d = get(ENV, "IGBENCH_D", DEFAULT_D),
    j = get(ENV, "IGBENCH_J", DEFAULT_J),
)

airr = AirrSource[]
if !isempty(strip(AIRR_PATH))
    isfile(AIRR_PATH) || error("IGBENCH_AIRR is not a file: $AIRR_PATH")
    push!(airr, AirrSource(;
        id = "real_err2856339",
        db_label = "assign",
        path = AIRR_PATH,
        germline = gp,
        species = SPECIES,
        organism_param = ORGANISM,
        max_rows = N,
        label = "Real rhesus",
        use_gold = false,
    ))
end

man = DatasetManifest("igblast_swig";
    sim = [let iso = iso
               SimSource(; id = panel_source_id(iso), db_label = "assign",
                         germline = gp, species = SPECIES, n = N, seed = 1,
                         label = isotype_label(iso),
                         params_factory = () -> comparison_params(iso),
                         constant = CONSTANT)
           end for iso in ISOTYPES],
    airr,
)

function swig_prep(name, assigner, prep, extra = String[])
    SwiftIGAnnotator(;
        name,
        bin = BIN,
        threads = THREADS,
        extra_args = String["--vdj", "--assigner", assigner, extra...,
                            "--prepared-reference", prep],
    )
end

# Plain-header assign FASTA for tools — never overwrite the IMGT-style source.
const C_LOCUS_TAG = (ORGANISM == "human" || SPECIES == "human") ? "human_ighc" : "rhesus_ighc"
const C_ASSIGN_FASTA = write_constant_fasta(
    joinpath(ROOT, "deps", "c", "$(C_LOCUS_TAG)_assign_tools.fasta"), C_ASSIGN_ALLELES)
const STUB_LEN = isempty(CONSTANT.alleles) ? 0 : length(CONSTANT.alleles[1].sequence)
const C_TAG = "igsim_simstubs$(STUB_LEN)_assignfull"
println("C assign fasta ", C_ASSIGN_FASTA, " ", length(C_ASSIGN_ALLELES), " alleles tag ", C_TAG)

function ensure_igblast_c_db(fasta::AbstractString, tag::AbstractString)
    prefix = joinpath(ROOT, "deps", "igblast", "c", "$(C_LOCUS_TAG)_" * tag)
    stamp = prefix * ".nin"
    if isfile(stamp) && mtime(stamp) >= mtime(fasta)
        println("using IgBLAST C db $prefix")
        return prefix
    end
    mkpath(dirname(prefix))
    makeblastdb = IgBLAST.makeblastdb_path()
    isfile(makeblastdb) || error("makeblastdb not found at $makeblastdb")
    println("makeblastdb C → $prefix")
    success(`$makeblastdb -in $fasta -dbtype nucl -parse_seqids -out $prefix`) ||
        error("makeblastdb failed for $fasta")
    prefix
end

const C_DB = ensure_igblast_c_db(C_ASSIGN_FASTA, C_TAG)

PREP = ensure_prepared_reference(BIN, gp, ORGANISM, SWIG_VERSION;
                                 c_fasta = C_ASSIGN_FASTA, c_tag = C_TAG)
println("prepared-reference ", PREP)
isfile(AUX) || error("IGBENCH_AUX is not a file: $AUX")

tools = AbstractAnnotator[
    IgBLASTAnnotator(; name = "igblast-aux", organism_param = ORGANISM,
                     aux = AUX, num_threads = THREADS,
                     additional_params = Dict{String,String}("c_region_db" => C_DB)),
]
if SWIG_ONLY
    # v0.39+ default call: r_optimized, no --assigner. One binary only.
    push!(tools, swig_default_profile("swig", BIN, PREP))
    println("swig v$SWIG_VERSION → $BIN  profile r_optimized")
else
    if SWIG_GRID == "full"
        append!(tools, [
            swig_prep("swig-riat-prep", "riat_mp", PREP),
            swig_prep("swig-aer-prep", "aer", PREP),
            swig_prep("swig-aer-igblast-balanced", "aer", PREP,
                      String["--calling-profile", "igblast_balanced"]),
        ])
    end
    # Swig default: aer_robust + r_optimized. sensitive_d is opt-in
    # (IGBENCH_SWIG_GRID=aer_r or full).
    append!(tools, [
        swig_prep("swig-aer-robust-r-optimized", "aer_robust", PREP,
                  String["--calling-profile", "r_optimized"]),
    ])
    if SWIG_GRID in ("full", "aer_r")
        push!(tools, swig_prep("swig-aer-robust-sensitive-d", "aer_robust", PREP,
                               String["--calling-profile", "sensitive_d"]))
    end
    for ver in extra_swig_versions()
        extra_bin = ensure_swig_cli(ver)
        extra_prep = ensure_prepared_reference(extra_bin, gp, ORGANISM, ver;
                                               c_fasta = C_ASSIGN_FASTA, c_tag = C_TAG)
        push!(tools, swig_default_profile("swig-v$ver", extra_bin, extra_prep))
        println("swig v$ver → $extra_bin  profile r_optimized")
    end
end

if MIXCR_ENABLED
    MIXCR_BIN, MIXCR_VER = ensure_mixcr(MIXCR_VERSION_RAW)
    println("mixcr v$MIXCR_VER → $MIXCR_BIN")
    MIXCR_LIB = ensure_mixcr_library(MIXCR_BIN, gp, ORGANISM, MIXCR_TAXON_ID, MIXCR_VER;
                                     c_fasta = C_ASSIGN_FASTA, c_tag = C_TAG)
    println("mixcr library ", MIXCR_LIB)
    push!(tools, MiXCRAnnotator(;
        name = "mixcr",
        bin = MIXCR_BIN,
        species = ORGANISM,
        library = MIXCR_LIB,
        threads = THREADS,
        extra_args = String["--floating-right-alignment-boundary", "C"],
    ))
end

vdj_bin = locate_vdj_assign_bin()
vdj_skip = VDJ_ASSIGN_MODE in ("0", "false", "no", "off")
if !vdj_skip && !isempty(vdj_bin)
    vdj_extra = vdj_assign_extra_args()
    push!(tools, VdjAssignAnnotator(;
        name = "vdj-assign",
        bin = vdj_bin,
        threads = THREADS,
        profile = get(ENV, "VDJ_ASSIGN_PROFILE", "truth"),
        extra_args = vdj_extra,
    ))
    println("vdj-assign → $vdj_bin  profile ", get(ENV, "VDJ_ASSIGN_PROFILE", "truth"),
            isempty(vdj_extra) ? "" : "  extra " * join(vdj_extra, " "))
elseif VDJ_ASSIGN_MODE in ("1", "true", "yes", "on")
    error("vdj-assign binary not found (set VDJ_ASSIGN_BIN or put vdj-assign on PATH)")
else
    println("vdj-assign skipped (set VDJ_ASSIGN_BIN, or IGBENCH_VDJ_ASSIGN=1 to require it)")
end

store = DirectoryRunStore(OUT)
cache_dir = joinpath(OUT, "panel_cache")
# Only seed same-species caches — rhesus sims must not land in a human OUT.
if SPECIES == "rhesus" || ORGANISM == "rhesus_monkey"
    seed_panel_cache!(cache_dir, joinpath(OUT, "panel_cache_sim_igsim_indelp$(INDEL_P)_n$(N)"))
    seed_panel_cache!(cache_dir, joinpath(ROOT, "runs", "full", "igblast_swig_v0.38.5", "panel_cache"))
    seed_panel_cache!(cache_dir, joinpath(ROOT, "runs", "full", "igblast_swig_v0.38.3", "panel_cache"))
    seed_panel_cache!(cache_dir, joinpath(ROOT, "runs", "full", "igblast_swig_v0.38.1", "panel_cache"))
end
suite = suite_from_manifest(man, tools)
result = run_suite(suite;
                   mode = FullReportMode(),
                   store,
                   cache = PanelCache(cache_dir),
                   reuse_predictions = true)
println("wrote $(length(result.metrics)) metric rows → $(result.store_path)")
println("tools: ", join(tool_name.(tools), ", "))
print_allele_by_panel(result.metrics)
print_metric_by_panel(result.metrics, "span_start", "sim", "span_start vs sim")
print_metric_by_panel(result.metrics, "span_end", "sim", "span_end vs sim")
print_metric_by_panel(result.metrics, "allele", "igblast-aux", "allele vs igblast-aux")
print_metric_by_panel(result.metrics, "span_start", "igblast-aux", "span_start vs igblast-aux")
print_metric_by_panel(result.metrics, "span_end", "igblast-aux", "span_end vs igblast-aux")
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
