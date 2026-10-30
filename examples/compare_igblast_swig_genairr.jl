# Compare IgBLAST vs swig-cli vs MiXCR (optional vdj-assign) on GenAIRR
# (bundled rhesus_igh) with IgM/IgG SHM rates + secreted C placement.
#
# Independent of IgSim: gold alleles/spans come from GenAIRR; tools assign
# against GenAIRR-exported V/D/J FASTA (+ gl.aux). Real AIRR is skipped by
# default (allele names would not match GenAIRR gold).
#
# Requires: pip install GenAIRR  (Python via IGBENCH_PYTHON, default python3)
#
#   export IGBENCH_N=50000 IGBENCH_THREADS=8
#   export IGBENCH_INDEL_P=0.003
#   export IGBENCH_ISOTYPES=igm,igg
#   export SWIG_VERSION=0.39.7
#   export IGBENCH_SWIG_ONLY=1
#   export IGBENCH_SWIG_ADD=
#   export MIXCR_VERSION=4.7.0
#   export MI_LICENSE=...
#   export IGBENCH_OUT=$PWD/runs/full/igblast_swig_genairr_v0.39.7_n50k_c
#   julia --project=. examples/compare_igblast_swig_genairr.jl
##
# Never commit MI_LICENSE; pass it only via the environment.

using IgBench
using Downloads
using JSON

IgBench.load_igblast_extension!()
import IgBLAST

const DEFAULT_C = "/home/mateusz/IgHExpressed2026/database/Macaca_mullata-IGHC.fasta"
const GENAIRR_CONFIG = get(ENV, "IGBENCH_GENAIRR_CONFIG", "rhesus_igh")

const ROOT = dirname(@__DIR__)
const SWIG_VERSION = lstrip(get(ENV, "SWIG_VERSION", get(ENV, "SWIG_NEW", "0.39.7")), 'v')
const MIXCR_VERSION_RAW = get(ENV, "MIXCR_VERSION", "4.7.0")
const MIXCR_ENABLED = lowercase(get(ENV, "IGBENCH_MIXCR", "1")) ∉ ("0", "false", "no", "off")
const VDJ_ASSIGN_MODE = lowercase(strip(get(ENV, "IGBENCH_VDJ_ASSIGN", "auto")))
const N = parse(Int, get(ENV, "IGBENCH_N", "50000"))
const THREADS = parse(Int, get(ENV, "IGBENCH_THREADS", "8"))
const INDEL_P = parse(Float64, get(ENV, "IGBENCH_INDEL_P", "0.003"))
const ORGANISM = get(ENV, "IGBENCH_ORGANISM", "rhesus_monkey")
const SPECIES = get(ENV, "IGBENCH_SPECIES", "rhesus")
const MIXCR_TAXON_ID = parse(Int, get(ENV, "MIXCR_TAXON_ID",
                                      ORGANISM == "human" || SPECIES == "human" ? "9606" : "9544"))
# Real AIRR skipped by default (GenAIRR allele names ≠ Mac ERR2856339 calls).
const AIRR_PATH = get(ENV, "IGBENCH_AIRR", "")
const SWIG_GRID = lowercase(get(ENV, "IGBENCH_SWIG_GRID", "aer_r"))
const SWIG_ONLY = lowercase(strip(get(ENV, "IGBENCH_SWIG_ONLY", "1"))) in
    ("1", "true", "yes", "on")
const OUT = get(ENV, "IGBENCH_OUT",
                joinpath(ROOT, "runs", "full", "igblast_swig_genairr_v$(SWIG_VERSION)_n$(N)_c"))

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
    "sim_genairr_$(isotype)_indelp$(INDEL_P)_n$(N)"
end

function shm_rate_for(isotype::AbstractString)
    isotype == "igg" ? GENAIRR_SHM_IGG : GENAIRR_SHM_IGM
end

function isotype_label(isotype::AbstractString)
    isotype == "igg" ? "IgG" : "IgM"
end

"""Extra swig releases from `IGBENCH_SWIG_ADD` (comma-separated; default empty)."""
function extra_swig_versions_genairr()
    raw = strip(get(ENV, "IGBENCH_SWIG_ADD", ""))
    out = String[]
    for part in split(raw, ',')
        ver = lstrip(strip(String(part)), 'v')
        isempty(ver) && continue
        ver == SWIG_VERSION && continue
        ver in out || push!(out, ver)
    end
    out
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
                                   c_fasta::AbstractString = "")
    # Keep GenAIRR-exported alleles out of the Mac-IgBLAST prepared-ref cache.
    tag0 = organism * "_genairr"
    tag = isempty(c_fasta) ? tag0 : tag0 * "_c"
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
                              c_fasta::AbstractString = "")
    IgBench.require_mixcr_license!(bin)
    isnothing(gp.d) && error("MiXCR library build requires a D germline FASTA")
    ver = lstrip(String(version), 'v')
    # Distinct from Mac-FASTA MiXCR libs used by the IgSim recipe.
    tag0 = species * "-genairr"
    tag = isempty(c_fasta) ? tag0 : tag0 * "-c"
    out_dir = joinpath(ROOT, "deps", "mixcr", "libs", "v$ver", tag)
    mkpath(out_dir)
    lib_name = "$tag0-IGH"
    out_json = joinpath(out_dir, "$lib_name.json.gz")
    if isfile(out_json)
        println("using MiXCR library $out_json")
        return out_json
    end
    cmd = `$bin buildLibrary --v-genes-from-fasta $(gp.v) --v-gene-feature VRegion --d-genes-from-fasta $(gp.d) --j-genes-from-fasta $(gp.j) --chain IGH --taxon-id $taxon_id --species $species`
    isempty(c_fasta) || (cmd = `$cmd --c-genes-from-fasta $c_fasta --c-gene-feature CRegion`)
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
            "allele_v", "allele_d", "allele_j",
            "span_start_v", "span_start_d", "span_start_j",
            "span_end_v", "span_end_d", "span_end_j",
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
                tm = lookup_timing(timing, panel, tool)
                ref_out = String(ref) in ("sim", ":sim", ":gold") ? "sim" : String(ref)
                push!(rows, Dict{String,Any}(
                    "panel" => panel, "label" => label, "tool" => tool, "ref" => ref_out,
                    "allele_v" => al["v"], "allele_d" => al["d"], "allele_j" => al["j"],
                    "span_start_v" => isnothing(st) ? "" : st["v"],
                    "span_start_d" => isnothing(st) ? "" : st["d"],
                    "span_start_j" => isnothing(st) ? "" : st["j"],
                    "span_end_v" => isnothing(sp) ? "" : sp["v"],
                    "span_end_d" => isnothing(sp) ? "" : sp["d"],
                    "span_end_j" => isnothing(sp) ? "" : sp["j"],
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
const C_FASTA = get(ENV, "IGBENCH_C", DEFAULT_C)
isfile(C_FASTA) || error("IGBENCH_C is not a file: $C_FASTA")
const CONSTANT = ConstantLibrary(load_constant_alleles(C_FASTA))

const GERMLINE_DIR = get(ENV, "IGBENCH_GENAIRR_GERMLINE",
                         joinpath(ROOT, "deps", "genairr", GENAIRR_CONFIG))
# Export once so tools and GenAIRRSource share the same assign FASTA.
_probe = GenAIRRSource(; id = "probe", config = GENAIRR_CONFIG,
                       germline_dir = GERMLINE_DIR, n = 1, seed = 1)
gp = ensure_genairr_germline!(_probe)
const AUX = get(ENV, "IGBENCH_AUX", genairr_aux_path(_probe))
isfile(AUX) || error("IgBLAST aux missing: $AUX")

println("GenAIRR config ", GENAIRR_CONFIG)
println("V ", gp.v)
println("D ", gp.d)
println("J ", gp.j)
println("aux ", AUX)
println("airr ", isempty(AIRR_PATH) ? "(skipped)" : AIRR_PATH)
println("n ", N)
println("threads ", THREADS)
println("indel_p ", INDEL_P, " (", round(100 * INDEL_P; digits = 2), "% of reads)")
println("shm igm ", GENAIRR_SHM_IGM, " igg ", GENAIRR_SHM_IGG)
println("C ", C_FASTA, " alleles ", length(CONSTANT.alleles),
        " include_c ", CONSTANT.include_c, " whole_flank ", CONSTANT.whole_flank)
println("isotypes ", join(ISOTYPES, ", "))
println("out ", OUT)
println("mixcr enabled ", MIXCR_ENABLED)

airr = AirrSource[]
if !isempty(strip(AIRR_PATH))
    isfile(AIRR_PATH) || error("IGBENCH_AIRR is not a file: $AIRR_PATH")
    push!(airr, AirrSource(;
        id = "real_airr",
        db_label = "genairr_$(GENAIRR_CONFIG)",
        path = AIRR_PATH,
        germline = gp,
        species = SPECIES,
        organism_param = ORGANISM,
        max_rows = N,
        label = "Real AIRR",
        use_gold = false,
    ))
end

man = DatasetManifest("igblast_swig_genairr";
    genairr = [let iso = iso
                   GenAIRRSource(;
                       id = panel_source_id(iso),
                       db_label = "genairr_$(GENAIRR_CONFIG)",
                       config = GENAIRR_CONFIG,
                       germline_dir = GERMLINE_DIR,
                       species = SPECIES,
                       organism_param = ORGANISM,
                       n = N, seed = 1,
                       shm_rate = shm_rate_for(iso),
                       indel_p = INDEL_P,
                       label = isotype_label(iso),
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

const C_SECRETED = write_constant_fasta(joinpath(ROOT, "deps", "c", "rhesus_ighc_secreted.fasta"),
                                        CONSTANT.alleles)
println("C fasta ", C_SECRETED, " ", length(CONSTANT.alleles), " alleles")

function ensure_igblast_c_db(fasta::AbstractString)
    prefix = joinpath(ROOT, "deps", "igblast", "c", "rhesus_ighc")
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

const C_DB = ensure_igblast_c_db(C_SECRETED)

PREP = ensure_prepared_reference(BIN, gp, ORGANISM, SWIG_VERSION; c_fasta = C_SECRETED)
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
    for ver in extra_swig_versions_genairr()
        extra_bin = ensure_swig_cli(ver)
        extra_prep = ensure_prepared_reference(extra_bin, gp, ORGANISM, ver; c_fasta = C_SECRETED)
        push!(tools, swig_default_profile("swig-v$ver", extra_bin, extra_prep))
        println("swig v$ver → $extra_bin  profile r_optimized")
    end
end

if MIXCR_ENABLED
    MIXCR_BIN, MIXCR_VER = ensure_mixcr(MIXCR_VERSION_RAW)
    println("mixcr v$MIXCR_VER → $MIXCR_BIN")
    MIXCR_LIB = ensure_mixcr_library(MIXCR_BIN, gp, ORGANISM, MIXCR_TAXON_ID, MIXCR_VER;
                                     c_fasta = C_SECRETED)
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
