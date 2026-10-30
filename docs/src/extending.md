# Extending

## New tool (IgFormer example)

IgBench does **not** depend on IgFormer. In the IgFormer project:

```julia
using IgBench

igf = CallableAnnotator("igformer") do seqs, ids, germline
    # annotate against `germline` (assign FASTA paths); return Vector{CallRecord}
    CallRecord[]  # replace
end

suite = suite_from_manifest(manifest, [IgBLASTAnnotator(; organism_param="human"), igf])
run_suite(suite; mode = FullReportMode(), store = DirectoryRunStore("runs/full/end"))
```

SwiftIG / MiXCR / vdj-assign (no Julia package):

```julia
SwiftIGAnnotator(; bin = get(ENV, "SWIFTIG_BIN", "swiftig"), threads = 8)
MiXCRAnnotator(; bin = get(ENV, "MIXCR_BIN", "mixcr"),
               species = "rhesus_monkey",
               library = "/path/to/rhesus_monkey-IGH.json.gz",
               preset = "generic-amplicon",
               threads = 8)
VdjAssignAnnotator(; bin = get(ENV, "VDJ_ASSIGN_BIN", "vdj-assign"),
                   threads = 8,
                   profile = "truth")
```

MiXCR needs a license (`MI_LICENSE` or `MI_LICENSE_FILE`) and a prepared
library (`mixcr buildLibrary` from V/D/J FASTAs). The timed window is
`mixcr align`; library build and `exportAirr` are outside the clock. MiXCR ≥4.7
requires `--preset` (default `generic-amplicon`) and
`--assemble-clonotypes-by` (default `CDR3`).

`vdj-assign` reads the same V/D/J FASTAs as the panel (no library build).
The timed window is the process itself; writing the query FASTA and parsing
AIRR are outside the clock. `--profile` is `truth` (CLI default), `r`,
`igblast`, or `sensitive-d`. Accuracy uses the same allele and span metrics
as the other tools.

## New metric

```julia
struct MyMetric <: AbstractMetric end
IgBench.metric_name(::MyMetric) = "mine"
function IgBench.evaluate(::MyMetric, pred, ref)
    MetricValue(v=0.0, d=0.0, j=0.0, n=length(pred))
end
```

## New panel

Subtype [`AbstractPanel`](@ref) and implement `load_panel` → [`PanelData`](@ref).

## GenAIRR (external simulator)

GenAIRR is **not** a Julia dependency. Install the Python package
(`pip install GenAIRR`) and use [`GenAIRRSource`](@ref) / [`GenAIRRPanel`](@ref).
`scripts/genairr_simulate.py` exports the bundled germline and simulates AIRR
TSV with 1-based spans (`airr_strict`). Gold `v/d/j_call` are GenAIRR's AIRR
fields (comma-separated ties when alleles are indistinguishable), scored with
Jaccard on allele sets. Assign FASTA for tools is the exported GenAIRR allele
set (e.g. `rhesus_igh`), not a separate Mac/IMGT pull.

```julia
src = GenAIRRSource(; id = "sim_genairr_igm", config = "rhesus_igh",
                    n = 1000, seed = 1, shm_rate = GENAIRR_SHM_IGM,
                    indel_p = 0.003, label = "IgM")
man = DatasetManifest("genairr"; genairr = [src])
suite = suite_from_manifest(man, tools)
```

Optional secreted C uses the same [`place_constant`](@ref) path as IgSim
(`constant = ConstantLibrary(...)`). Override Python with `IGBENCH_PYTHON`.
`productive_only` defaults to `false` (high SHM + reject-nonproductive is very
slow); set `productive_only=true` if you need only productive finals.
