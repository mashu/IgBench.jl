using Test
using IgBench
using JSON
import IgSim
using Random
using Sockets

const FIX = joinpath(@__DIR__, "fixtures")
const VFA = joinpath(FIX, "V.fasta")
const DFA = joinpath(FIX, "D.fasta")
const JFA = joinpath(FIX, "J.fasta")

@testset "allele score (comma only)" begin
    @test parse_allele_calls("IGHV1-69*01/IGHV1-69D*01") ==
          ["IGHV1-69*01/IGHV1-69D*01"]
    @test parse_allele_calls("A,B") == ["A", "B"]
    @test parse_allele_calls("A, B, C") == ["A", "B", "C"]
    @test primary_allele_call("IGHV1-46*01,IGHV1-46*03") == "IGHV1-46*01"
    @test primary_allele_call("IGHV1-69*01/IGHV1-69D*01") ==
          "IGHV1-69*01/IGHV1-69D*01"
    @test allele_score("A", "A") == 1
    @test allele_score("A,B", "A") ≈ 1 / 2
    @test allele_score("A", "A,B") ≈ 1 / 2
    @test allele_score("B", "A,B") ≈ 1 / 2
    @test allele_score("A,B", "B,A") == 1
    @test allele_score("A,B,C", "A") ≈ 1 / 3
    @test allele_score("A,C", "A,B") ≈ 1 / 3
    @test allele_score("C", "A") == 0
    @test allele_score("A/B", "A") == 0
    @test allele_score("A/B", "A/B") == 1
    @test allele_score("A,B", "A,B") == 1
    @test allele_score("", "") == 1
    @test allele_score("D", "") == 0
    @test allele_score("", "D") == 0
    @test allele_score("", "IGHV1-46*01") == 0
    @test allele_score("IGHV1-69*01/IGHV1-69D*01",
                       "IGHV1-69*01/IGHV1-69D*01") == 1
    @test call_field_empty("") && call_field_empty("NA") && call_field_empty(".")
    names = metric_name.(default_metrics())
    @test names == ["allele", "call_present", "call_extra", "span_iou", "span_start",
                    "span_end", "span_present", "span_mae", "span_start_mae", "span_end_mae"]
    @test "region_mae" in metric_name.(agreement_metrics())
end

@testset "spans" begin
    @test span_iou(Span(1, 10), Span(5, 15)) ≈ 6 / 15
    @test span_iou(EMPTY_SPAN, Span(1, 5)) == 0.0
    @test isnan(span_iou(Span(1, 5), EMPTY_SPAN))
    gold = Span(27, 314)
    pred = Span(31, 314)
    @test span_iou(pred, gold) ≈ 284 / 288
    @test span_exact(pred, gold) == 0
    @test span_start(pred, gold) == 0
    @test span_end(pred, gold) == 1
    @test span_stop(pred, gold) == 1
    @test span_exact(EMPTY_SPAN, gold) == 0
    @test isnan(span_exact(pred, EMPTY_SPAN))
end

@testset "airr io roundtrip" begin
    rows = [
        CallRecord("s1", "ACGT", "V1*01", "D1*01", "J1*01", Span(1, 2), Span(3, 3), Span(4, 4)),
        CallRecord("s2", "TTTT", "V2*01", "", "J2*01"),
    ]
    path = joinpath(tempdir(), "igbench_airr_test.tsv.gz")
    write_airr_calls(path, rows)
    back = read_airr_calls(path)
    @test length(back) == 2
    @test back[1].v_call == "V1*01"
    @test back[1].v_span == Span(1, 2)
    @test back[1].c_call == ""
    @test back[2].d_call == ""
    with_c = [CallRecord("s3", "ACGTACGT", "V", "", "J", Span(1, 2), EMPTY_SPAN, Span(3, 4),
                         "IGHG2*08", Span(5, 8))]
    write_airr_calls(path, with_c)
    restored = read_airr_calls(path)
    @test restored[1].c_call == "IGHG2*08"
    @test restored[1].c_span == Span(5, 8)
    @test restored[1].sequence[5:8] == "ACGT"
end

@testset "joined calls tsv" begin
    gold = [
        CallRecord("s1", "ACGT", "Vg", "Dg", "Jg", Span(1, 2), Span(3, 3), Span(4, 4)),
        CallRecord("s2", "TTTT", "V2", "", "J2", Span(1, 2), EMPTY_SPAN, Span(3, 4)),
    ]
    igb = [
        CallRecord("s1", "ACGT", "Vi", "Di", "Ji", Span(1, 2), Span(3, 3), Span(4, 4)),
        CallRecord("s2", "TTTT", "V2", "Dx", "J2", Span(1, 2), Span(2, 2), Span(3, 4)),
    ]
    sw = [
        CallRecord("s1", "ACGT", "Vs", "", "Js", Span(1, 2), EMPTY_SPAN, Span(4, 4)),
        CallRecord("s2", "TTTT", "V2", "Ds", "J2", Span(1, 2), Span(2, 2), Span(3, 4)),
    ]
    path = joinpath(tempdir(), "igbench_joined.tsv")
    named = ["igblast-aux" => igb, "swig-aer-robust-sensitive-d" => sw]
    write_joined_calls(path, gold, named; panel = "IgM")
    lines = readlines(path)
    @test length(lines) == 3
    hdr = split(lines[1], '\t')
    @test hdr[1:3] == ["panel", "sequence_id", "sequence"]
    @test "sim_d_call" in hdr
    @test "igblast-aux_d_call" in hdr
    @test "swig-aer-robust-sensitive-d_d_sequence_start" in hdr
    r1 = split(lines[2], '\t')
    col = Dict(h => i for (i, h) in enumerate(hdr))
    @test r1[col["panel"]] == "IgM"
    @test r1[col["sim_d_call"]] == "Dg"
    @test r1[col["igblast-aux_d_call"]] == "Di"
    @test r1[col["swig-aer-robust-sensitive-d_d_call"]] == ""
    @test r1[col["swig-aer-robust-sensitive-d_d_sequence_start"]] == ""
    @test r1[col["igblast-aux_d_sequence_end"]] == "3"
end

@testset "AlleleAccuracy + span metrics" begin
    gold = [
        CallRecord("a", "AAA", "V1*01", "D1*01", "J1*01", Span(1, 1), Span(2, 2), Span(3, 3)),
        CallRecord("b", "BBB", "V2*01", "", "J2*01", Span(1, 1), EMPTY_SPAN, Span(2, 2)),
    ]
    pred = [
        CallRecord("a", "AAA", "V1*01", "D1*01", "J1*01", Span(1, 1), Span(2, 2), Span(3, 3)),
        CallRecord("b", "BBB", "V2*01", "", "J9*01", Span(1, 1), EMPTY_SPAN, Span(2, 2)),
    ]
    m = evaluate(AlleleAccuracy(), pred, gold)
    @test m.v == 1.0
    @test m.j == 0.5
    @test m.d == 1.0
    @test m.n == 2
    @test m.d_n == 2
    @test m.v_n == 2 && m.j_n == 2

    gold2 = [
        CallRecord("a", "AAA", "A", "D", "J"),
        CallRecord("b", "BBB", "", "X", "J"),
    ]
    pred2 = [
        CallRecord("a", "AAA", "A,B", "D", "J"),
        CallRecord("b", "BBB", "Z", "", "J"),
    ]
    f = evaluate(AlleleAccuracy(), pred2, gold2)
    @test f.v ≈ 0.25 && f.v_n == 2
    @test f.d == 0.5 && f.d_n == 2
    @test f.j == 1.0 && f.j_n == 2
    nod = evaluate(AlleleAccuracy(),
                   CallRecord[CallRecord("a", "AAA", "V", "", "J")],
                   CallRecord[CallRecord("a", "AAA", "V", "", "J")])
    @test nod.d == 1.0 && nod.d_n == 1
    nfp = evaluate(AlleleAccuracy(),
                   CallRecord[CallRecord("a", "AAA", "V", "D1", "J")],
                   CallRecord[CallRecord("a", "AAA", "V", "", "J")])
    @test nfp.d == 0.0 && nfp.d_n == 1
    cm = call_metrics(["A,B"], [""], ["J"], ["A"], ["X"], ["J"])
    @test cm.v ≈ 0.5 && cm.d == 0.0 && cm.j == 1.0
    @test cm isa MetricValue

    gold_span = [
        CallRecord("a", "AAA", "V", "D", "J", Span(27, 314), Span(10, 20), Span(30, 40)),
        CallRecord("b", "BBB", "V", "D", "J", Span(1, 10), Span(11, 15), Span(16, 20)),
    ]
    pred_span = [
        CallRecord("a", "AAA", "V", "D", "J", Span(31, 314), Span(10, 20), Span(30, 40)),
        CallRecord("b", "BBB", "V", "", "J", EMPTY_SPAN, EMPTY_SPAN, Span(16, 20)),
    ]
    iou = evaluate(SpanIoU(), pred_span, gold_span)
    @test iou.v ≈ (284 / 288 + 0.0) / 2
    @test iou.d == 0.5
    @test iou.j == 1.0
    ex = evaluate(SpanExact(), pred_span, gold_span)
    @test ex.v == 0.0
    @test ex.d == 0.5
    @test ex.j == 1.0
    st = evaluate(SpanStart(), pred_span, gold_span)
    @test st.v == 0.0
    @test st.d == 0.5
    sp = evaluate(SpanEnd(), pred_span, gold_span)
    @test sp.v == 0.5
    cp = evaluate(CallPresent(), pred2, gold2)
    @test cp.v == 1.0 && cp.v_n == 1
    @test cp.d == 0.5 && cp.d_n == 2
    @test cp.j == 1.0
    pr = evaluate(SpanPresent(), pred_span, gold_span)
    @test pr.v == 0.5 && pr.d == 0.5 && pr.j == 1.0
    gold_reg = [
        CallRecord("a", "AAA", "V", "D", "J", Span(1, 10), Span(11, 15), Span(16, 20),
                   "", EMPTY_SPAN,
                   RegionSpans(Span(1, 3), Span(4, 5), Span(6, 7), Span(8, 9),
                               Span(10, 12), Span(13, 15), Span(16, 18))),
        CallRecord("b", "BBB", "V", "D", "J", Span(1, 10), Span(11, 15), Span(16, 20),
                   "", EMPTY_SPAN,
                   RegionSpans(Span(1, 2), EMPTY_SPAN, Span(3, 4), EMPTY_SPAN,
                               Span(5, 6), Span(7, 9), Span(10, 12))),
    ]
    pred_reg = [
        CallRecord("a", "AAA", "V", "D", "J", Span(1, 10), Span(11, 15), Span(16, 20),
                   "", EMPTY_SPAN,
                   RegionSpans(Span(1, 3), Span(4, 5), Span(6, 7), Span(8, 9),
                               Span(10, 12), Span(13, 16), Span(16, 18))),
        CallRecord("b", "BBB", "V", "D", "J", Span(1, 10), Span(11, 15), Span(16, 20),
                   "", EMPTY_SPAN,
                   RegionSpans(Span(1, 2), EMPTY_SPAN, Span(3, 5), EMPTY_SPAN,
                               Span(5, 6), Span(7, 9), EMPTY_SPAN)),
    ]
    rex = evaluate(RegionExact(), pred_reg, gold_reg)
    @test rex.fwr1 == 1.0 && rex.fwr1_n == 2
    @test rex.cdr1 == 1.0 && rex.cdr1_n == 1
    @test rex.fwr2 == 0.5 && rex.fwr2_n == 2
    @test rex.cdr3 == 0.5 && rex.cdr3_n == 2
    @test rex.fwr4 == 0.5 && rex.fwr4_n == 2
    rst = evaluate(RegionStart(), pred_reg, gold_reg)
    @test rst.cdr3 == 1.0
    @test rst.fwr4 == 0.5
    rmae = evaluate(RegionMae(), pred_reg, gold_reg)
    @test rmae.fwr1 == 0.0
    @test rmae.cdr3 ≈ 0.25  # |0|+|1| / 2 on first read only? wait both reads: (0.5 + 0)/2 = 0.25
    @test rmae.fwr4 == 0.0  # only first scored (second pred empty → skip); first exact
    @test rmae.fwr4_n == 1
    @test span_mae(Span(1, 10), Span(1, 12)) == 1.0
    @test span_start_mae(Span(5, 10), Span(1, 10)) == 4.0
    @test isnan(span_mae(EMPTY_SPAN, Span(1, 10)))
    gold_extra = [
        CallRecord("a", "AAA", "V", "", "J"),
        CallRecord("b", "BBB", "V", "", "J"),
        CallRecord("c", "CCC", "V", "D", "J"),
    ]
    pred_extra = [
        CallRecord("a", "AAA", "V", "X", "J"),
        CallRecord("b", "BBB", "V", "", "J"),
        CallRecord("c", "CCC", "V", "", "J"),
    ]
    xe = evaluate(CallExtra(), pred_extra, gold_extra)
    @test xe.d == 0.5 && xe.d_n == 2
    @test isnan(xe.v) && xe.v_n == 0
    xp = evaluate(CallPresent(), pred_extra, gold_extra)
    @test xp.d == 0.0 && xp.d_n == 1
    mh = IgBench.call_miss_hists(pred_span, gold_span, "p", "t")
    @test mh["d_miss"] == 1
    @test mh["d"]["n"] == 1
    @test mh["d"]["bins"] == [[5, 1]]
    @test length(mh["d_reads"]) == 1
    @test mh["d_reads"][1]["sequence_id"] == "b"
    @test mh["d_reads"][1]["length"] == 5
    @test mh["d_reads"][1]["sequence"] == "BBB"
    mh_bins = IgBench.call_miss_hists(pred_span, gold_span, "p", "t"; include_reads = false)
    @test mh_bins["d_miss"] == 1
    @test isempty(mh_bins["d_reads"])
    gtrim = CallRecord("r1", "NNNNTTGGGNNN", "V", "IGHD1", "J",
                       Span(1, 4), Span(5, 9), Span(10, 12))
    ptrim = CallRecord("r1", "NNNNTTGGGNNN", "V", "", "J",
                       Span(1, 4), EMPTY_SPAN, Span(10, 12))
    mt = IgBench.call_miss_hists(CallRecord[ptrim], CallRecord[gtrim], "p", "t")
    @test mt["d_reads"][1]["d_nt"] == "TTGGG"
    @test mt["d_reads"][1]["length"] == 5
    recs = call_records(["A"], ["D"], ["J"]; prefix = "x")
    @test length(recs) == 1 && recs[1].sequence_id == "x1" && recs[1].v_call == "A"
end

@testset "SimGoldPanel + run_suite Fake" begin
    gp = GermlinePaths(; v = VFA, d = DFA, j = JFA)
    db = IgSim.load_germline(; v = VFA, d = DFA, j = JFA)
    hold = String[db.v[1].name]
    src = SimSource(; id = "toy", db_label = "fix", germline = gp, species = "toy_species",
                    holdout_v = hold, n = 8, seed = 1)
    panel = SimGoldPanel(src, :all; n = 8)
    @test occursin("assign=fix", panel.id)
    @test occursin("sim=all", panel.id)
    @test !occursin("held", panel.id) && !occursin("seen", panel.id) &&
          !occursin("closed", panel.id)
    data = load_panel(panel)
    @test length(data.sequences) == 8
    @test !isnothing(data.gold)
    @test data.meta["sim_set"] == "all"
    @test data.meta["assign_v"] == VFA

    labeled = SimSource(; id = "toy", db_label = "fix", germline = gp,
                        species = "toy_species", holdout_v = hold, n = 8, seed = 1,
                        label = "IgM")
    @test load_panel(SimGoldPanel(labeled, :all; n = 8)).meta["label"] == "IgM"

    closed = SimGoldPanel(src, :minus_holdout; n = 8, assign = gp, assign_label = "train")
    @test occursin("assign=train", closed.id)
    @test occursin("sim=minus_holdout", closed.id)
    cdata = load_panel(closed)
    @test cdata.germline.v == VFA
    @test cdata.meta["sim_set"] == "minus_holdout"
    @test cdata.meta["db_label"] == "train"
    @test cdata.meta["sim_v"] == VFA

    tool = FakeAnnotator("perfect"; gold = data.gold)
    suite = BenchSuite("smoke";
                       panels = [panel],
                       tools = [tool],
                       compares = [CompareSpec("perfect", ":gold")],
                       timing = TimingSpec(warmup = 0, repeats = 1))
    outdir = mktempdir()
    store = DirectoryRunStore(outdir)
    result = run_suite(suite; mode = FullReportMode(timing_warmup = 0, timing_repeats = 1),
                       store, step = 42, tags = (; epoch = 1))
    @test result.step == 42
    @test any(r -> r["metric"] == "allele" && r["v"] == 1.0, result.metrics)
    @test any(r -> r["metric"] == "span_start", result.metrics)
    @test !any(r -> r["metric"] == "span_exact", result.metrics)
    @test isfile(joinpath(outdir, "metrics.jsonl"))
    @test isfile(joinpath(outdir, "metrics.json"))
    @test isfile(joinpath(outdir, "metrics.tsv"))
    @test isfile(joinpath(outdir, "timing.tsv"))
    tsv_hdr = split(first(eachline(joinpath(outdir, "metrics.tsv"))), '\t')
    @test tsv_hdr[1:4] == ["panel", "pred", "ref", "metric"]
    @test occursin("perfect", read(joinpath(outdir, "metrics.tsv"), String))
    @test isfile(joinpath(outdir, "summary.md"))
    @test isfile(joinpath(outdir, "report.html"))
    @test isfile(joinpath(outdir, "report.json"))
    @test isfile(joinpath(outdir, "manifest.json"))
    @test !isfile(joinpath(outdir, "span_gallery.json"))
    @test !isfile(joinpath(outdir, "call_miss.json"))
    html = read(joinpath(outdir, "report.html"), String)
    report_json = JSON.parsefile(joinpath(outdir, "report.json"))
    @test !haskey(report_json, "span_gallery")
    @test !haskey(report_json, "call_miss")
    @test !occursin("\"gold_gl_seq\"", html)
    @test report_json["schema_version"] == IgBench.SCHEMA_VERSION
    @test occursin("smoke", html)
    @test occursin("window.IGBENCH", html)
    @test occursin("WASM viewer", html)
    @test occursin("IgBench.serve", html)
    @test !occursin("fillMsa", html)
    @test !occursin("gold_gl_seq", html)
    sim_fa = joinpath(outdir, "simulations", "toy__assign_fix__sim_all.fasta")
    sim_airr = joinpath(outdir, "simulations", "toy__assign_fix__sim_all.airr.tsv.gz")
    @test isfile(sim_fa)
    @test isfile(sim_airr)
    @test occursin(">" * data.ids[1], read(sim_fa, String))
    panels_json = JSON.parsefile(joinpath(outdir, "panels.json"))
    @test panels_json[data.id]["sim_fasta"] == "simulations/toy__assign_fix__sim_all.fasta"
    gfa = joinpath(outdir, panels_json[data.id]["germline_fasta"])
    @test isfile(gfa)
    @test occursin(">IGHV1-1*01", read(gfa, String))
    @test !occursin("__IGBENCH_DATA__", html)
    @test !isempty(result.timing)
    @test haskey(result.timing[1], "wall_s")
    @test haskey(result.timing[1], "n_sequences")
    @test haskey(result.timing[1], "seq_per_s")
end

@testset "suite_from_manifest + diagnostic" begin
    gp = GermlinePaths(; v = VFA, d = DFA, j = JFA)
    db = IgSim.load_germline(; v = VFA, d = DFA, j = JFA)
    hold = String[db.v[1].name]
    src = SimSource(; id = "toy", db_label = "fix", germline = gp, species = "sp",
                    holdout_v = hold, n = 16, seed = 2)
    data = load_panel(SimGoldPanel(src, :all; n = 16))
    airr_path = joinpath(tempdir(), "igbench_mini.airr.tsv")
    write_airr_calls(airr_path, data.gold)
    man = DatasetManifest("mini";
                          sim = [src],
                          airr = [AirrSource(; id = "real_toy", db_label = "fix",
                                            path = airr_path,
                                            germline = gp, species = "sp",
                                            max_rows = 16)])
    tool2 = CallableAnnotator("echo2") do seqs, ids, germline
        CallRecord[CallRecord(ids[i], seqs[i], "", "", "") for i in eachindex(ids)]
    end
    suite = suite_from_manifest(man, [tool2]; timing = TimingSpec(warmup = 0, repeats = 0))
    @test length(suite.panels) == 4  # sim all/minus_holdout/holdout_only + one AIRR
    @test all(p -> occursin("assign=", p.id), suite.panels)
    result = run_suite(suite; mode = DiagnosticMode(max_sequences = 4), store = nothing)
    @test result.mode == "diagnostic"
    @test !isempty(result.metrics)
    diagdir = mktempdir()
    run_suite(suite; mode = DiagnosticMode(max_sequences = 4),
              store = DirectoryRunStore(diagdir))
    @test isfile(joinpath(diagdir, "metrics.json"))
    @test isfile(joinpath(diagdir, "metrics.tsv"))
    @test !isfile(joinpath(diagdir, "report.html"))
    @test !isfile(joinpath(diagdir, "summary.md"))
end

function extract_igbench_json(html::AbstractString)
    marker = "window.IGBENCH = "
    i = findfirst(marker, html)
    i === nothing && error("missing IGBENCH payload")
    start = nextind(html, last(i))
    tag = findnext("</script>", html, start)
    tag === nothing && error("unterminated IGBENCH payload")
    blob = strip(html[start:prevind(html, first(tag))])
    endswith(blob, ';') && (blob = chop(blob))
    blob
end

@testset "html report" begin
    payload = Dict{String,Any}(
        "schema_version" => 2,
        "suite" => "mini-suite",
        "mode" => "full",
        "step" => 7,
        "tags" => Dict{String,Any}("epoch" => 1),
        "tools" => ["perfect", "other"],
        "panels" => Dict{String,Any}("p1" => Dict{String,Any}("sim_set" => "all")),
        "metrics" => [
            Dict{String,Any}("panel" => "p1", "pred" => "perfect", "ref" => ":gold",
                             "metric" => "allele", "species" => "sp",
                             "v" => 0.875, "d" => 1.0, "j" => 0.5, "n" => 8),
            Dict{String,Any}("panel" => "p1", "pred" => "other", "ref" => ":gold",
                             "metric" => "allele", "species" => "sp",
                             "v" => 0.4, "d" => 0.2, "j" => 0.1, "n" => 8),
        ],
        "timing" => [
            Dict{String,Any}("panel" => "p1", "tool" => "perfect",
                             "wall_s" => 0.01, "n_sequences" => 8, "seq_per_s" => 800.0),
        ],
    )
    html = IgBench.html_report(payload)
    @test occursin("mini-suite", html)
    @test occursin("schema_version", html)
    @test occursin("0.875", html)
    @test !occursin("__IGBENCH_DATA__", html)
    parsed = JSON.parse(extract_igbench_json(html))
    @test parsed["suite"] == "mini-suite"
    @test parsed["schema_version"] == 2
    @test parsed["metrics"][1]["v"] == 0.875
    @test parsed["tools"] == ["perfect", "other"]
    @test occursin("WASM viewer", html)
    @test occursin("id=\"metrics\"", html)

    payload["suite"] = "</script><script>alert(1)</script>"
    html_bad = IgBench.html_report(payload)
    @test occursin("\\u003c/script>", html_bad)
    @test count("</script>", html_bad) == 2
    parsed_bad = JSON.parse(extract_igbench_json(html_bad))
    @test parsed_bad["suite"] == "</script><script>alert(1)</script>"
end

function http_exchange(port::Integer, request::AbstractString)
    sock = Sockets.connect(ip"127.0.0.1", Int(port))
    write(sock, request)
    buf = read(sock)
    close(sock)
    String(buf)
end

@testset "serve" begin
    root = mktempdir()
    @test IgBench.safe_fs_path(root, "/report.json") == joinpath(root, "report.json")
    @test IgBench.safe_fs_path(root, "/../etc/passwd") === nothing
    @test IgBench.safe_fs_path(root, "/%2e%2e/etc/passwd") === nothing
    @test IgBench.url_decode("%2e%2e") == ".."
    write(joinpath(root, "report.json"), "{\"suite\":\"served\"}")
    write(joinpath(root, "report.html"), "<html>stub</html>")
    srv = serve(root; host="127.0.0.1", port=0, wait=false)
    _, p = Sockets.getsockname(srv)
    port = Int(p)
    body = http_exchange(port, "GET /report.json HTTP/1.1\r\nHost: 127.0.0.1\r\n\r\n")
    @test occursin("Access-Control-Allow-Origin: *", body)
    @test occursin("{\"suite\":\"served\"}", body)
    @test occursin("application/json", body)
    index = http_exchange(port, "GET / HTTP/1.1\r\nHost: 127.0.0.1\r\n\r\n")
    @test occursin("stub", index)
    denied = http_exchange(port, "GET /../etc/passwd HTTP/1.1\r\nHost: 127.0.0.1\r\n\r\n")
    @test occursin("403", denied)
    close(srv)
end

@testset "AIRR gold validator" begin
    gp = GermlinePaths(; v = VFA, d = DFA, j = JFA)
    db = IgSim.load_germline(; v = VFA, d = DFA, j = JFA)
    ok = [
        CallRecord("s1", "ACGT", db.v[1].name, db.d[1].name, db.j[1].name),
    ]
    names = germline_allele_names(gp)
    validate_gold_calls!(ok, names, "ok")
    bad = [
        CallRecord("s1", "ACGT", "NOT-IN-DB*01", db.d[1].name, db.j[1].name),
    ]
    @test_throws ErrorException validate_gold_calls!(bad, names, "bad")
    airr_path = joinpath(tempdir(), "igbench_stale.airr.tsv")
    write_airr_calls(airr_path, bad)
    src = AirrSource(; id = "stale", db_label = "fix", path = airr_path,
                     germline = gp, species = "sp")
    @test_throws ErrorException load_panel(AirrPanel(src))
    seq_only = AirrSource(; id = "real", db_label = "fix", path = airr_path,
                          germline = gp, species = "sp", label = "Real",
                          use_gold = false, max_rows = 1)
    data = load_panel(AirrPanel(seq_only))
    @test isnothing(data.gold)
    @test data.meta["has_gold"] == false
    @test data.meta["label"] == "Real"
    @test data.ids == ["s1"]
    @test !isempty(data.sequences[1])
    echo = CallableAnnotator("echo") do seqs, ids, germline
        CallRecord[CallRecord(ids[i], seqs[i], "Va", "", "Ja") for i in eachindex(ids)]
    end
    other = CallableAnnotator("other") do seqs, ids, germline
        CallRecord[CallRecord(ids[i], seqs[i], "Vb", "", "Jb") for i in eachindex(ids)]
    end
    suite = suite_from_manifest(DatasetManifest("real"; sim = SimSource[],
                                                airr = [seq_only]),
                                [echo, other]; timing = TimingSpec(repeats = 0))
    result = run_suite(suite; mode = FullReportMode(), store = nothing)
    @test !any(r -> String(r["ref"]) in (":gold", ":sim", "sim"), result.metrics)
    @test any(r -> r["metric"] == "allele" && r["pred"] == "echo" && r["ref"] == "other",
              result.metrics)
    @test any(r -> r["metric"] == "allele" && r["pred"] == "other" && r["ref"] == "echo",
              result.metrics)
end

@testset "SwiftIGAnnotator missing binary" begin
    a = SwiftIGAnnotator(; bin = "/nonexistent/swiftig_bin_xyz")
    @test_throws ErrorException annotate(a, ["ACGT"], ["1"], GermlinePaths(; v = VFA, d = DFA, j = JFA))
end

@testset "MiXCRAnnotator missing binary / license" begin
    a = MiXCRAnnotator(; bin = "/nonexistent/mixcr_bin_xyz",
                       library = "/nonexistent/lib.json.gz")
    @test_throws ErrorException annotate(a, ["ACGT"], ["1"], GermlinePaths(; v = VFA, d = DFA, j = JFA))
    @test_throws ErrorException MiXCRAnnotator(; library = "")
    @test IgBench.mixcr_library_name("/tmp/rhesus_monkey-IGH.json.gz") == "rhesus_monkey-IGH"
    @test IgBench.mixcr_library_name("rhesus_monkey-IGH") == "rhesus_monkey-IGH"
    parsed = [CallRecord("read.0", "AAAA", "V1", "", "J1", Span(1, 2), EMPTY_SPAN, Span(3, 4),
                         "IGHM*01", Span(5, 6)),
              CallRecord("read.1", "CCCC", "", "", "")]
    remapped = IgBench.remap_mixcr_records(parsed, ["idA", "idB"], ["AAAA", "CCCC"])
    @test remapped[1].sequence_id == "idA"
    @test remapped[1].v_call == "V1"
    @test remapped[1].j_call == "J1"
    @test remapped[1].c_call == "IGHM*01"
    @test remapped[1].c_span == Span(5, 6)
    @test remapped[2].sequence_id == "idB"
    @test remapped[2].v_call == ""
end

@testset "VdjAssignAnnotator" begin
    missing = VdjAssignAnnotator(; bin = "/nonexistent/vdj-assign_xyz")
    @test tool_name(missing) == "vdj-assign"
    @test_throws ErrorException annotate(missing, ["ACGT"], ["1"],
                                         GermlinePaths(; v = VFA, d = DFA, j = JFA))
    @test_throws ErrorException VdjAssignAnnotator(; threads = -1)
    @test_throws ErrorException VdjAssignAnnotator(; extra_args = ["--profile", "r"])
    recipe = tool_recipe(missing;
                         query = "/tmp/query.fasta",
                         out = "/tmp/calls.tsv",
                         germline = GermlinePaths(; v = "/v.fa", d = "/d.fa", j = "/j.fa"))
    @test recipe["threads"] == 8
    timed = recipe["timed"][1]
    @test occursin("--v /v.fa", timed)
    @test occursin("--d /d.fa", timed)
    @test occursin("--j /j.fa", timed)
    @test occursin("--profile truth", timed)
    @test occursin("--threads 8", timed)
    @test occursin("> /tmp/calls.tsv", timed)
    no_d = tool_recipe(VdjAssignAnnotator(; bin = missing.bin, profile = "r", threads = 1);
                       germline = GermlinePaths(; v = "/v.fa", j = "/j.fa"))
    @test occursin("--profile r", no_d["timed"][1])
    @test !occursin("--d", no_d["timed"][1])

    # AIRR columns vdj-assign writes are the ones the scorer reads.
    airr = joinpath(tempdir(), "igbench_vdj_assign_columns.tsv")
    open(airr, "w") do io
        println(io, join((
            "sequence_id", "sequence", "rev_comp",
            "v_call", "v_score", "v_identity", "v_support", "v_cigar",
            "v_sequence_start", "v_sequence_end",
            "d_call", "d_sequence_start", "d_sequence_end",
            "j_call", "j_sequence_start", "j_sequence_end",
        ), '\t'))
        println(io, join((
            "read1", "ACGTACGT", "F",
            "IGHV1-1*01,IGHV1-1*02", "10", "1.0", "", "8=",
            "1", "4",
            "IGHD1-1*01", "5", "6",
            "IGHJ1*01", "7", "8",
        ), '\t'))
    end
    parsed = read_airr_calls(airr)
    aligned = IgBench.align_vdj_records(parsed, ["read1", "missing"], ["ACGTACGT", "TTTT"])
    @test aligned[1].v_call == "IGHV1-1*01,IGHV1-1*02"
    @test aligned[1].v_span == Span(1, 4)
    @test aligned[1].d_span == Span(5, 6)
    @test aligned[1].j_call == "IGHJ1*01"
    @test aligned[1].sequence == "ACGTACGT"
    @test aligned[2].sequence_id == "missing"
    @test aligned[2].v_call == ""
    @test allele_score(aligned[1].v_call, "IGHV1-1*01") ≈ 0.5

    bin = let
        raw = strip(get(ENV, "VDJ_ASSIGN_BIN", ""))
        if !isempty(raw) && isfile(raw)
            raw
        else
            found = Sys.which("vdj-assign")
            if !isnothing(found)
                found
            else
                local_build = joinpath(homedir(), "Downloads", "vdj_assign (1)", "vdj_assign",
                                       "target", "release", "vdj-assign")
                isfile(local_build) ? local_build : ""
            end
        end
    end
    if !isempty(bin)
        vseq = readlines(VFA)[2]
        dseq = readlines(DFA)[2]
        jseq = readlines(JFA)[2]
        query = vseq * "ACGT" * dseq * "TT" * jseq
        tool = VdjAssignAnnotator(; bin, threads = 1, profile = "truth")
        rows, timing = annotate_timed(tool, [query], ["q1"],
                                      GermlinePaths(; v = VFA, d = DFA, j = JFA),
                                      TimingSpec())
        @test length(rows) == 1
        @test rows[1].sequence_id == "q1"
        @test rows[1].sequence == query
        @test !isempty(rows[1].v_call)
        @test timing.tool == "vdj-assign"
        @test timing.n_sequences == 1
        @test timing.wall_s > 0
        @test timing.seq_per_s ≈ 1 / timing.wall_s
    end
end

@testset "IgBLASTAnnotator extension" begin
    if isnothing(Base.locate_package(IgBench.IGBLAST_PKG)) &&
       !IgBench.igblast_extension_ready()
        @test_throws ErrorException IgBLASTAnnotator()
    else
        IgBench.load_igblast_extension!()
        @test IgBench.igblast_extension_ready()
    end
end

@testset "PanelCache freeze" begin
    gp = GermlinePaths(; v = VFA, d = DFA, j = JFA)
    src = SimSource(; id = "cache_toy", db_label = "fix", germline = gp, species = "sp", n = 6, seed = 9)
    panel = SimGoldPanel(src, :all; n = 6)
    cdir = mktempdir()
    cache = PanelCache(cdir)
    d1 = load_panel_cached(panel, cache)
    d2 = load_panel_cached(panel, cache)
    @test d1.sequences == d2.sequences
    @test d1.ids == d2.ids
    @test !isnothing(d1.gold) && d1.gold == d2.gold
    @test d1.meta["has_gold"] == true
end

@testset "PanelCache no-gold AIRR stays agreement-only" begin
    gp = GermlinePaths(; v = VFA, d = DFA, j = JFA)
    airr_path = joinpath(tempdir(), "igbench_nogo_cache.airr.tsv")
    write_airr_calls(airr_path, [
        CallRecord("s1", "ACGT", "Va*01", "Da*01", "Ja*01"),
    ])
    src = AirrSource(; id = "real_cache", db_label = "fix", path = airr_path,
                     germline = gp, species = "sp", label = "Real",
                     use_gold = false, max_rows = 1)
    panel = AirrPanel(src)
    cache = PanelCache(mktempdir())
    d1 = load_panel_cached(panel, cache)
    d2 = load_panel_cached(panel, cache)
    @test isnothing(d1.gold) && isnothing(d2.gold)
    @test d1.meta["has_gold"] == false
    echo = CallableAnnotator("echo") do seqs, ids, germline
        CallRecord[CallRecord(ids[i], seqs[i], "Va", "", "Ja") for i in eachindex(ids)]
    end
    other = CallableAnnotator("other") do seqs, ids, germline
        CallRecord[CallRecord(ids[i], seqs[i], "Vb", "", "Jb") for i in eachindex(ids)]
    end
    suite = suite_from_manifest(DatasetManifest("real_cache"; sim = SimSource[],
                                                airr = [src]),
                                [echo, other]; timing = TimingSpec(repeats = 0))
    result = run_suite(suite; mode = FullReportMode(), store = nothing, cache)
    @test !any(r -> String(r["ref"]) in (":gold", ":sim", "sim"), result.metrics)
end

@testset "drop D ablation" begin
    r = CallRecord("s1", "AAACCCGGGTTT", "V1", "D1", "J1",
                   Span(1, 3), Span(4, 6), Span(7, 12))
    out = drop_d_from_record(r)
    @test out.sequence == "AAAGGGTTT"
    @test out.v_call == "V1" && out.j_call == "J1" && out.d_call == ""
    @test out.v_span == Span(1, 3)
    @test isempty(out.d_span)
    @test out.j_span == Span(4, 9)

    kept = drop_d_from_record(CallRecord("s2", "ACGT", "V", "", "J",
                                        Span(1, 2), EMPTY_SPAN, Span(3, 4)))
    @test kept.sequence == "ACGT" && kept.d_call == "" && kept.j_span == Span(3, 4)

    gold = CallRecord[]
    for i in 1:20
        seq = "VVV" * "DDDD" * "JJ"
        push!(gold, CallRecord("r$i", seq, "V$i", "D$i", "J$i",
                               Span(1, 3), Span(4, 7), Span(8, 9)))
    end
    src_data = PanelData("parent", "sp", GermlinePaths(; v = VFA, d = DFA, j = JFA),
                         String[g.sequence for g in gold], String[g.sequence_id for g in gold],
                         gold, Dict{String,Any}("kind" => "sim"))
    all_dropped = drop_d_from_panel(src_data, 1.0, 1; id = "parent__drop_d=1.0")
    @test all_dropped.meta["d_present_before"] == 20
    @test all_dropped.meta["d_dropped"] == 20
    @test all(rr -> isempty(rr.d_span) && rr.d_call == "", all_dropped.gold)
    @test all(i -> all_dropped.gold[i].v_call == gold[i].v_call, eachindex(gold))
    @test all(i -> length(all_dropped.sequences[i]) == 5, eachindex(gold))
    some = drop_d_from_panel(src_data, 0.9, 1; id = "parent__drop_d=0.9")
    @test 1 <= some.meta["d_dropped"] < 20
    @test some.meta["d_dropped"] + count(rr -> !isempty(rr.d_span), some.gold) == 20

    gp = GermlinePaths(; v = VFA, d = DFA, j = JFA)
    src = SimSource(; id = "drop_toy", db_label = "fix", germline = gp, species = "sp", n = 12, seed = 3)
    parent = SimGoldPanel(src, :all; n = 12)
    panel = DropDPanel(parent; drop_frac = 1.0, seed = 3)
    data = load_panel(panel)
    @test occursin("drop_d=1.0", data.id)
    @test all(rr -> isempty(rr.d_span) && rr.d_call == "", data.gold)
    man = DatasetManifest("drop"; sim = [src], airr = AirrSource[])
    echo = CallableAnnotator("echo") do seqs, ids, germline
        CallRecord[CallRecord(ids[i], seqs[i], "", "", "") for i in eachindex(ids)]
    end
    suite = suite_from_manifest(man, [echo]; drop_d_frac = 0.9,
                                timing = TimingSpec(warmup = 0, repeats = 0))
    @test length(suite.panels) == 2
    @test occursin("drop_d=0.9", suite.panels[2].id)
end

@testset "reuse_predictions" begin
    gp = GermlinePaths(; v = VFA, d = DFA, j = JFA)
    src = SimSource(; id = "reuse_toy", db_label = "fix", germline = gp, species = "sp", n = 4, seed = 4)
    panel = SimGoldPanel(src, :all; n = 4)
    data = load_panel(panel)
    outdir = mktempdir()
    store = DirectoryRunStore(outdir)
    first_tool = FakeAnnotator("once"; gold = data.gold)
    suite1 = BenchSuite("reuse"; panels = [panel], tools = [first_tool],
                        compares = [CompareSpec("once", ":gold")],
                        timing = TimingSpec(warmup = 0, repeats = 1))
    r1 = run_suite(suite1; mode = FullReportMode(), store)
    @test any(row -> row["metric"] == "allele" && row["v"] == 1.0, r1.metrics)
    boom = CallableAnnotator("once") do seqs, ids, germline
        error("should not annotate when reusing")
    end
    suite2 = BenchSuite("reuse"; panels = [panel], tools = [boom],
                        compares = [CompareSpec("once", ":gold")],
                        timing = TimingSpec(warmup = 0, repeats = 1))
    r2 = run_suite(suite2; mode = FullReportMode(), store, reuse_predictions = true)
    @test any(row -> row["metric"] == "allele" && row["v"] == 1.0, r2.metrics)
    @test any(row -> row["tool"] == "once" && haskey(row, "wall_s"), r2.timing)
end

@testset "span gallery alignments" begin
    q, s, mid = semiglobal_align("ACGT", "TTACGTTT")
    @test s == "TTACGTTT"
    @test q == "--ACGT--"
    @test mid == "  ||||  "

    q2, s2, mid2 = semiglobal_align("ACGT", "AGGT")
    @test ncodeunits(q2) == ncodeunits(s2) == ncodeunits(mid2)
    @test count(==('|'), mid2) == 3

    oq, os, omid = overlap_align("ACGTAAAA", "TTACGT")
    @test replace(oq, "-" => "") == "ACGTAAAA"
    @test replace(os, "-" => "") == "TTACGT"
    @test ncodeunits(oq) == ncodeunits(os) == ncodeunits(omid)
    @test count(==('|'), omid) >= 4

    oq2, os2, _ = overlap_align("AAAACGT", "ACGT")
    @test replace(oq2, "-" => "") == "AAAACGT"
    @test replace(os2, "-" => "") == "ACGT"

    proj = IgBench.project_query_stop("ACGTAAAA", 4)
    @test proj == "ACGT----"

    gp = GermlinePaths(; v = VFA, d = DFA, j = JFA)
    vseq = "ACGTACGTACGTAAAA"
    gold = CallRecord[CallRecord("s1", vseq, "IGHV1-1*01", "IGHD1-1*01", "IGHJ1*01",
                                 Span(1, 8), Span(9, 10), Span(11, 12))]
    igb = CallRecord[CallRecord("s1", vseq, "IGHV1-1*01", "IGHD1-1*01", "IGHJ1*01",
                                Span(2, 8), Span(9, 10), Span(11, 12))]
    swig = CallRecord[CallRecord("s1", vseq, "IGHV1-1*01", "IGHD1-1*01", "IGHJ1*01",
                                 Span(1, 10), Span(9, 10), Span(11, 12))]
    idx = IgBench.germline_sequence_index(gp)
    rng = MersenneTwister(1)
    preds = Dict{String,Vector{CallRecord}}("igblast" => igb, "swig" => swig)
    cell = span_gallery_cell(preds, gold, idx, "p", "igblast", Val(:v), Val(:start);
                             n_sample = 10, rng, tool_order = ["igblast", "swig"])
    @test cell["kind"] == "start"
    @test cell["locus"] == "v"
    @test cell["n_disagree"] == 1
    @test cell["rate"] == 1.0
    @test cell["unique_rate"] == 1.0
    @test cell["shared_rate"] == 0.0
    @test length(cell["samples"]) == 1
    samp = cell["samples"][1]
    @test samp["share"] == "unique"
    @test haskey(cell["offsets"], "igblast")
    @test haskey(cell["offsets"]["igblast"], "start")
    @test cell["offsets"]["igblast"]["start"]["n"] == 1
    @test samp["delta_start"] == 1
    rows = samp["msa"]["rows"]
    ids = [r["id"] for r in rows]
    @test ids == ["query", "germline", "sim", "igblast", "swig"]
    w = samp["msa"]["width"]
    @test all(r -> ncodeunits(r["seq"]) == w, rows)
    @test replace(rows[1]["seq"], "-" => "") == vseq
    @test replace(rows[2]["seq"], "-" => "") == idx["IGHV1-1*01"]
    gold_row = rows[3]
    igb_row = rows[4]
    swig_row = rows[5]
    @test gold_row["end"] == 8
    @test igb_row["end"] == 8
    @test swig_row["end"] == 10
    @test gold_row["start"] == 1
    @test igb_row["start"] == 2
    @test swig_row["start"] == 1
    @test replace(gold_row["seq"], "-" => "") == vseq[1:8]
    @test replace(igb_row["seq"], "-" => "") == vseq[2:8]
    @test replace(swig_row["seq"], "-" => "") == vseq[1:10]
    @test count(==('-'), igb_row["seq"]) > count(==('-'), gold_row["seq"])
    @test count(==('-'), swig_row["seq"]) < count(==('-'), gold_row["seq"])

    both = CallRecord[CallRecord("s1", vseq, "IGHV1-1*01", "IGHD1-1*01", "IGHJ1*01",
                                 Span(2, 8), Span(9, 10), Span(11, 12))]
    same_wrong = Dict{String,Vector{CallRecord}}("igblast" => both, "swig" => both)
    cell2 = span_gallery_cell(same_wrong, gold, idx, "p", "igblast", Val(:v), Val(:start);
                              n_sample = 10, rng = MersenneTwister(1),
                              tool_order = ["igblast", "swig"])
    @test cell2["shared_rate"] == 1.0
    @test cell2["unique_rate"] == 0.0
    @test cell2["samples"][1]["share"] == "shared"

    cells = span_gallery(igb, gold, gp, "p", "tool"; n_sample = 10, rng = MersenneTwister(2))
    @test length(cells) == 9
    @test any(c -> c["kind"] == "end" && c["locus"] == "v" && c["n_disagree"] == 0, cells)

    joint = span_gallery(preds, gold, gp, "p"; n_sample = 10, rng = MersenneTwister(3),
                         tool_order = ["igblast", "swig"])
    @test length(joint) == 6
    @test !any(c -> c["kind"] == "iou", joint)
    start_cell = only(filter(c -> c["locus"] == "v" && c["kind"] == "start", joint))
    @test !haskey(start_cell, "pred")
    @test haskey(start_cell, "tools")
    @test haskey(start_cell["tools"], "igblast")
    @test haskey(start_cell["tools"], "swig")
    @test start_cell["tools"]["igblast"]["n_disagree"] == 1
    @test start_cell["tools"]["swig"]["n_disagree"] == 0
    @test haskey(start_cell["offsets"], "igblast")
    @test haskey(start_cell["offsets"], "swig")
    @test haskey(start_cell, "closer")
    @test start_cell["closer"]["tools"] == ["igblast", "swig"]
    @test start_cell["closer"]["exact"][1] == 0.0
    @test start_cell["closer"]["exact"][2] == 1.0
    @test start_cell["closer"]["win"][1][2] == 0.0
    @test start_cell["closer"]["win"][2][1] == 1.0
    @test start_cell["closer"]["tie"][1][2] == 0.0
    swig_better = only(filter(c -> c["winner"] == "swig" && c["loser"] == "igblast",
                              start_cell["contrasts"]))
    @test swig_better["n"] == 1
    @test swig_better["n_exact"] == 1
    @test swig_better["n_closer_wrong"] == 0
    @test !isempty(swig_better["samples"])
    @test swig_better["samples"][1]["share"] == "winner_exact"
    @test occursin("Δstart", swig_better["peak"])
    @test haskey(swig_better, "offsets")
    @test haskey(swig_better, "bin_packs")
    @test swig_better["peak_tool"] == "igblast"
    @test swig_better["peak_bin"] == "1"
    @test length(swig_better["loser_reads"]) == 1
    lr = swig_better["loser_reads"][1]
    @test lr["sequence_id"] == "s1"
    @test lr["sequence"] == vseq
    @test lr["delta"] == 1
    @test lr["winner_delta"] == 0
    @test lr["gold_span"] == [1, 8]
    @test lr["pred_span"] == [2, 8]
    @test any(p -> p["tool"] == "igblast" && String(p["bin"]) == "1" && !isempty(p["samples"]),
              swig_better["bin_packs"])
    @test any(p -> p["tool"] == "swig" && String(p["bin"]) == "0", swig_better["bin_packs"])
    @test sort(collect(keys(swig_better["offsets"]))) == ["igblast", "swig"]
    @test swig_better["offsets"]["swig"]["start"]["zeros"] == 1
    @test swig_better["offsets"]["igblast"]["start"]["zeros"] == 0
    @test swig_better["offsets"]["igblast"]["start"]["n"] == 1
    jids = [r["id"] for r in swig_better["samples"][1]["msa"]["rows"]]
    @test jids == ["query", "germline", "sim", "igblast", "swig"]

    end_cell = only(filter(c -> c["locus"] == "v" && c["kind"] == "end", joint))
    igb_better = only(filter(c -> c["winner"] == "igblast" && c["loser"] == "swig",
                             end_cell["contrasts"]))
    @test igb_better["n"] == 1
    @test igb_better["n_exact"] == 1
    @test !isempty(igb_better["samples"])
    @test occursin("Δend", igb_better["peak"])
    @test length(igb_better["loser_reads"]) == 1
    @test igb_better["loser_reads"][1]["delta"] == 2
    @test igb_better["loser_reads"][1]["winner_delta"] == 0

    other = CallRecord[CallRecord("s1", vseq, "IGHV1-1*01", "IGHD1-1*01", "IGHJ1*01",
                                  Span(3, 8), Span(9, 10), Span(11, 12))]
    preds3 = Dict{String,Vector{CallRecord}}("igblast" => igb, "swig" => swig, "other" => other)
    joint3 = span_gallery(preds3, gold, gp, "p"; n_sample = 10, rng = MersenneTwister(5),
                          tool_order = ["igblast", "swig", "other"])
    start3 = only(filter(c -> c["locus"] == "v" && c["kind"] == "start", joint3))
    @test haskey(start3["offsets"], "other")
    swig_vs_igb = only(filter(c -> c["winner"] == "swig" && c["loser"] == "igblast",
                              start3["contrasts"]))
    @test sort(collect(keys(swig_vs_igb["offsets"]))) == ["igblast", "swig"]
    @test all(p -> p["tool"] == "igblast" || p["tool"] == "swig", swig_vs_igb["bin_packs"])

    joint_shared = span_gallery(same_wrong, gold, gp, "p"; n_sample = 10,
                                rng = MersenneTwister(4), tool_order = ["igblast", "swig"])
    sh_start = only(filter(c -> c["locus"] == "v" && c["kind"] == "start", joint_shared))
    @test sh_start["closer"]["tie"][1][2] == 1.0
    @test sh_start["closer"]["win"][1][2] == 0.0
    @test sh_start["closer"]["win"][2][1] == 0.0
    @test all(c -> c["n"] == 0, sh_start["contrasts"])
    @test all(c -> isempty(c["loser_reads"]), sh_start["contrasts"])

    lean = span_gallery(preds, gold, gp, "p"; n_sample = 0, store_samples = false,
                        rng = MersenneTwister(6), tool_order = ["igblast", "swig"])
    lean_start = only(filter(c -> c["locus"] == "v" && c["kind"] == "start", lean))
    @test lean_start["closer"]["win"][2][1] == 1.0
    @test all(c -> isempty(c["samples"]) && isempty(c["loser_reads"]), lean_start["contrasts"])
end

@testset "constant region" begin
    @test IgBench.constant_record_kind("IGH", "CH1") === :exon
    @test IgBench.constant_record_kind("IGH", "CH3-CHS") === :exon
    @test IgBench.constant_record_kind("IGH", "H-CH2") === :exon
    @test IgBench.constant_record_kind("IGH", "M1") === :skip
    @test IgBench.constant_record_kind("IGH", "M") === :skip
    @test IgBench.constant_record_kind("IGH", "C-REGION") === :direct
    @test IgBench.constant_allele_name("IGHD*01") == "IGH-D*01"
    @test IgBench.constant_allele_name("IGHG2*08") == "IGHG2*08"

    path = joinpath(tempdir(), "igbench_ighc.fasta")
    open(path, "w") do io
        println(io, ">x|IGHG2*01|Macaca mulatta|F|CH1|1..6|6 nt|1")
        println(io, "GCCTCC")
        println(io, ">x|IGHG2*01|Macaca mulatta|F|M1|7..10|4 nt|1")
        println(io, "AAAA")
        println(io, ">x|IGHG2*01|Macaca mulatta|F|CH2|11..14|4 nt|1")
        println(io, "TTTT")
        println(io, ">x|IGHM*01|Macaca mulatta|F|CH1|1..4|4 nt|1")
        println(io, "GGGA")
        println(io, ">x|IGHG2*01|Macaca mulatta|F|CH1|1..8|8 nt|1")
        println(io, "GCCTCCAC")
    end
    alleles = load_constant_alleles(path)
    by = Dict(a.name => a.sequence for a in alleles)
    @test by["IGHG2*01"] == "GCCTCCACTTTT"  # longer CH1, membrane dropped, CH2 kept
    @test by["IGHM*01"] == "GGGA"
    @test !occursin("__c=", SimGoldPanel(
        SimSource(; id = "toy", germline = GermlinePaths(; v = VFA, d = DFA, j = JFA),
                  species = "toy", n = 2, seed = 1), :all).id)

    lib = ConstantLibrary(alleles; include_c = 1.0, whole_flank = 1.0, instrument_p = 0.0)
    seq = "AAAA" * "GGGG" * "TTTTTT"
    placed = place_constant(seq, Span(5, 8), lib, MersenneTwister(1))
    @test placed.allele in ("IGHG2*01", "IGHM*01")
    allele = by[placed.allele]
    n_c = min(6, length(allele))
    @test placed.sequence == "AAAAGGGG" * allele[1:n_c] * "TTTTTT"[n_c + 1:end]
    @test placed.span == Span(9, 8 + n_c)
    @test 1 <= n_c <= 6

    absent = place_constant(seq, Span(5, 8),
                            ConstantLibrary(alleles; include_c = 0.0), MersenneTwister(1))
    @test absent.sequence == seq
    @test isempty(absent.span)
    @test absent.allele == ""

    short_lib = ConstantLibrary([ConstantAllele("IGHG2*08", "C"^40)];
                                include_c = 1.0, whole_flank = 0.0, instrument_p = 0.0)
    lengths = Int[]
    rng = MersenneTwister(2)
    for _ in 1:400
        hit = place_constant(seq, Span(5, 8), short_lib, rng)
        push!(lengths, length(hit.span))
    end
    @test minimum(lengths) <= 2          # a short tract is not discarded
    @test maximum(lengths) == 6          # and the flank can be filled
    @test any(l -> 0 < l < 6, lengths)

    src = SimSource(; id = "toy_c", db_label = "fix",
                    germline = GermlinePaths(; v = VFA, d = DFA, j = JFA),
                    species = "toy", n = 12, seed = 3, constant = lib)
    panel = SimGoldPanel(src, :all)
    @test endswith(panel.id, "__c=2")
    data = load_panel(panel)
    @test data.meta["constant_alleles"] == 2
    @test data.meta["c_whole_flank"] == 1.0
    n_with_c = count(g -> !isempty(g.c_span), data.gold)
    @test n_with_c == 12
    for (i, g) in enumerate(data.gold)
        @test g.sequence == data.sequences[i]
        @test g.c_span.start == g.j_span.stop + 1
        @test g.sequence[g.c_span.start:g.c_span.stop] == by[g.c_call][1:length(g.c_span)]
    end
end

function genairr_python_ok()
    py = IgBench.default_genairr_python()
    script = IgBench.default_genairr_script()
    isfile(script) || return false
    try
        success(`$py -c "import GenAIRR"`)
    catch
        false
    end
end

if genairr_python_ok()
    @testset "GenAIRRPanel" begin
        gdir = mktempdir()
        src = GenAIRRSource(; id = "ga_toy", config = "rhesus_igh",
                            germline_dir = gdir, n = 6, seed = 2,
                            shm_rate = GENAIRR_SHM_IGM, indel_p = 0.0,
                            label = "IgM")
        panel = GenAIRRPanel(src)
        @test occursin("assign=genairr_rhesus_igh", panel.id)
        @test occursin("sim=all", panel.id)
        data = load_panel(panel)
        @test length(data.sequences) == 6
        @test !isnothing(data.gold)
        @test data.meta["kind"] == "genairr"
        @test data.meta["label"] == "IgM"
        @test isfile(data.germline.v) && isfile(data.germline.j)
        @test all(g -> !isempty(g.v_span), data.gold)
        @test all(g -> !isempty(g.j_span), data.gold)
        names = germline_allele_names(data.germline)
        for g in data.gold
            for tok in parse_allele_calls(g.v_call)
                @test tok in names
            end
        end
        man = DatasetManifest("ga"; genairr = [src], sim = SimSource[], airr = AirrSource[])
        @test length(suite_from_manifest(man, AbstractAnnotator[]).panels) == 1
        cache = PanelCache(mktempdir())
        paths = IgBench.cache_paths(cache, panel.id)
        mkpath(cache.root)
        write_airr_calls(paths.airr, data.gold)
        open(paths.meta, "w") do io
            JSON.print(io, data.meta, 2)
        end
        tool = FakeAnnotator("perfect"; gold = data.gold)
        suite = BenchSuite("ga";
                           panels = [panel],
                           tools = [tool],
                           compares = [CompareSpec("perfect", "sim")],
                           timing = TimingSpec(warmup = 0, repeats = 0))
        result = run_suite(suite; mode = FullReportMode(timing_warmup = 0, timing_repeats = 0),
                           store = DirectoryRunStore(mktempdir()), cache)
        @test any(r -> r["metric"] == "allele" && r["v"] == 1.0, result.metrics)
    end
else
    @info "Skipping GenAIRRPanel tests (python GenAIRR not importable)"
end
