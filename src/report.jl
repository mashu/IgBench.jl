# report.jl — Human-readable summary.md for full reports.

function summary_cell(x)
    x isa Real || return "—"
    v = Float64(x)
    isnan(v) ? "—" : string(round(v; digits = 4))
end

function format_summary(suite_name::AbstractString,
                        metrics::AbstractVector,
                        timing::AbstractVector)
    io = IOBuffer()
    println(io, "# IgBench report: ", suite_name)
    println(io)
    println(io, "## Metrics (V/D/J/C)")
    println(io)
    println(io, "| panel | pred | ref | metric | V | D | J | C | n |")
    println(io, "|---|---|---|---:|---:|---:|---:|---:|---:|")
    for r in metrics
        startswith(String(r["metric"]), "region_") && continue
        println(io, "| ", r["panel"], " | ", r["pred"], " | ", r["ref"], " | ",
                r["metric"], " | ", summary_cell(get(r, "v", NaN)), " | ",
                summary_cell(get(r, "d", NaN)), " | ",
                summary_cell(get(r, "j", NaN)), " | ",
                summary_cell(get(r, "c", NaN)), " | ", r["n"], " |")
    end
    region_rows = [r for r in metrics if startswith(String(r["metric"]), "region_")]
    if !isempty(region_rows)
        println(io)
        println(io, "## FWR/CDR region metrics (vs tool reference)")
        println(io)
        println(io, "| panel | pred | ref | metric | FWR1 | CDR1 | FWR2 | CDR2 | FWR3 | CDR3 | FWR4 | n |")
        println(io, "|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
        for r in region_rows
            println(io, "| ", r["panel"], " | ", r["pred"], " | ", r["ref"], " | ",
                    r["metric"], " | ",
                    summary_cell(get(r, "fwr1", NaN)), " | ",
                    summary_cell(get(r, "cdr1", NaN)), " | ",
                    summary_cell(get(r, "fwr2", NaN)), " | ",
                    summary_cell(get(r, "cdr2", NaN)), " | ",
                    summary_cell(get(r, "fwr3", NaN)), " | ",
                    summary_cell(get(r, "cdr3", NaN)), " | ",
                    summary_cell(get(r, "fwr4", NaN)), " | ", r["n"], " |")
        end
    end
    println(io)
    println(io, "## Timing")
    println(io)
    println(io, "| panel | tool | wall_s | n | seq/s |")
    println(io, "|---|---|---:|---:|---:|")
    for t in timing
        wall = Float64(t["wall_s"])
        sps = t["seq_per_s"]
        wall_s = isnan(wall) ? "—" : string(round(wall; digits = 3))
        sps_s = isnan(Float64(sps)) ? "—" : string(round(Float64(sps); digits = 1))
        println(io, "| ", t["panel"], " | ", t["tool"], " | ", wall_s, " | ",
                t["n_sequences"], " | ", sps_s, " |")
    end
    String(take!(io))
end
