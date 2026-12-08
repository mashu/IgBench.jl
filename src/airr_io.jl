# airr_io.jl — Read / write AIRR rearrangement TSV (plain or .gz).

using CodecZlib: GzipDecompressorStream, GzipCompressorStream

const REGION_AIRR_COLUMNS = (
    "fwr1_start", "fwr1_end",
    "cdr1_start", "cdr1_end",
    "fwr2_start", "fwr2_end",
    "cdr2_start", "cdr2_end",
    "fwr3_start", "fwr3_end",
    "cdr3_start", "cdr3_end",
    "fwr4_start", "fwr4_end",
)

const AIRR_COLUMNS = (
    "sequence_id", "sequence",
    "v_call", "d_call", "j_call",
    "v_sequence_start", "v_sequence_end",
    "d_sequence_start", "d_sequence_end",
    "j_sequence_start", "j_sequence_end",
    "c_call", "c_sequence_start", "c_sequence_end",
    REGION_AIRR_COLUMNS...,
)

function airr_region_span(col::Dict, cols, name::AbstractString)
    s = get(col, "$(name)_start", 0)
    e = get(col, "$(name)_end", 0)
    (s == 0 || e == 0) && return EMPTY_SPAN
    airr_span_field(cols[s], cols[e])
end

"""Locate `sub` on `seq` as a 1-based inclusive span (first match)."""
function span_from_subsequence(seq::AbstractString, sub::AbstractString)
    isempty(sub) && return EMPTY_SPAN
    r = findfirst(sub, seq)
    isnothing(r) && return EMPTY_SPAN
    Span(first(r), last(r))
end

function airr_region_sequence(col::Dict, cols, name::AbstractString)
    i = get(col, String(name), 0)
    i == 0 && return ""
    s = cols[i]
    (s == "NA" || s == ".") ? "" : s
end

function resolve_region_span(col::Dict, cols, seq::AbstractString, name::AbstractString)
    sp = airr_region_span(col, cols, name)
    !isempty(sp) && return sp
    # MiXCR (and some exporters) emit region NT without start/end — recover coords.
    span_from_subsequence(seq, airr_region_sequence(col, cols, name))
end

function read_region_spans(col::Dict, cols, seq::AbstractString)
    RegionSpans(
        resolve_region_span(col, cols, seq, "fwr1"),
        resolve_region_span(col, cols, seq, "cdr1"),
        resolve_region_span(col, cols, seq, "fwr2"),
        resolve_region_span(col, cols, seq, "cdr2"),
        resolve_region_span(col, cols, seq, "fwr3"),
        resolve_region_span(col, cols, seq, "cdr3"),
        resolve_region_span(col, cols, seq, "fwr4"),
    )
end

function region_airr_values(r::RegionSpans)
    (span_start_str(r.fwr1), span_end_str(r.fwr1),
     span_start_str(r.cdr1), span_end_str(r.cdr1),
     span_start_str(r.fwr2), span_end_str(r.fwr2),
     span_start_str(r.cdr2), span_end_str(r.cdr2),
     span_start_str(r.fwr3), span_end_str(r.fwr3),
     span_start_str(r.cdr3), span_end_str(r.cdr3),
     span_start_str(r.fwr4), span_end_str(r.fwr4))
end

function open_airr_read(path::AbstractString)
    endswith(lowercase(path), ".gz") ?
        GzipDecompressorStream(open(path)) : open(path)
end

function open_airr_read(f::Function, path::AbstractString)
    io = open_airr_read(path)
    result = f(io)
    close(io)
    result
end

function open_airr_write(path::AbstractString)
    endswith(lowercase(path), ".gz") ?
        GzipCompressorStream(open(path, "w")) : open(path, "w")
end

function open_airr_write(f::Function, path::AbstractString)
    io = open_airr_write(path)
    result = f(io)
    close(io)
    result
end

function airr_span_field(start_s, end_s)
    (isempty(start_s) || isempty(end_s) || start_s == "NA" || end_s == "NA") &&
        return EMPTY_SPAN
    s = tryparse(Int, start_s)
    e = tryparse(Int, end_s)
    (isnothing(s) || isnothing(e) || e < s) && return EMPTY_SPAN
    Span(s, e)
end

span_start_str(s::Span) = isempty(s) ? "" : string(s.start)
span_end_str(s::Span) = isempty(s) ? "" : string(s.stop)
span_stop_str(s::Span) = span_end_str(s)

"""True for FASTA paths (optionally `.gz`)."""
function is_fasta_path(path::AbstractString)
    name = lowercase(String(path))
    endswith(name, ".fasta") || endswith(name, ".fa") ||
        endswith(name, ".fasta.gz") || endswith(name, ".fa.gz") ||
        endswith(name, ".fna") || endswith(name, ".fna.gz")
end

"""
    read_fasta_calls(path; max_rows) -> Vector{CallRecord}

Stream FASTA / FASTA.gz into sequence-only [`CallRecord`](@ref)s (empty V/D/J).
"""
function read_fasta_calls(path::AbstractString;
                          max_rows::Union{Nothing,Integer} = nothing)
    records = CallRecord[]
    limit = isnothing(max_rows) ? typemax(Int) : Int(max_rows)
    open_airr_read(path) do io
        id = ""
        buf = IOBuffer()
        function flush!()
            isempty(id) && return
            seq = String(take!(buf))
            isempty(seq) && return
            length(records) < limit || return
            push!(records, CallRecord(id, seq, "", "", ""))
        end
        for line in eachline(io)
            length(records) >= limit && break
            if startswith(line, '>')
                flush!()
                length(records) >= limit && break
                parts = split(lstrip(line[2:end]))
                id = isempty(parts) ? "" : String(parts[1])
                take!(buf)
            else
                write(buf, strip(line))
            end
        end
        length(records) < limit && flush!()
    end
    records
end

"""
    read_calls(path; max_rows, skip_nonproductive) -> Vector{CallRecord}

AIRR TSV or FASTA (plain / `.gz`), chosen by path extension.
"""
function read_calls(path::AbstractString;
                    max_rows::Union{Nothing,Integer} = nothing,
                    skip_nonproductive::Bool = false)
    if is_fasta_path(path)
        return read_fasta_calls(path; max_rows)
    end
    read_airr_calls(path; max_rows, skip_nonproductive)
end

"""
    read_airr_calls(path; max_rows, skip_nonproductive) -> Vector{CallRecord}

Stream an AIRR TSV (optionally `.gz`).
"""
function read_airr_calls(path::AbstractString;
                         max_rows::Union{Nothing,Integer} = nothing,
                         skip_nonproductive::Bool = false)
    records = CallRecord[]
    open_airr_read(path) do io
        header = split(readline(io), '\t')
        col = Dict(h => i for (i, h) in enumerate(header))
        for r in ("sequence_id", "sequence")
            haskey(col, r) || error("AIRR file missing column '$r' in $path")
        end
        has_v = haskey(col, "v_call")
        has_d = haskey(col, "d_call")
        has_j = haskey(col, "j_call")
        has_prod = haskey(col, "productive")
        vs = get(col, "v_sequence_start", 0)
        ve = get(col, "v_sequence_end", 0)
        ds = get(col, "d_sequence_start", 0)
        de = get(col, "d_sequence_end", 0)
        js = get(col, "j_sequence_start", 0)
        je = get(col, "j_sequence_end", 0)
        has_c = haskey(col, "c_call")
        cs = get(col, "c_sequence_start", 0)
        ce = get(col, "c_sequence_end", 0)
        for line in eachline(io)
            isempty(strip(line)) && continue
            cols = split(line, '\t'; limit = length(header))
            length(cols) < length(header) && continue
            getc(name) = cols[col[name]]
            if has_prod && skip_nonproductive
                p = lowercase(getc("productive"))
                p in ("t", "true", "1", "yes") || continue
            end
            seq = getc("sequence")
            isempty(seq) && continue
            d_call = has_d ? getc("d_call") : ""
            d_call = (d_call == "NA") ? "" : d_call
            rec = CallRecord(
                getc("sequence_id"),
                seq,
                has_v ? getc("v_call") : "",
                d_call,
                has_j ? getc("j_call") : "",
                (vs == 0 || ve == 0) ? EMPTY_SPAN : airr_span_field(cols[vs], cols[ve]),
                (ds == 0 || de == 0) ? EMPTY_SPAN : airr_span_field(cols[ds], cols[de]),
                (js == 0 || je == 0) ? EMPTY_SPAN : airr_span_field(cols[js], cols[je]),
                has_c && !(getc("c_call") in ("", "NA", ".")) ? getc("c_call") : "",
                (cs == 0 || ce == 0) ? EMPTY_SPAN : airr_span_field(cols[cs], cols[ce]),
                read_region_spans(col, cols, seq),
            )
            push!(records, rec)
            !isnothing(max_rows) && length(records) >= Int(max_rows) && break
        end
    end
    records
end

function fasta_span_tag(name::AbstractString, s::Span)
    isempty(s) ? "" : " $name=$(s.start)-$(s.stop)"
end

"""Write `CallRecord` rows as FASTA; gold calls and spans go in the header."""
function write_fasta_calls(path::AbstractString, rows::AbstractVector{CallRecord})
    open(path, "w") do io
        for r in rows
            print(io, '>', r.sequence_id)
            !isempty(r.v_call) && print(io, " v_call=", r.v_call)
            !isempty(r.d_call) && print(io, " d_call=", r.d_call)
            !isempty(r.j_call) && print(io, " j_call=", r.j_call)
            !isempty(r.c_call) && print(io, " c_call=", r.c_call)
            print(io, fasta_span_tag("v_span", r.v_span),
                      fasta_span_tag("d_span", r.d_span),
                      fasta_span_tag("j_span", r.j_span),
                      fasta_span_tag("c_span", r.c_span))
            for name in REGION_NAMES
                print(io, fasta_span_tag(String(name), region_span(r, name)))
            end
            print(io, '\n', r.sequence, '\n')
        end
    end
    path
end

"""Write `CallRecord` rows as AIRR TSV (`.gz` if path ends with `.gz`)."""
function write_airr_calls(path::AbstractString, rows::AbstractVector{CallRecord})
    open_airr_write(path) do io
        println(io, join(AIRR_COLUMNS, '\t'))
        for r in rows
            println(io, join((
                r.sequence_id, r.sequence,
                r.v_call, r.d_call, r.j_call,
                span_start_str(r.v_span), span_end_str(r.v_span),
                span_start_str(r.d_span), span_end_str(r.d_span),
                span_start_str(r.j_span), span_end_str(r.j_span),
                r.c_call, span_start_str(r.c_span), span_end_str(r.c_span),
                region_airr_values(r.regions)...,
            ), '\t'))
        end
    end
    path
end

const JOINED_CALL_FIELDS = (
    "v_call", "d_call", "j_call",
    "v_sequence_start", "v_sequence_end",
    "d_sequence_start", "d_sequence_end",
    "j_sequence_start", "j_sequence_end",
    "c_call", "c_sequence_start", "c_sequence_end",
    REGION_AIRR_COLUMNS...,
)

function source_call_values(r::CallRecord)
    (r.v_call, r.d_call, r.j_call,
     span_start_str(r.v_span), span_end_str(r.v_span),
     span_start_str(r.d_span), span_end_str(r.d_span),
     span_start_str(r.j_span), span_end_str(r.j_span),
     r.c_call, span_start_str(r.c_span), span_end_str(r.c_span),
     region_airr_values(r.regions)...)
end

function joined_call_headers(sources::AbstractVector{<:AbstractString})
    cols = String["panel", "sequence_id", "sequence"]
    for src in sources
        for f in JOINED_CALL_FIELDS
            push!(cols, src * "_" * f)
        end
    end
    cols
end

"""
    write_joined_calls(path, gold, named_preds; panel="")
    write_joined_calls(path, parts)

One row per gold read. Columns: `panel`, `sequence_id`, `sequence`, then
`sim_*` calls/spans, then one `<tool>_*` block per prediction (calls +
`sequence_start`/`end` for V/D/J). `.gz` if `path` ends with `.gz`.

`named_preds` is an ordered vector of `tool_name => rows`. `parts` is a
vector of `(panel, gold, named_preds)` tuples (same tool order on every panel).
"""
function write_joined_calls(path::AbstractString,
                            gold::AbstractVector{CallRecord},
                            named_preds::AbstractVector{<:Pair};
                            panel::AbstractString = "")
    write_joined_calls(path, [(String(panel), gold, named_preds)])
end

function write_joined_calls(path::AbstractString, parts::AbstractVector)
    isempty(parts) && error("write_joined_calls needs at least one panel")
    _, _, first_preds = first(parts)
    tools = String[String(p.first) for p in first_preds]
    sources = vcat("sim", tools)
    open_airr_write(path) do io
        println(io, join(joined_call_headers(sources), '\t'))
        for part in parts
            panel, gold, named_preds = part
            these = String[String(p.first) for p in named_preds]
            these == tools ||
                error("write_joined_calls: tool names must match across panels")
            indexes = [Dict{String,CallRecord}(r.sequence_id => r for r in p.second)
                       for p in named_preds]
            for g in gold
                row = String[String(panel), g.sequence_id, g.sequence]
                append!(row, source_call_values(g))
                for i in eachindex(tools)
                    idx = indexes[i]
                    haskey(idx, g.sequence_id) ||
                        error("tool $(tools[i]) missing sequence_id $(g.sequence_id)")
                    append!(row, source_call_values(idx[g.sequence_id]))
                end
                println(io, join(row, '\t'))
            end
        end
    end
    path
end
