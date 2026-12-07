# match.jl — Allele scoring and span geometry (AIRR multi-call aware).
#
# Canonical tool-vs-gold allele score ([`AlleleAccuracy`](@ref) / [`allele_score`](@ref)):
# 1. Empty / missing / `NA` / `.` on **both** sides → `1` (correct no-call).
# 2. Empty gold + non-empty **pred** → `0` (false positive).
# 3. Non-empty gold + empty **pred** → `0` (false negative).
# 4. Else split on commas only (slash is part of an IMGT dual name) into
#    sets; score = Jaccard `|P ∩ G| / |P ∪ G|` (order-independent, in `[0,1]`).
#    So `X,Y` vs `X,Y` → `1`, `X,Y` vs `X` → `0.5`, `X` vs `X,Y` → `0.5`.
# Every read is in the denominator (empty gold is not skipped).

"""True for blank, `NA`, or `.` call fields."""
function call_field_empty(field::AbstractString)
    s = strip(String(field))
    isempty(s) || s == "NA" || s == "."
end

call_field_empty(::Missing) = true

"""
Split IgBLAST-style multi-calls on commas only.

Slash is part of one allele identifier (e.g. `IGHV3-23*01/IGHV3-23D*01`).
"""
function parse_allele_calls(field::AbstractString)
    s = strip(String(field))
    (isempty(s) || s == "NA" || s == ".") && return String[]
    out = String[]
    for p in split(s, ',')
        t = String(strip(p))
        isempty(t) || push!(out, t)
    end
    unique!(out)
    out
end

parse_allele_calls(::Missing) = String[]

"""Strip personalized `_S####` suffixes (analysis helper; not used in allele score)."""
normalize_allele(call::AbstractString) = replace(String(strip(call)), r"_S\d+$" => "")

"""Gene locus before `*` (after `_S*` strip). Analysis helper; not a bench metric."""
function allele_gene(call::AbstractString)
    s = normalize_allele(call)
    i = findfirst('*', s)
    isnothing(i) ? s : s[1:prevind(s, i)]
end

"""
First AIRR allele call (comma-separated list).

Splits on `,` only so IMGT dual names that contain `/` stay intact.
"""
function primary_allele_call(field::AbstractString)
    call_field_empty(field) && return ""
    s = strip(String(field))
    c = findfirst(',', s)
    c === nothing && return s
    String(strip(SubString(s, 1, prevind(s, c))))
end

primary_allele_call(::Missing) = ""

"""
Allele score in `[0, 1]` (Jaccard on comma-split allele sets).

Both empty → `1`. Empty gold + pred call → `0`. Empty pred + gold call → `0`.
Otherwise split on commas only (slash stays inside one IMGT dual name) and
return `|P ∩ G| / |P ∪ G|`. Order does not matter; under-calling or
over-calling a multi-allelic tie both score `< 1`. Does not strip `_S`
suffixes.
"""
function allele_score(pred::AbstractString, gold::AbstractString)
    g_empty = call_field_empty(gold)
    p_empty = call_field_empty(pred)
    g_empty && p_empty && return 1.0
    g_empty && return 0.0
    p_empty && return 0.0
    preds = parse_allele_calls(pred)
    golds = parse_allele_calls(gold)
    (isempty(preds) || isempty(golds)) && return 0.0
    pset = Set(preds)
    gset = Set(golds)
    inter = length(intersect(pset, gset))
    inter == 0 && return 0.0
    union = length(pset) + length(gset) - inter
    inter / union
end

allele_score(pred::Missing, gold::AbstractString) = allele_score("", gold)
allele_score(pred::AbstractString, gold::Missing) = allele_score(pred, "")
allele_score(::Missing, ::Missing) = 1.0

"""
Intersection-over-union of pred vs sim (1-based inclusive).

Empty **gold** → `NaN` (caller skips). Empty **pred** vs present gold → `0`.
"""
function span_iou(pred::Span, gold::Span)
    isempty(gold) && return NaN
    isempty(pred) && return 0.0
    inter = max(0, min(pred.stop, gold.stop) - max(pred.start, gold.start) + 1)
    union = length(pred) + length(gold) - inter
    union == 0 ? 0.0 : inter / union
end

"""1 iff pred start and end both equal gold. Empty gold → `NaN`; empty pred → `0`."""
function span_exact(pred::Span, gold::Span)
    isempty(gold) && return NaN
    isempty(pred) && return 0.0
    (pred.start == gold.start && pred.stop == gold.stop) ? 1.0 : 0.0
end

"""1 iff pred start equals gold. Empty gold → `NaN`; empty pred → `0`."""
function span_start(pred::Span, gold::Span)
    isempty(gold) && return NaN
    isempty(pred) && return 0.0
    pred.start == gold.start ? 1.0 : 0.0
end

"""1 iff pred end equals gold. Empty gold → `NaN`; empty pred → `0`."""
function span_end(pred::Span, gold::Span)
    isempty(gold) && return NaN
    isempty(pred) && return 0.0
    pred.stop == gold.stop ? 1.0 : 0.0
end

"""Alias for [`span_end`](@ref) (interval end, not a stop codon)."""
span_stop(pred::Span, gold::Span) = span_end(pred, gold)

"""
Absolute start error in nucleotides.

Empty gold → `NaN` (skip). Empty pred → `NaN` (skip; not a distance).
"""
function span_start_mae(pred::Span, gold::Span)
    isempty(gold) && return NaN
    isempty(pred) && return NaN
    Float64(abs(pred.start - gold.start))
end

"""Absolute end error in nucleotides. Empty gold/pred → `NaN` (skip)."""
function span_end_mae(pred::Span, gold::Span)
    isempty(gold) && return NaN
    isempty(pred) && return NaN
    Float64(abs(pred.stop - gold.stop))
end

"""Mean of absolute start and end errors (nt). Empty gold/pred → `NaN` (skip)."""
function span_mae(pred::Span, gold::Span)
    isempty(gold) && return NaN
    isempty(pred) && return NaN
    (abs(pred.start - gold.start) + abs(pred.stop - gold.stop)) / 2
end
