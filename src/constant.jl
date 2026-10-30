# constant.jl — Secreted C alleles and swig's post-J constant placement.
#
# Swig's simulator (`append_constant`) overwrites the start of the 3′ flank
# with a C allele. With probability `whole_flank` that tract fills the flank;
# otherwise its length is uniform on `0..=flank`, so a short exact prefix is
# kept. The tract never runs past the allele, and it is not hypermutated.
# IMGT CH1 starts after the J's last base, so the write begins at the first
# flank base. Membrane and UTR exons are omitted, matching swig's reference
# builder.

"""One secreted constant allele (coding exons joined in file order)."""
struct ConstantAllele
    name::String
    sequence::String
end

"""
C alleles plus swig's inclusion rule.

`include_c` is the probability a read reaches C. `whole_flank` is the
probability that C then fills the entire 3′ flank; otherwise the length is
uniform on `0:flank`. `instrument_p` is the 3′ substitution rate applied to
the written bases (swig's MiSeq `p3`). Defaults are swig's (`0.8`, `0.6`,
`0.001`).
"""
struct ConstantLibrary
    alleles::Vector{ConstantAllele}
    include_c::Float64
    whole_flank::Float64
    instrument_p::Float64
end

function ConstantLibrary(alleles::AbstractVector{ConstantAllele};
                         include_c::Real = 0.8,
                         whole_flank::Real = 0.6,
                         instrument_p::Real = 0.001)
    isempty(alleles) && error("constant library has no alleles")
    (0 <= include_c <= 1) || error("include_c must be in [0, 1], got $include_c")
    (0 <= whole_flank <= 1) || error("whole_flank must be in [0, 1], got $whole_flank")
    (0 <= instrument_p <= 1) || error("instrument_p must be in [0, 1], got $instrument_p")
    ConstantLibrary(collect(alleles), Float64(include_c), Float64(whole_flank),
                    Float64(instrument_p))
end

"""Sequence written onto a read, the C span, and the source allele (empty if none)."""
struct PlacedConstant
    sequence::String
    span::Span
    allele::String
end

const CONSTANT_STREAM = 0x0c0c0c0c

const CONSTANT_LOCI = ("IGH", "IGK", "IGL", "TRA", "TRB", "TRD", "TRG")

# swig `constantExonKind`: secreted coding exons, not membrane or UTR.
const IGH_CODING_EXON = r"^(?:CH(?:\d+(?:D\d*)?|X)|H\d*|CHS)(?:-(?:CH(?:\d+(?:D\d*)?|X)|H\d*|CHS))*$"
const TR_CODING_EXON = r"^EX(?:[1-3](?:[A-Z]+)?|4)$"

function locus_of(gene::AbstractString)
    g = uppercase(gene)
    for locus in CONSTANT_LOCI
        startswith(g, locus) && return locus
    end
    ""
end

"""`:direct` for a C-REGION record, `:exon` for a secreted exon, `:skip` otherwise."""
function constant_record_kind(locus::AbstractString, region::AbstractString)
    region == "C-REGION" && return :direct
    locus == "IGH" && !isnothing(match(IGH_CODING_EXON, region)) && return :exon
    startswith(locus, "TR") && !isnothing(match(TR_CODING_EXON, region)) && return :exon
    :skip
end

function normalize_nt(raw::AbstractString)
    buf = Char[]
    sizehint!(buf, ncodeunits(raw))
    for c in uppercase(raw)
        c == 'U' && (c = 'T')
        (c == '.' || c == '-' || isspace(c)) && continue
        push!(buf, c)
    end
    String(buf)
end

function substitute_base(rng::AbstractRNG, base::Char)
    i = findfirst(==(base), "ACGT")
    isnothing(i) && return base
    j = rand(rng, 1:3)
    j >= i && (j += 1)
    "ACGT"[j]
end

struct ExonPiece
    order::Int
    sequence::String
end

struct ScoredAllele
    sequence::String
    score::Int
end

function consider_allele!(best::Dict{String,ScoredAllele}, name::AbstractString,
                          sequence::AbstractString, score::Integer)
    isempty(sequence) && return best
    prev = get(best, name, nothing)
    if isnothing(prev) || score > prev.score ||
       (score == prev.score && length(sequence) > length(prev.sequence))
        best[name] = ScoredAllele(sequence, Int(score))
    end
    best
end

mutable struct FastaCursor
    name::String
    region::String
    kind::Symbol
    seq::IOBuffer
    order::Int
end

FastaCursor() = FastaCursor("", "", :skip, IOBuffer(), 0)

function store_record!(cursor::FastaCursor, groups, best)
    isempty(cursor.name) && return
    cursor.order += 1
    sequence = normalize_nt(String(take!(cursor.seq)))
    if cursor.kind === :direct
        consider_allele!(best, cursor.name, sequence, length(sequence))
    elseif cursor.kind === :exon
        parts = get!(() -> Dict{String,ExonPiece}(), groups, cursor.name)
        prev = get(parts, cursor.region, nothing)
            if isnothing(prev)
                parts[cursor.region] = ExonPiece(cursor.order, sequence)
            elseif length(sequence) > length(prev.sequence)
                parts[cursor.region] = ExonPiece(prev.order, sequence)
            end
    end
    cursor.name = ""
    cursor.kind = :skip
end

"""
Secreted C alleles from an IMGT-style FASTA.

Exon records are joined in file order. A repeated exon keeps the longer
sequence in the original exon's position. Membrane (`M`, `M1`, `M2`) and UTR
records are dropped. An allele
that also has a `C-REGION` record keeps the higher-scoring path (a complete
CH1 path wins), as in swig's reference builder.
"""
function load_constant_alleles(path::AbstractString)
    groups = Dict{String,Dict{String,ExonPiece}}()
    best = Dict{String,ScoredAllele}()
    cursor = FastaCursor()
    open(path) do io
        for line in eachline(io)
            if startswith(line, '>')
                store_record!(cursor, groups, best)
                fields = split(line[2:end], '|')
                if length(fields) < 5
                    continue
                end
                cursor.name = String(strip(fields[2]))
                cursor.region = String(strip(fields[5]))
                cursor.kind = constant_record_kind(locus_of(cursor.name), cursor.region)
            elseif !isempty(cursor.name)
                print(cursor.seq, line)
            end
        end
    end
    store_record!(cursor, groups, best)
    for (allele, parts) in groups
        pieces = collect(values(parts))
        sort!(pieces; by = piece -> piece.order)
        sequence = join(piece.sequence for piece in pieces)
        has_ch1 = haskey(parts, "CH1") || haskey(parts, "EX1")
        score = (has_ch1 ? 1_000_000_000 : 0) + length(pieces) * 1_000_000 + length(sequence)
        consider_allele!(best, allele, sequence, score)
    end
    isempty(best) && error("no secreted constant alleles in $path")
    names = sort!(collect(keys(best)))
    ConstantAllele[ConstantAllele(constant_allele_name(allele), best[allele].sequence)
                   for allele in names]
end

"""
Name safe to put in a C FASTA.

Swig reads the letter after the locus as the segment, so constant `IGHD*01`
is rejected as a D gene. `IGH-D*01` is the same allele with that letter broken
up. Every other constant name is unchanged.
"""
function constant_allele_name(name::AbstractString)
    startswith(name, "IGHD") && return "IGH-D" * name[5:end]
    String(name)
end

"""Write one secreted allele per FASTA record (`>name`)."""
function write_constant_fasta(path::AbstractString, alleles::AbstractVector{ConstantAllele})
    mkpath(dirname(path))
    open(path, "w") do io
        for allele in alleles
            println(io, '>', allele.name)
            println(io, allele.sequence)
        end
    end
    String(path)
end

function constant_panel_tag(::Nothing)
    ""
end

function constant_panel_tag(lib::ConstantLibrary)
    "__c=$(length(lib.alleles))"
end

function write_constant_meta!(meta::AbstractDict, ::Nothing) end

function write_constant_meta!(meta::AbstractDict, lib::ConstantLibrary)
    meta["constant_alleles"] = length(lib.alleles)
    meta["include_c"] = lib.include_c
    meta["c_whole_flank"] = lib.whole_flank
end

"""No C database: the simulated read is unchanged."""
function place_constant(sequence::AbstractString, ::Span, ::Nothing, ::AbstractRNG)
    PlacedConstant(String(sequence), EMPTY_SPAN, "")
end

"""
Overwrite a prefix of the 3′ flank with a C allele.

The flank is the sequence after `j_span`. A missing J, an empty flank, a
draw against `include_c`, or a zero length leaves the read unchanged. A
short prefix is written as-is; nothing is dropped for being short, and the
write stops at the end of the flank or the allele.
"""
function place_constant(sequence::AbstractString, j_span::Span, lib::ConstantLibrary,
                        rng::AbstractRNG)
    if isempty(j_span) || j_span.stop < 1 || j_span.stop > length(sequence)
        return PlacedConstant(String(sequence), EMPTY_SPAN, "")
    end
    flank = length(sequence) - j_span.stop
    if flank == 0 || rand(rng) >= lib.include_c
        return PlacedConstant(String(sequence), EMPTY_SPAN, "")
    end
    allele = lib.alleles[rand(rng, eachindex(lib.alleles))]
    len = rand(rng) < lib.whole_flank ? flank : rand(rng, 0:flank)
    len = min(len, length(allele.sequence))
    if len == 0
        return PlacedConstant(String(sequence), EMPTY_SPAN, "")
    end
    piece = Vector{Char}(undef, len)
    for k in 1:len
        base = allele.sequence[k]
        if lib.instrument_p > 0 && rand(rng) < lib.instrument_p
            base = substitute_base(rng, base)
        end
        piece[k] = base
    end
    start = j_span.stop + 1
    head = sequence[1:j_span.stop]
    tail = sequence[start + len:end]
    PlacedConstant(string(head, String(piece), tail), Span(start, start + len - 1), allele.name)
end
