###
### Genetic Code
###
###
### Genetic code table and translator from RNA to amino acid sequence.
###
### This file is a part of BioJulia.
### License is MIT: https://github.com/BioJulia/BioSequences.jl/blob/master/LICENSE.md

const XNA = Union{DNA, RNA}
function unambiguous_codon(a::XNA, b::XNA, c::XNA)
    bits = (trailing_zeros(reinterpret(UInt8, a)) << 4) |
        (trailing_zeros(reinterpret(UInt8, b)) << 2) |
        (trailing_zeros(reinterpret(UInt8, c)) << 0)
    return bits % UInt64
end

function decode_codon(i)
    bases = (RNA_A, RNA_C, RNA_G, RNA_U)
    return (bases[1 + (i >> 4)], bases[1 + ((i >> 2) & 3)], bases[1 + (i & 3)])
end

valid_codon(key::NTuple{3, RNA}) = all(x -> isvalid(x) & iscertain(x), key)

"""
    GeneticCode <: AbstractDict{NTuple{3, RNA}, AminoAcid}

Mapping from 3-tuple of `RNA` to `AminoAcid`.

A genetic code maps three unambiguous, non-gap `RNA` to an unambiguous, non-gap
`AminoAcid`.

Construct with `GeneticCode(name::AbstractString, itr)`, where `itr` is an iterable
of `Pair{NTuple{3, RNA}, AminoAcid}`.
All 64 keys must be present exactly once.

Index with a tuple or three RNA symbols. Use [`translate`](@ref) to resolve
ambiguous codons.

```jldoctest
julia> entries = Dict(ncbi_trans_table[1]);

julia> entries[RNA_U, RNA_G, RNA_A] = AA_W;

julia> code = GeneticCode("Modified code", entries);

julia> code[RNA_U, RNA_G, RNA_A] == AA_W
true
```
"""
struct GeneticCode <: AbstractDict{NTuple{3, RNA}, AminoAcid}
    name::String
    # The 2-bit and 4-bit tables use the same order as the input symbols.
    tbl::NTuple{64, AminoAcid}
    expanded::Memory{AminoAcid}

    function GeneticCode(name::AbstractString, entries)
        tbl = Vector{AminoAcid}(undef, 64)
        seen = zero(UInt64)
        for entry in entries
            entry isa Pair{NTuple{3, RNA}, AminoAcid} ||
                throw(ArgumentError("Expected an RNA triplet => AminoAcid pair, got $entry"))
            codon, aa = entry
            valid_codon(codon) || throw(ArgumentError("Invalid codon $codon"))
            iscertain(aa) || throw(ArgumentError("Invalid amino acid $aa for $codon"))
            i = unambiguous_codon(codon...)
            mask = one(UInt64) << i
            iszero(seen & mask) || throw(ArgumentError("Duplicate codon $codon"))
            seen |= mask
            tbl[i + 1] = aa
        end
        if seen != typemax(UInt64)
            # The generator would box `seen`, since it is reassigned in the loop.
            present = seen
            absent = (join(decode_codon(i)) for i in 0:63 if iszero((present >> i) & 1))
            throw(ArgumentError("Missing codons: $(join(absent, ", "))"))
        end
        return new(name, Tuple(tbl), expand_genetic_code(tbl))
    end
end

function merge_translations(x::AminoAcid, y::AminoAcid)
    x == y && return x
    for group in ((AA_N, AA_D, AA_B), (AA_I, AA_L, AA_J), (AA_Q, AA_E, AA_Z))
        x in group && y in group && return last(group)
    end
    return AA_X
end

# Index by three 4-bit nucleotide masks. Splitting any ambiguous mask into
# two nonempty subsets gives two smaller indices, both already translated.
function expand_genetic_code(tbl)
    expanded = Memory{AminoAcid}(undef, 4096)
    for i in 0:4095
        a, b, c = i >> 8, (i >> 4) & 15, i & 15
        expanded[i + 1] = if iszero(a) || iszero(b) || iszero(c)
            AA_Gap
        elseif ispow2(a) && ispow2(b) && ispow2(c)
            j = (trailing_zeros(a) << 4) | (trailing_zeros(b) << 2) | trailing_zeros(c)
            tbl[j + 1]
        else
            mask = !ispow2(a) ? a << 8 : !ispow2(b) ? b << 4 : c
            lowbit = mask & -mask
            left = i - lowbit
            right = i - (mask - lowbit)
            merge_translations(expanded[left + 1], expanded[right + 1])
        end
    end
    return expanded
end

###
### Basic Functions
###

@inline function getindex_encoding(code::GeneticCode, encoding::UInt64)
    return @inbounds code.tbl[encoding % Int + 1]
end

function Base.get(code::GeneticCode, key::NTuple{3, RNA}, default)
    valid_codon(key) || return default
    return getindex_encoding(code, unambiguous_codon(key...))
end

Base.get(::GeneticCode, _, default) = default

Base.copy(code::GeneticCode) = code
Base.length(::GeneticCode) = 64

Base.show(io::IO, code::GeneticCode) = print(io, code.name)

function Base.show(io::IO, ::MIME"text/plain", code::GeneticCode)
    print(io, code.name)
    rna = rna"ACGU"
    for x in rna, y in rna
        println(io)
        print(io, "  ")
        for z in rna
            codon = unambiguous_codon(x, y, z)
            aa = getindex_encoding(code, codon)
            print(io, x, y, z, ": ", aa)
            if z != RNA_U
                print(io, "    ")
            end
        end
    end
    return
end

###
### Iterating through genetic code
###


function Base.iterate(code::GeneticCode, i::Int = 0)
    (i % UInt) >= length(code) % UInt && return nothing
    return decode_codon(i) => code.tbl[i + 1], i + 1
end

###
### Default genetic codes
###

struct TransTables <: AbstractDict{Int, GeneticCode}
    codes::Vector{Union{Nothing, GeneticCode}}

    function TransTables(entries...)
        codes = Vector{Union{Nothing, GeneticCode}}(nothing, maximum(first, entries))
        for (id, code) in entries
            isnothing(codes[id]) || throw(ArgumentError("Duplicate genetic code ID $id"))
            codes[id] = code
        end
        return new(codes)
    end
end

Base.length(tables::TransTables) = count(!isnothing, tables.codes)

function Base.get(tables::TransTables, id::Integer, default)
    1 <= id <= length(tables.codes) || return default
    code = tables.codes[Int(id)]
    return isnothing(code) ? default : code
end

Base.get(::TransTables, _, default) = default

function Base.iterate(tables::TransTables, i = 1)
    while i <= length(tables.codes)
        code = tables.codes[i]
        isnothing(code) || return (i => code, i + 1)
        i += 1
    end
    return nothing
end

function Base.show(io::IO, tables::TransTables)
    print(io, "Translation Tables:")
    for (id, code) in tables
        print(io, '\n', lpad(id, 3), ". ", code.name)
    end
    return
end

Base.show(io::IO, ::MIME"text/plain", tables::TransTables) = show(io, tables)

function parse_ncbi_genetic_code(s)
    header, _, aas, _, base1, base2, base3 = split(chomp(s), '\n')
    id, name = split(header, ". ", limit = 2)
    function row(line, label)
        key, data = strip.(split(line, '='))
        key == label && length(data) == 64 || throw(ArgumentError("Invalid $label row"))
        return data
    end
    # The NCBI tables use T for U. The Starts row does not affect codon assignments.
    bases = map((base1, base2, base3), ("Base1", "Base2", "Base3")) do line, label
        replace(row(line, label), 'T' => 'U')
    end
    entries = (
        (RNA(a), RNA(b), RNA(c)) => AminoAcid(aa)
            for (a, b, c, aa) in zip(bases..., row(aas, "AAs"))
    )
    return parse(Int, id) => GeneticCode(name, entries)
end

"""
    ncbi_trans_table

Read-only `AbstractDict{Int, GeneticCode}` of built-in
[NCBI genetic codes](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi).
Index by NCBI table ID, for example `ncbi_trans_table[1]` for the standard code.
IDs need not be consecutive. Iteration yields `id => code` pairs in ascending
ID order. Use `keys(ncbi_trans_table)` to list the supported IDs.
"""
const ncbi_trans_table = TransTables(
    parse_ncbi_genetic_code(
        """
        1. The Standard Code

          AAs  = FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG
        Starts = ---M---------------M---------------M----------------------------
        Base1  = TTTTTTTTTTTTTTTTCCCCCCCCCCCCCCCCAAAAAAAAAAAAAAAAGGGGGGGGGGGGGGGG
        Base2  = TTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGG
        Base3  = TCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAG
        """
    ),

    parse_ncbi_genetic_code(
        """
        2. The Vertebrate Mitochondrial Code

          AAs  = FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG
        Starts = --------------------------------MMMM---------------M------------
        Base1  = TTTTTTTTTTTTTTTTCCCCCCCCCCCCCCCCAAAAAAAAAAAAAAAAGGGGGGGGGGGGGGGG
        Base2  = TTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGG
        Base3  = TCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAG
        """
    ),

    parse_ncbi_genetic_code(
        """
        3. The Yeast Mitochondrial Code

          AAs  = FFLLSSSSYY**CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG
        Starts = ----------------------------------MM----------------------------
        Base1  = TTTTTTTTTTTTTTTTCCCCCCCCCCCCCCCCAAAAAAAAAAAAAAAAGGGGGGGGGGGGGGGG
        Base2  = TTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGG
        Base3  = TCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAG
        """
    ),

    parse_ncbi_genetic_code(
        """
        4. The Mold, Protozoan, and Coelenterate Mitochondrial Code and the Mycoplasma/Spiroplasma Code

          AAs  = FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG
        Starts = --MM---------------M------------MMMM---------------M------------
        Base1  = TTTTTTTTTTTTTTTTCCCCCCCCCCCCCCCCAAAAAAAAAAAAAAAAGGGGGGGGGGGGGGGG
        Base2  = TTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGG
        Base3  = TCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAG
        """
    ),

    parse_ncbi_genetic_code(
        """
        5. The Invertebrate Mitochondrial Code

          AAs  = FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG
        Starts = ---M----------------------------MMMM---------------M------------
        Base1  = TTTTTTTTTTTTTTTTCCCCCCCCCCCCCCCCAAAAAAAAAAAAAAAAGGGGGGGGGGGGGGGG
        Base2  = TTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGG
        Base3  = TCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAG
        """
    ),

    parse_ncbi_genetic_code(
        """
        6. The Ciliate, Dasycladacean and Hexamita Nuclear Code

          AAs  = FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG
        Starts = -----------------------------------M----------------------------
        Base1  = TTTTTTTTTTTTTTTTCCCCCCCCCCCCCCCCAAAAAAAAAAAAAAAAGGGGGGGGGGGGGGGG
        Base2  = TTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGG
        Base3  = TCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAG
        """
    ),

    parse_ncbi_genetic_code(
        """
        9. The Echinoderm and Flatworm Mitochondrial Code

          AAs  = FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG
        Starts = -----------------------------------M---------------M------------
        Base1  = TTTTTTTTTTTTTTTTCCCCCCCCCCCCCCCCAAAAAAAAAAAAAAAAGGGGGGGGGGGGGGGG
        Base2  = TTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGG
        Base3  = TCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAG
        """
    ),

    parse_ncbi_genetic_code(
        """
        10. The Euplotid Nuclear Code

          AAs  = FFLLSSSSYY**CCCWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG
        Starts = -----------------------------------M----------------------------
        Base1  = TTTTTTTTTTTTTTTTCCCCCCCCCCCCCCCCAAAAAAAAAAAAAAAAGGGGGGGGGGGGGGGG
        Base2  = TTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGG
        Base3  = TCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAG
        """
    ),

    parse_ncbi_genetic_code(
        """
        11. The Bacterial, Archaeal and Plant Plastid Code

          AAs  = FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG
        Starts = ---M---------------M------------MMMM---------------M------------
        Base1  = TTTTTTTTTTTTTTTTCCCCCCCCCCCCCCCCAAAAAAAAAAAAAAAAGGGGGGGGGGGGGGGG
        Base2  = TTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGG
        Base3  = TCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAG
        """
    ),

    parse_ncbi_genetic_code(
        """
        12. The Alternative Yeast Nuclear Code

          AAs  = FFLLSSSSYY**CC*WLLLSPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG
        Starts = -------------------M---------------M----------------------------
        Base1  = TTTTTTTTTTTTTTTTCCCCCCCCCCCCCCCCAAAAAAAAAAAAAAAAGGGGGGGGGGGGGGGG
        Base2  = TTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGG
        Base3  = TCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAG
        """
    ),

    parse_ncbi_genetic_code(
        """
        13. The Ascidian Mitochondrial Code

          AAs  = FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSGGVVVVAAAADDEEGGGG
        Starts = ---M------------------------------MM---------------M------------
        Base1  = TTTTTTTTTTTTTTTTCCCCCCCCCCCCCCCCAAAAAAAAAAAAAAAAGGGGGGGGGGGGGGGG
        Base2  = TTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGG
        Base3  = TCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAG
        """
    ),

    parse_ncbi_genetic_code(
        """
        14. The Alternative Flatworm Mitochondrial Code

          AAs  = FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG
        Starts = -----------------------------------M----------------------------
        Base1  = TTTTTTTTTTTTTTTTCCCCCCCCCCCCCCCCAAAAAAAAAAAAAAAAGGGGGGGGGGGGGGGG
        Base2  = TTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGG
        Base3  = TCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAG
        """
    ),

    parse_ncbi_genetic_code(
        """
        15. Blepharisma Macronuclear Code

          AAs  = FFLLSSSSYY*QCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG
        Starts = ----------*---*--------------------M----------------------------
        Base1  = TTTTTTTTTTTTTTTTCCCCCCCCCCCCCCCCAAAAAAAAAAAAAAAAGGGGGGGGGGGGGGGG
        Base2  = TTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGG
        Base3  = TCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAG
        """
    ),

    parse_ncbi_genetic_code(
        """
        16. Chlorophycean Mitochondrial Code

          AAs  = FFLLSSSSYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG
        Starts = -----------------------------------M----------------------------
        Base1  = TTTTTTTTTTTTTTTTCCCCCCCCCCCCCCCCAAAAAAAAAAAAAAAAGGGGGGGGGGGGGGGG
        Base2  = TTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGG
        Base3  = TCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAG
        """
    ),

    parse_ncbi_genetic_code(
        """
        21. Trematode Mitochondrial Code

          AAs  = FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNNKSSSSVVVVAAAADDEEGGGG
        Starts = -----------------------------------M---------------M------------
        Base1  = TTTTTTTTTTTTTTTTCCCCCCCCCCCCCCCCAAAAAAAAAAAAAAAAGGGGGGGGGGGGGGGG
        Base2  = TTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGG
        Base3  = TCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAG
        """
    ),

    parse_ncbi_genetic_code(
        """
        22. Scenedesmus obliquus Mitochondrial Code

          AAs  = FFLLSS*SYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG
        Starts = -----------------------------------M----------------------------
        Base1  = TTTTTTTTTTTTTTTTCCCCCCCCCCCCCCCCAAAAAAAAAAAAAAAAGGGGGGGGGGGGGGGG
        Base2  = TTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGG
        Base3  = TCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAG
        """
    ),

    parse_ncbi_genetic_code(
        """
        23. Thraustochytrium Mitochondrial Code

          AAs  = FF*LSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG
        Starts = --------------------------------M--M---------------M------------
        Base1  = TTTTTTTTTTTTTTTTCCCCCCCCCCCCCCCCAAAAAAAAAAAAAAAAGGGGGGGGGGGGGGGG
        Base2  = TTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGG
        Base3  = TCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAG
        """
    ),

    parse_ncbi_genetic_code(
        """
        24. Pterobranchia Mitochondrial Code

          AAs  = FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG
        Starts = ---M---------------M---------------M---------------M------------
        Base1  = TTTTTTTTTTTTTTTTCCCCCCCCCCCCCCCCAAAAAAAAAAAAAAAAGGGGGGGGGGGGGGGG
        Base2  = TTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGG
        Base3  = TCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAG
        """
    ),

    parse_ncbi_genetic_code(
        """
        25. Candidate Division SR1 and Gracilibacteria Code

          AAs  = FFLLSSSSYY**CCGWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG
        Starts = ---M-------------------------------M---------------M------------
        Base1  = TTTTTTTTTTTTTTTTCCCCCCCCCCCCCCCCAAAAAAAAAAAAAAAAGGGGGGGGGGGGGGGG
        Base2  = TTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGG
        Base3  = TCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAG
        """
    ),
)

"""
    BioSequences.standard_genetic_code

The default [`GeneticCode`](@ref) used by [`translate`](@ref), identical to
`ncbi_trans_table[1]`.
"""
const standard_genetic_code = ncbi_trans_table[1]

###
### Translation
###

"""
    TranslationErrorKind

Reason for a [`TranslationError`](@ref). The kind determines what `err.index` refers to.

* `BioSequences.INCOMPLETE_CODON` points to the start of the incomplete final codon.
  This length check takes precedence over all other translation failures.
* `BioSequences.GAP_IN_CODON` points to the first gap in the failing codon.
* `BioSequences.AMBIGUOUS_TRANSLATION` points to the first ambiguous nucleotide
  in a codon with multiple possible translations when `allow_ambiguous_aa=false`.

More variants may be added in the future. Numeric values may change across minor releases.
"""
@enum TranslationErrorKind::UInt8 INCOMPLETE_CODON GAP_IN_CODON AMBIGUOUS_TRANSLATION

"""
    TranslationError <: Exception

A translation failure returned by [`try_translate!`](@ref) or thrown by
[`translate`](@ref) and [`translate!`](@ref).

This exception contains the following public properties:

* `translated::Int` number of successfully translated amino acids before
  the error.
* `index::Int` The one-based index of the nucleotide position where the error
  occurred.
* `kind::TranslationErrorKind` gives the [reason](@ref TranslationErrorKind).
"""
struct TranslationError <: Exception
    translated::Int
    index::Int
    kind::TranslationErrorKind
end

function Base.showerror(io::IO, err::TranslationError)
    reason = if err.kind == INCOMPLETE_CODON
        "Incomplete codon starting"
    elseif err.kind == GAP_IN_CODON
        "Gap"
    else
        "Ambiguous translation"
    end
    return print(
        io, "TranslationError: ", reason, " at nucleotide ", err.index,
        " (", err.translated, " amino acids translated)"
    )
end

function translation_length(seq)
    n, remainder = divrem(length(seq), 3)
    iszero(remainder) || return TranslationError(0, 3n + 1, INCOMPLETE_CODON)
    return n
end

"""
    translate(seq; kwargs...)::LongAA
    translate(codon::Union{NTuple{3, DNA}, NTuple{3, RNA}}; kwargs...)::AminoAcid

Translate a DNA or RNA sequence into a newly allocated amino acid sequence,
or a single triplet into an amino acid. See [`translate!`](@ref) for options
and errors.

```jldoctest
julia> translate((RNA_G, RNA_C, RNA_N); allow_ambiguous_aa=false) == AA_A
true

julia> translate((DNA_A, DNA_A, DNA_N)) == AA_X
true
```
"""
function translate(seq::SeqOrView{<:StandardNucleotideAlphabet}; kwargs...)
    n = translation_length(seq)
    n isa TranslationError && throw(n)
    dst = LongAA(undef, n)
    err = translate_codons!(dst, seq, n; kwargs...)
    isnothing(err) || throw(err)
    return dst
end

function translate(
        codon::Union{NTuple{3, DNA}, NTuple{3, RNA}};
        code::GeneticCode = standard_genetic_code,
        allow_ambiguous_aa::Bool = true
    )
    all(isvalid, codon) || throw(ArgumentError("Invalid codon $codon"))
    a, b, c = map(x -> reinterpret(UInt8, x) % UInt64, codon)
    result = translate_codon(code, a, b, c, allow_ambiguous_aa, 1)
    result isa TranslationError && throw(result)
    return result
end

"""
    translate!(dst, seq; code=BioSequences.standard_genetic_code,
               allow_ambiguous_aa=true)

Translate DNA or RNA `seq` into the amino acid sequence `dst` and return `dst`.
Both sequences may be a `LongSequence`, `LongSubSeq` or `ResizableSeq`.
A resizable destination is resized to fit. A fixed destination of the wrong
length causes a `DimensionMismatch`.

The [`GeneticCode`](@ref) defaults to [`BioSequences.standard_genetic_code`](@ref).
Ambiguous codons produce the narrowest amino acid symbol covering all possible
translations.
With `allow_ambiguous_aa=false`, all possibilities must encode the same
amino acid.

Throw a [`TranslationError`](@ref) for an incomplete final codon, a gap or
disallowed ambiguity. See [`try_translate!`](@ref) for the destination state
on failure.

```jldoctest
julia> translate!(ResizableSeq(aa""), dna"TCTACACCCTAG")
4aa Amino Acid Sequence:
STP*

julia> translate!(ResizableSeq(aa""), dna"AAAACWGCSWTARACADA")
6aa Amino Acid Sequence:
KTAJBX
```
"""
function translate!(dst::SeqOrView{AminoAcidAlphabet}, seq::SeqOrView{<:StandardNucleotideAlphabet}; kwargs...)
    result = try_translate!(dst, seq; kwargs...)
    result isa TranslationError && throw(result)
    return result
end

"""
    try_translate!(dst, seq; kwargs...)

Like [`translate!`](@ref), but return a [`TranslationError`](@ref) on
translation failure. Return `dst` on success. Argument and destination size
errors still throw.

If the input length is not divisible by three, leave `dst` untouched.
Otherwise, on failure `err`, `dst[1:err.translated]` contains the translated
prefix. The remainder is unspecified.
A resizable destination retains the full output length.

```jldoctest
julia> dst = ResizableSeq(aa"");

julia> err = try_translate!(dst, dna"ATGG-C");

julia> (err.translated, err.index, err.kind == BioSequences.GAP_IN_CODON)
(1, 5, true)
```
"""
function try_translate!(
        dst::SeqOrView{AminoAcidAlphabet},
        seq::SeqOrView{<:StandardNucleotideAlphabet}; kwargs...
    )
    n = translation_length(seq)
    n isa TranslationError && return n
    err = translate_codons!(dst, seq, n; kwargs...)
    return isnothing(err) ? dst : err
end

function translate_codons!(
        dst, seq::SeqOrView{<:StandardNucleotideAlphabet}, n;
        code::GeneticCode = standard_genetic_code,
        allow_ambiguous_aa::Bool = true
    )
    fit_length!(dst, n)
    @inbounds for i in 1:n
        a = extract_encoded_element(seq, 3i - 2)
        b = extract_encoded_element(seq, 3i - 1)
        c = extract_encoded_element(seq, 3i)
        if seq isa TwoBit
            aa = getindex_encoding(code, (a << 4) | (b << 2) | c)
        else
            aa = translate_codon(code, a, b, c, allow_ambiguous_aa, i)
            aa isa TranslationError && return aa
        end
        dst[i] = aa
    end
    return nothing
end

@inline function translate_codon(code, a, b, c, allow_ambiguous_aa, i)
    aa = @inbounds code.expanded[1 + ((a << 8) | (b << 4) | c)]
    # Only gap-containing triplets map to AA_Gap. All canonical entries
    # are certain, so an ambiguous output implies multiple translations.
    if isgap(aa)
        index = iszero(a) ? 3i - 2 : iszero(b) ? 3i - 1 : 3i
        return TranslationError(i - 1, index, GAP_IN_CODON)
    elseif !allow_ambiguous_aa && !iscertain(aa)
        index = !ispow2(a) ? 3i - 2 : !ispow2(b) ? 3i - 1 : 3i
        return TranslationError(i - 1, index, AMBIGUOUS_TRANSLATION)
    end
    return aa
end
