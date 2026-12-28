###
### Constructors
###
###
### Constructor methods for LongSequences.
###
### This file is a part of BioJulia.
### License is MIT: https://github.com/BioJulia/BioSequences.jl/blob/master/LICENSE.md

###
### Promotion
###
for alph in (DNAAlphabet, RNAAlphabet)
    @eval function Base.promote_rule(::Type{LongSequence{A}}, ::Type{LongSequence{B}}) where {A<:$alph,B<:$alph}
        return LongSequence{promote_rule(A, B)}
    end
end

###
### Conversion
###
Base.convert(::Type{T}, seq::T) where {T <: SeqOrView} = seq
Base.convert(::Type{T}, seq::SeqOrView) where {T <: SeqOrView} = T(seq)

@inline seq_data_len(s::LongSequence{A}) where A = seq_data_len(A, length(s))

@inline function seq_data_len(::Type{A}, len::Integer) where A <: Alphabet
    iszero(bits_per_symbol(A())) && return 0
    return cld(len, div(64, bits_per_symbol(A())))
end

function LongSequence{A}(::UndefInitializer, len::Integer) where {A<:Alphabet}
    if len < 0
        throw(ArgumentError("len must be non-negative"))
    end
    return new_longsequence(A, RefVector{UInt64}(undef, seq_data_len(A, Int(len))), Int(len))
end

function ResizableSeq{A}(::UndefInitializer, len::Integer) where {A <: Alphabet}
    packed = pack_length(len, 0)
    return new_resizableseq(A, RefVector{UInt64}(undef, seq_data_len(A, Int(len))), packed)
end

# Generic constructor
function (::Type{T})(it) where {A, T <: OwnedSeq{A}}
    len = length(it)
    seq = T(undef, len)
    data = seq.data
    bits = zero(UInt)
    bitind = bitindex(BitsPerSymbol(A()), UInt64, 1)
    @inbounds for x in it
        xT = convert(eltype(A), x)
        enc = encode(A(), xT)
        bits |= enc << offset(bitind)
        if iszero(offset(nextposition(bitind)))
            data[index(bitind)] = bits
            bits = zero(UInt64)
        end
        bitind = nextposition(bitind)
    end
    iszero(offset(bitind)) || (data[index(bitind)] = bits)
    return seq
end

Base.empty(::Type{T}) where {T <: OwnedSeq} = T(undef, 0)
(::Type{T})() where {T <: OwnedSeq} = empty(T)

# Constructors from other sequences
# TODO: Remove this method, since the user can just slice
LongSequence(s::LongSequence, xs::AbstractUnitRange{<:Integer}) = s[xs]

function LongSequence(seq::BioSequence{A}) where {A <: Alphabet}
    return LongSequence{A}(seq)
end

ResizableSeq(seq::BioSequence{A}) where A = ResizableSeq{A}(seq)

function (::Type{T})(seq::SeqOrView{A}) where {A, T <: OwnedSeq{A}}
    return copyto!(T(undef, length(seq)), seq)
end

function (::Type{T})(seq::SeqOrView{<:NucleicAcidAlphabet{N}}) where
         {N, T <: OwnedSeq{<:NucleicAcidAlphabet{N}}}
    return copyto!(T(undef, length(seq)), seq)
end

function (::Type{T})(seq::SeqOrView{<:NucleicAcidAlphabet{2}}) where
         {T<:OwnedSeq{<:NucleicAcidAlphabet{4}}}
    res = T(undef, length(seq))
    v = res.data
    (it, (ch, rm)) = iter_chunks(seq)
    i = 1
    for chunk in it
        @inbounds v[i] = two_to_four_bits(chunk % UInt32)
        @inbounds v[i + 1] = two_to_four_bits((chunk >> 32) % UInt32)
        i += 2
    end
    mask = UInt64(1) << (rm & 63) - 1
    ch &= mask
    rm = Int(rm)
    while rm > 0
        @inbounds v[i] = two_to_four_bits(ch % UInt32)
        ch >>= 32
        rm -= 32
        i += 1
    end
    res
end

function (::Type{T})(seq::SeqOrView{<:NucleicAcidAlphabet{4}}) where
         {T<:OwnedSeq{<:NucleicAcidAlphabet{2}}}
    # Throw an error if the sequence contains gaps or ambiguous nucleotides.
    if count(iscertain, seq) != length(seq)
        throw(EncodeError(Alphabet(T), first(Iterators.filter(!iscertain, seq))))
    end
    res = T(undef, length(seq))
    v = res.data
    (it, (ch, rm)) = iter_chunks(seq)
    i = 1
    new_chunk = zero(UInt)
    shift = 0
    for chunk in it
        new_chunk |= (four_to_two_bits(chunk) % UInt64) << (shift & 63)
        shift ⊻= 32
        if iszero(shift)
            @inbounds v[i] = new_chunk
            new_chunk ⊻= new_chunk
            i += 1
        end
    end
    if !iszero(rm) || !iszero(shift)
        mask = UInt64(1) << (rm & 63) - 1
        new_chunk |= (four_to_two_bits(ch & mask) % UInt64) << (shift & 63)
        @inbounds v[i] = new_chunk
    end
    res
end

# Constructors from strings
function (::Type{T})(s::Union{String, SubString{String}}) where {A, T <: OwnedSeq{A}}
    return T(s, codetype(A()))
end

# Generic method for String/Substring.
function (::Type{T})(s::Union{String, SubString{String}}, ::AlphabetCode) where {A, T <: OwnedSeq{A}}
    len = length(s)
    seq = T(undef, len)
    return copyto!(seq, 1, s, 1, len)
end

function (::Type{T})(s::Union{String, SubString{String}}, ::AsciiAlphabet) where {A, T <: OwnedSeq{A}}
    seq = T(undef, ncodeunits(s))
    return encode_chunks!(seq, 1, codeunits(s), 1, ncodeunits(s))
end

function (::Type{T})(
    src::Union{AbstractString,AbstractVector{UInt8}},
    part::AbstractUnitRange{<:Integer}=1:length(src)
) where {A, T <: OwnedSeq{A}}
    len = length(part)
    seq = T(undef, len)
    return copyto!(seq, 1, src, first(part), len)
end

Base.parse(::Type{T}, seq::AbstractString) where {T <: OwnedSeq} = T(seq)

"""
    bioseq(s::Union{AbstractString, AbstractVector{UInt8}}) -> LongSequence

Parse `s` into a `LongSequence` with an appropriate `Alphabet`, or throw an exception
if no alphabet matches.
See [`guess_alphabet`](@ref) for the available alphabets and the alphabet priority.

!!! warning
    The functions `bioseq` and `guess_alphabet` are intended for use in interactive
    sessions, and are not suitable for use in packages or non-ephemeral work.
    They are type unstable, and their heuristics **are subject to change** in minor versions.

# Examples
```jldoctest
julia> bioseq("QMKLPEEFW")
9aa Amino Acid Sequence:
QMKLPEEFW

julia> bioseq("UAUGCUGUAGG")
11nt RNA Sequence:
UAUGCUGUAGG

julia> bioseq("PKMW#3>>0;kL")
ERROR: cannot encode 0x23 (Char '#') in AminoAcidAlphabet
[...]
```
"""
function bioseq(s::AbstractVector{UInt8})
    A = guess_alphabet(s)
    A isa Integer && throw(EncodeError(AminoAcidAlphabet(), s[A]))
    LongSequence{typeof(A)}(s)
end
bioseq(s::AbstractString) = bioseq(codeunits(s))
