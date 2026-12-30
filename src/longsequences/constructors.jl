###
### Constructors
###
###
### Constructor methods for LongSequences.
###
### This file is a part of BioJulia.
### License is MIT: https://github.com/BioJulia/BioSequences.jl/blob/master/LICENSE.md

@inline seq_data_len(s::LongSequence{A}) where {A} = seq_data_len(A, length(s))

@inline function seq_data_len(::Type{A}, len::Integer) where {A <: Alphabet}
    iszero(bits_per_symbol(A())) && return 0
    return cld(len, div(64, bits_per_symbol(A())))
end

function LongSequence{A}(::UndefInitializer, len::Integer) where {A <: Alphabet}
    if len < 0
        throw(ArgumentError("len must be non-negative"))
    end
    return new_longsequence(A, RefVector{UInt64}(undef, seq_data_len(A, Int(len))), Int(len))
end

function ResizableSeq{A}(::UndefInitializer, len::Integer) where {A <: Alphabet}
    packed = pack_length(len, 0)
    return new_resizableseq(A, RefVector{UInt64}(undef, seq_data_len(A, Int(len))), packed)
end

@noinline throw_iterator_length_mismatch() =
    throw(DimensionMismatch("iterator yielded a different number of elements than its length"))

# Other iterables with a known length. They may not be indexable, and can only
# be read once, so encode each symbol as it arrives.
function (::Type{T})(it) where {T <: OwnedSeq}
    n = Int(length(it))
    dst = T(undef, n)
    A = Alphabet(T)
    word = zero(UInt64)
    shift = 0
    j = 1
    next = iterate(it)
    for i in 1:n
        isnothing(next) && throw_iterator_length_mismatch()
        x, state = next
        code = tryrecode_symbol(A, x)
        isnothing(code) && throw(EncodeError(A, x, i))
        word |= UInt64(code) << (shift & 63)
        shift += bits_per_symbol(A)
        if shift == 64
            @inbounds dst.data[j] = word
            word = zero(UInt64)
            shift = 0
            j += 1
        end
        next = iterate(it, state)
    end
    iszero(shift) || @inbounds dst.data[j] = word
    isnothing(next) || throw_iterator_length_mismatch()
    return dst
end

Base.empty(::Type{T}) where {T <: OwnedSeq} = T(undef, 0)
(::Type{T})() where {T <: OwnedSeq} = empty(T)

LongSequence(seq::BioSequence{A}) where {A} = LongSequence{A}(seq)
ResizableSeq(seq::BioSequence{A}) where {A} = ResizableSeq{A}(seq)

function (::Type{T})(src::RecodingSource) where {A, T <: OwnedSeq{A}}
    scheme, input = prepare_source(A(), src)
    dst = T(undef, length(input))
    copy_encoded!(scheme, normalize_resizable_seq(dst), input)
    return dst
end

Base.parse(::Type{T}, seq::AbstractString) where {T <: OwnedSeq} = T(seq)

"""
    bioseq(s::AbstractString) -> LongSequence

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
ERROR: cannot encode '#' in AminoAcidAlphabet
[...]
```
"""
function bioseq(s::AbstractString)
    A = guess_alphabet(s)
    A isa Integer && throw(EncodeError(AminoAcidAlphabet(), s[A]))
    return LongSequence{typeof(A)}(s)
end
