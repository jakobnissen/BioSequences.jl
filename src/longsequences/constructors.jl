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

"""
    from_raw_words(::Type{T}, words, len::Integer) -> T

Create a sequence of type `T` with length `len` from already encoded symbols, without
copying or validating them. `T` must be a `LongSequence{A}` or `ResizableSeq{A}` with a
concrete alphabet `A`.

`words` can be any object where `MemoryView(words)` returns a `MutableMemoryView{UInt64}`,
such as a `Vector{UInt64}` or `Memory{UInt64}`. Throw an `ArgumentError` if `len` is
negative, or if `words` contains fewer than `len` symbols. Excess words are allowed.

!!! warning
    The sequence aliases `words` and takes ownership of its storage. If `words` is a view,
    this includes the whole underlying `Memory`, and growing a `ResizableSeq` may overwrite
    the parts outside the view. Do not use `words`, or anything sharing its storage,
    after calling this function.

# Data layout
Let `N` be the number of bits per symbol in `A`. Each symbol is stored as its `N`-bit code,
`BioSequences.encode(A(), symbol)`. Every word contains `64 ÷ N` symbols, with the first
symbol in the least significant bits. Unused bits in the last word are ignored.

The caller must make sure that all codes are valid. Codes that do not belong to a symbol in
the alphabet have the same consequences as reading an uninitialized sequence: They may cause
errors or arbitrary results.

# Examples
```jldoctest
julia> words = [0x0000000000008421];

julia> BioSequences.from_raw_words(LongDNA{4}, words, 4)
4nt DNA Sequence:
ACGT
```

See also: [`to_raw_words`](@ref), [`bits_per_symbol`](@ref)
"""
function from_raw_words(::Type{T}, words, len::Integer) where {T <: OwnedSeq}
    return from_word_view(T, MemoryView(words), len)
end

function from_word_view(
        ::Type{LongSequence{A}}, words::MutableMemoryView{UInt64}, len::Integer
    ) where {A <: Alphabet}
    n = check_word_length(A, words, len)
    return new_longsequence(A, RefVector(memoryref(words)), n)
end

function from_word_view(
        ::Type{ResizableSeq{A}}, words::MutableMemoryView{UInt64}, len::Integer
    ) where {A <: Alphabet}
    n = check_word_length(A, words, len)
    return new_resizableseq(A, RefVector(memoryref(words)), pack_length(n, 0))
end

function check_word_length(::Type{A}, words::MutableMemoryView{UInt64}, len::Integer) where {A}
    len < 0 && throw(ArgumentError("len must be non-negative"))
    n = Int(len)
    if seq_data_len(A, n) > length(words)
        throw(ArgumentError("words contain too few symbols for the given length"))
    end
    return n
end

"""
    to_raw_words(seq::LongSequence) -> MutableMemoryView{UInt64}

Get the encoded symbols of `seq` as packed words, without copying. The result contains
exactly the words needed to store `length(seq)` symbols. See [`from_raw_words`](@ref)
for the data layout.

The result aliases `seq`, so writing to it changes `seq`. Only write valid codes.

!!! warning
    The unused, most significant bits of the last word are unspecified, and may differ
    between equal sequences. Mask them before e.g. comparing or hashing the words.

Other sequence types may begin in the middle of a word, and are not supported.
Convert them first with `LongSequence(seq)`, which copies the symbols.

# Examples
```jldoctest
julia> words = BioSequences.to_raw_words(dna"ACGT");

julia> n_used = 4 * BioSequences.bits_per_symbol(DNAAlphabet{4}())
16

julia> only(words) & (UInt64(1) << n_used - 1)
0x0000000000008421
```
"""
function to_raw_words(seq::LongSequence)
    # The storage may be longer than needed. Do not zero the unused bits, since they
    # can hold symbols of another sequence sharing the storage.
    return MemoryView{UInt64}(seq.data, seq_data_len(seq))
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
