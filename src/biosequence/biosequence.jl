###
### An abstract biological sequence type.
###
### This file is a part of BioJulia.
### License is MIT: https://github.com/BioJulia/BioSequences.jl/blob/master/LICENSE.md

"""
    BioSequence{A <: Alphabet}

`BioSequence` is the main abstract type of `BioSequences`.
It abstracts over the internal representation of different biological sequences,
and is parameterized by an `Alphabet`, which controls the element type.

# Extended help
Its subtypes are characterized by:
* Being a linear container type with random access and indices `Base.OneTo(length(x))`.
* Containing zero or more symbols, each represented by a code of type `UInt`.
* Being associated with an `Alphabet`, `A`, by being a subtype of `BioSequence{A}`.

A `BioSequence{A}` is indexed by an integer. The `BioSequence` subtype, the index
and the alphabet `A` determine how to extract the internal encoded data.
The alphabet decides how to decode the data to the element type of the biosequence.
Hence, the element type and container type of a `BioSequence` are separated.

# Interface
This section lists everything a subtype `T` of `BioSequence` can or must implement.
Codes are always of type `UInt`, no matter how `T` stores them.

## All sequences
Must implement:
* `Base.length(::T)::Int`
* `extract_encoded_element(::T, ::Integer)::UInt`. For valid symbols,
  `extract_encoded_element(s, i) == encode(Alphabet(s), s[i])`. It must accept any
  `Integer` index, but need not check bounds. This is up to the caller.
* `copy(::T)`, returning an [`owning_type`](@ref)`(T)`. Mutating the original must never
  change the copy, or vice versa. Hence, only types whose symbols can never change may
  return the sequence itself. Types with the constructor `T(undef, ::Int)` get a default.
* `T` must be able to be constructed from any iterable with `length` defined and
  with a known, compatible element type.

Can implement:
* `==` and `isless`, to support comparison. There is no default. Types that compare equal
  to other sequence types must also have matching `hash` methods.
* `view(::T, ::AbstractUnitRange{<:Integer})`, returning a sequence that shares memory with
  the original. There is no default.

## Mutable sequences
Should implement:
* `encoded_setindex!(::T, ::UInt, ::Integer)`
* `T(undef, n::Int)`. This must return a mutable `T` of length `n`, or throw, for example
  if `T` cannot have that length. It must never return another type.
  The symbols are unspecified until they are written. See "Invalid symbols" below.

Can implement:
* `similar(::T, ::Integer)`, to return another mutable type than `T`.

## Resizable sequences
Mutable sequences that can change length must implement both:
* `isresizable(::Type{T}) = true`. See [`isresizable`](@ref).
* `resize!(::T, ::Int)`, which must keep the existing symbols up to the new length,
  and return the sequence.

## Sequences that do not own their data, such as views
Must implement:
* `owning_type(::Type{T})`. See [`owning_type`](@ref).

## Functions returning new sequences
Functions such as `x[1:3]`, `reverse(x)` and `x * y` return an `owning_type(x)`, except that
`x * y` may use more bits per symbol for the sequence types in this package. Their default methods need the constructor `T(undef, ::Int)` and throw for types without it.
Such types can implement the individual functions instead.
`x[:]` forwards to indexing with a range. To customize both, implement
`getindex(::T, ::AbstractUnitRange{<:Integer})`.

## Invalid symbols
Reading a symbol of `T(undef, n)` before writing it gives an unspecified symbol, which may
not be in the alphabet. Functions given such a sequence may throw or return an arbitrary
result, but the behaviour must not be undefined. Hence, no code may assume that the symbols
of a sequence are valid, for example to skip a bounds check when using one as an index.
"""
abstract type BioSequence{A <: Alphabet} end

Base.String(seq::BioSequence) = _string(seq, codetype(Alphabet(seq)))

_string(seq::BioSequence, ::AlphabetCode) = String([Char(x) for x in seq])
_string(seq::BioSequence, ::AsciiAlphabet) = String([stringbyte(s) for s in seq])

Base.eachindex(x::BioSequence) = Base.OneTo(length(x))
Base.firstindex(::BioSequence) = 1
Base.lastindex(x::BioSequence) = length(x)
Base.keys(seq::BioSequence) = eachindex(seq)
Base.nextind(::BioSequence, i::Integer) = Int(i) + 1
Base.prevind(::BioSequence, i::Integer) = Int(i) - 1
Base.size(x::BioSequence) = (length(x),)
Base.eltype(::Type{<:BioSequence{A}}) where {A <: Alphabet} = eltype(A)
Alphabet(::Type{<:BioSequence{A}}) where {A <: Alphabet} = A()
Alphabet(x::BioSequence) = Alphabet(typeof(x))
Base.isempty(x::BioSequence) = iszero(length(x))
Base.empty(::Type{T}) where {T <: BioSequence} = owning_type(T)(undef, 0)
Base.empty(x::BioSequence) = empty(typeof(x))
BitsPerSymbol(x::BioSequence) = BitsPerSymbol(Alphabet(typeof(x)))
bits_per_symbol(::Type{T}) where {T <: BioSequence} = bits_per_symbol(Alphabet(T))
bits_per_symbol(x::BioSequence) = bits_per_symbol(typeof(x))
Base.hash(s::BioSequence, x::UInt) = foldl((a, b) -> hash(b, a), s, init = x)

"""
    owning_type(::Type{T <: BioSequence})
    owning_type(x::BioSequence) = owning_type(typeof(x))

Get the type of new sequences derived from a `T`, for example by `copy`, `reverse` or
indexing with a range. This is `T` itself, unless `T` does not own its data.

Only non-owning sequence types, such as views, should add methods to this function.
They should implement the method taking a type, and return a type which owns its
data and has the same alphabet.

# Examples
```jldoctest
julia> BioSequences.owning_type(dna"TAG")
LongDNA{4} (alias for LongSequence{DNAAlphabet{4}})

julia> BioSequences.owning_type(view(dna"TAG", 1:2))
LongDNA{4} (alias for LongSequence{DNAAlphabet{4}})
```
"""
owning_type(::Type{T}) where {T <: BioSequence} = T
owning_type(x::BioSequence) = owning_type(typeof(x))

Base.copy(x::BioSequence) = copyto!(owning_type(x)(undef, length(x)), x)

"""
    similar(seq::BioSequence, len::Integer = length(seq))

Create a mutable sequence of length `len` with the same alphabet as `seq` and
unspecified content. The result may have a different type than `seq`.
Defaults to `typeof(seq)(undef, len)`.
"""
function Base.similar(seq::BioSequence, len::Integer = length(seq))
    return typeof(seq)(undef, len)
end

@noinline function throw_length_mismatch(actual::Int, expected::Integer)
    throw(DimensionMismatch("destination has length $actual, expected $expected"))
end

"""
    isresizable(::Type{T <: BioSequence})::Bool
    isresizable(x::BioSequence) = isresizable(typeof(x))

Whether sequences of type `T` can change length. The default is `false`.

Resizable sequence types must implement the method taking a type, and `resize!`.
Functions that change the length of a sequence, such as `push!` and `deleteat!`,
throw an `ArgumentError` without modifying the sequence if it is not resizable.

# Examples
```jldoctest
julia> BioSequences.isresizable(dna"TAG")
false

julia> BioSequences.isresizable(ResizableSeq(dna"TAG"))
true
```
"""
isresizable(::Type{<:BioSequence}) = false
isresizable(x::BioSequence) = isresizable(typeof(x))

# Call this before modifying anything, so that failing functions leave seq intact.
check_resizable(seq::BioSequence) = isresizable(seq) || throw_not_resizable(typeof(seq))

@noinline function throw_not_resizable(T::Type)
    throw(
        ArgumentError(
            "cannot change the length of a sequence of type $T, because " *
                "`BioSequences.isresizable` returns `false` for this type"
        )
    )
end

# Give an output sequence the length of its new content.
function fit_length!(seq::BioSequence, len::Integer)
    length(seq) == len && return seq
    isresizable(seq) || throw_length_mismatch(length(seq), len)
    return resize!(seq, len)
end

# Fast path for collection types that can be iterated twice.
function join!(seq::BioSequence, it::Union{AbstractArray, AbstractSet, Tuple})
    # Resizing seq would change the length of any element that is seq itself.
    if any(x -> x === seq, it)
        it = [x === seq ? snapshot_source(x) : x for x in it]
    end
    len = sum(joinlen, it, init = 0)
    fit_length!(seq, len)
    # Check after resizing, when seq covers exactly the symbols to be written.
    if any(x -> overlaps(seq, x), it)
        it = [unalias(seq, x) for x in it]
    end
    return _join!(seq, it, len)
end

"""
    join!(seq::BioSequence, iter)

Concatenate all biosequences or biosymbols in `iter` into `seq`. A fixed-length
destination must have the exact length of the result.

!!! warning
    The result is unspecified if any element of `iter` aliases `seq`.
    Copy such elements first.

# Examples
```
julia> join!(ResizableSeq(dna""), [dna"TAG", dna"AAC"])
6nt DNA Sequence:
TAGAAC
```

See also [`join`](@ref).
"""
join!(seq::BioSequence, it) = join!(seq, collect(it)::AbstractArray)

function _join!(seq::BioSequence, it, target_len::Int)
    len = 0
    for i in it
        pluslen = joinlen(i)
        if len + pluslen > target_len
            throw(ArgumentError("collection changed while joining"))
        end
        if i isa BioSymbol
            seq[len + 1] = i
        else
            copyto!(region(seq, (len + 1):(len + pluslen)), i)
        end
        len += pluslen
    end
    len == target_len || throw(ArgumentError("collection changed while joining"))
    return seq
end

"""
    join(::Type{T <: BioSequence}, seqs)

Concatenate all the biosequences or biosymbols in `seqs` to a biosequence of type `T`.

# Examples
```
julia> join(LongDNA, [dna"TAG", dna"AAC"])
6nt DNA Sequence:
TAGAAC
```

See also [`join!`](@ref).
"""
function Base.join(::Type{T}, it::Union{AbstractArray, AbstractSet, Tuple}) where {T <: BioSequence}
    len = sum(joinlen, it, init = 0)
    return _join!(T(undef, len), it, len)
end

# length is intentionally not implemented for BioSymbol
joinlen(::BioSymbol) = 1
joinlen(seq::BioSequence) = length(seq)

Base.join(::Type{T}, it) where {T <: BioSequence} = join(T, collect(it)::AbstractArray)

Base.repeat(chunk::BioSequence, n::Integer) = join(owning_type(chunk), (chunk for _ in 1:n))
Base.:^(x::BioSequence, n::Integer) = repeat(x, n)

"""
    *(seq::BioSequence, seqs::BioSequence...)

Concatenate the sequences to a new sequence with the [`owning_type`](@ref) of the first.
If a later sequence is DNA or RNA with more bits per symbol than a first sequence
of type `LongSequence`, `LongSubSeq` or `ResizableSeq`, the result uses that number of bits,
such that it can contain the symbols of all the sequences.

Throw an `ArgumentError` when mixing DNA and RNA sequences. Convert them to the same kind
first with [`as_dna`](@ref) or [`as_rna`](@ref).

# Examples
```jldoctest
julia> seq = LongDNA{2}("TAG") * dna"NNN"
6nt DNA Sequence:
TAGNNN

julia> typeof(seq)
LongDNA{4} (alias for LongSequence{DNAAlphabet{4}})
```
"""
function Base.:*(fst::BioSequence, rest::BioSequence...)
    A = joined_alphabet(Alphabet(fst), map(Alphabet, rest)...)
    T = with_alphabet(owning_type(fst), A)
    return join(T, (fst, rest...))
end

# The alphabet of the concatenation of sequences with the given alphabets.
joined_alphabet(A::Alphabet) = A
joined_alphabet(A::Alphabet, B::Alphabet, rest::Alphabet...) = joined_alphabet(joined_alphabet(A, B), rest...)

function joined_alphabet(A::Alphabet, B::Alphabet)
    P = promote_type(typeof(A), typeof(B))
    # If there is no promotion rule, P is an abstract type
    return isconcretetype(P) ? P() : A
end

# It is ambiguous whether the result should be DNA or RNA
joined_alphabet(::DNAAlphabet, ::RNAAlphabet) = throw_mixed_nucleotides()
joined_alphabet(::RNAAlphabet, ::DNAAlphabet) = throw_mixed_nucleotides()

@noinline function throw_mixed_nucleotides()
    throw(
        ArgumentError(
            "cannot concatenate DNA and RNA sequences, convert them to the same kind first with `as_dna` or `as_rna`"
        )
    )
end

# Change the alphabet of an owning sequence type. Types where this is not possible keep theirs.
with_alphabet(::Type{T}, ::Alphabet) where {T <: BioSequence} = T

"""
    extract_encoded_element(::BioSequence{A}, i::Integer)::UInt

Get the code of the symbol at index `i`. For valid symbols,
`extract_encoded_element(s, i) == encode(Alphabet(s), s[i])`.

This function need not check bounds, so callers must ensure that `i` is in bounds.
The code may be invalid, if the symbol at `i` has not been initialized.
The code must be a `UInt`, but the sequence controls how it is stored,
including packing, word size, order and alignment.

See also: [`BioSequence`](@ref)
"""
function extract_encoded_element end


"""
    encoded_setindex!(seq::BioSequence, code::UInt, i::Integer)

Set the symbol at index `i` to the one with the given code.

See also: [`BioSequence`](@ref)
"""
function encoded_setindex! end

const TwoBitSeq = BioSequence{<:TwoBitNucleotideAlphabet}
const FourBitSeq = BioSequence{<:FourBitNucleotideAlphabet}

# Specific biosequences
"""
An alias for `BioSequence{<:NucleicAcidAlphabet}`
"""
const NucleotideSeq = BioSequence{<:NucleicAcidAlphabet}

"An alias for `BioSequence{DNAAlphabet{N}}`"
const DNASeq{N} = BioSequence{DNAAlphabet{N}}

"An alias for `BioSequence{RNAAlphabet{N}}`"
const RNASeq{N} = BioSequence{RNAAlphabet{N}}

"""
An alias for `BioSequence{AminoAcidAlphabet}`
"""
const AASeq = BioSequence{AminoAcidAlphabet}

# The generic functions for any BioSequence...
include("indexing.jl")
include("predicates.jl")
include("find.jl")
include("printing.jl")
include("transformations.jl")
include("recoding.jl")
include("region.jl")
include("copying.jl")
