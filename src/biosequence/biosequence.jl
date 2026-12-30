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
* Containing zero or more internal data elements of type `encoded_data_eltype(typeof(x))`.
* Being associated with an `Alphabet`, `A`, by being a subtype of `BioSequence{A}`.

A `BioSequence{A}` is indexed by an integer. The `BioSequence` subtype, the index
and the alphabet `A` determine how to extract the internal encoded data.
The alphabet decides how to decode the data to the element type of the biosequence.
Hence, the element type and container type of a `BioSequence` are separated.

Subtypes `T` of `BioSequence` must implement the following, with `E` being an
encoded data type:

* `Base.length(::T)::Int`
* `encoded_data_eltype(::Type{T})::Type{E}`
* `extract_encoded_element(::T, ::Integer)::E`
* `copy(::T)`
* `T` must be able to be constructed from any iterable with `length` defined and
  with a known, compatible element type.

Furthermore, mutable sequences should implement
* `encoded_setindex!(::T, ::E, ::Integer)`
* `T(undef, ::Int)`
* For resizable sequences, `resize!(::T, ::Int)`

For compatibility with existing `Alphabet`s, the encoded data eltype must be `UInt`.
"""
abstract type BioSequence{A <: Alphabet} end

Base.String(seq::BioSequence) = _string(seq, codetype(Alphabet(seq)))

_string(seq::BioSequence, ::AlphabetCode) = String([Char(x) for x in seq])
_string(seq::BioSequence, ::AsciiAlphabet) = String([stringbyte(s) for s in seq])

"""
    has_interface(::Type{BioSequence}, ::T, syms::Vector, mutable::Bool, compat::Bool=true)

Check if type `T` conforms to the `BioSequence` interface. A value of type `T` is
constructed from the vector of elements `syms`, which must not be empty.
If the `mutable` flag is set, also check the mutable interface.
If the `compat` flag is set, check for compatibility with existing alphabets.
"""
function has_interface(
        ::Type{BioSequence},
        ::Type{T},
        syms::Vector,
        mutable::Bool,
        compat::Bool = true
    ) where {T <: BioSequence}
    try
        isempty(syms) && error("Vector syms must not be empty")
        first(syms) isa eltype(T) || error("Vector is of wrong element type")
        seq = T((i for i in syms))
        length(seq) == length(syms) || return false
        eachindex(seq) === Base.OneTo(length(seq)) || return false
        E = encoded_data_eltype(T)
        e = extract_encoded_element(seq, 1)
        for i in eachindex(seq)
            code = extract_encoded_element(seq, i)
            code isa E || return false
            code == encode(Alphabet(seq), syms[i]) || return false
        end
        (!compat || E == UInt) || return false
        copy(seq) isa typeof(seq) || return false
        if mutable
            encoded_setindex!(seq, e, 1)
            T(undef, 5) isa T || return false
            if applicable(resize!, seq, 0)
                isempty(resize!(seq, 0)) || return false
            end
        end
    catch error
        error isa MethodError && return false
        rethrow(error)
    end
    return true
end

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
Base.empty(::Type{T}) where {T <: BioSequence} = T(eltype(T)[])
Base.empty(x::BioSequence) = empty(typeof(x))
BitsPerSymbol(x::BioSequence) = BitsPerSymbol(Alphabet(typeof(x)))
bits_per_symbol(::Type{T}) where {T <: BioSequence} = bits_per_symbol(Alphabet(T))
bits_per_symbol(x::BioSequence) = bits_per_symbol(typeof(x))
Base.hash(s::BioSequence, x::UInt) = foldl((a, b) -> hash(b, a), s, init = x)

function Base.similar(seq::BioSequence, len::Integer = length(seq))
    return typeof(seq)(undef, len)
end

@noinline function throw_length_mismatch(actual::Int, expected::Integer)
    throw(DimensionMismatch("destination has length $actual, expected $expected"))
end

# Give an output sequence the length of its new content. A sequence type has a
# fixed length if it does not implement resize!.
function fit_length!(seq::BioSequence, len::Integer)
    length(seq) == len && return seq
    applicable(resize!, seq, len) || throw_length_mismatch(length(seq), len)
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

owning_type(x::BioSequence) = typeof(x)
Base.repeat(chunk::BioSequence, n::Integer) = join(owning_type(chunk), (chunk for i in 1:n))
Base.:^(x::BioSequence, n::Integer) = repeat(x, n)

# Concatenation and Base.repeat operators
function Base.:*(fst::BioSequence, rest::BioSequence...)
    T = owning_type(fst)
    return join(T, (fst, rest...))
end

"""
    encoded_data_eltype(::Type{<:BioSequence})

Returns the element type of the encoded data of the `BioSequence`.
This is the scalar return type of `extract_encoded_element`. Storage words may have a different type.

See also: [`BioSequence`](@ref)
"""
function encoded_data_eltype end

"""
    extract_encoded_element(::BioSequence{A}, i::Integer)

For valid symbols, `extract_encoded_element(s, i) == encode(Alphabet(s), s[i])`.
Use `UInt` for interoperable scalar codes. The sequence controls packing,
word size, order and alignment.

See also: [`BioSequence`](@ref)
"""
function extract_encoded_element end


"""
    encoded_setindex!(seq::BioSequence, x::E, i::Integer)

Given encoded data `x` of type `encoded_data_eltype(typeof(seq))`,
set the internal sequence data at the given index.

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

"An alias for `BioSequence{<:NucleicAcidAlphabet}`"
const NucSeq{N} = BioSequence{<:NucleicAcidAlphabet{N}}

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
