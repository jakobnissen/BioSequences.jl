###
### Random Sequence Generator
###
###
### Random LongSequence generator.
###
### This file is a part of BioJulia.
### License is MIT: https://github.com/BioJulia/BioSequences.jl/blob/master/LICENSE.md

import Random: Sampler, SamplerSimple, rand!, default_rng

# Sampling from a sequence, e.g. `rand(dna"ACGT")`. For a single draw, avoid copying the sequence.
function Random.Sampler(::Type{RNG}, seq::BioSequence, n::Val{1}) where {RNG <: AbstractRNG}
    return SamplerSimple(seq, Sampler(RNG, Base.OneTo(length(seq)), n))
end

Base.rand(rng::AbstractRNG, sp::SamplerSimple{<:BioSequence}) = sp[][rand(rng, sp.data)]

# For repeated draws, the copy avoids decoding every drawn symbol, and allows filling a
# sequence with symbols drawn from itself.
function Random.Sampler(::Type{RNG}, seq::BioSequence, n::Val{Inf}) where {RNG <: AbstractRNG}
    return Sampler(RNG, collect(seq), n)
end

"""
    default_sampler(A::Alphabet)

Get the distribution that [`randseq`](@ref) and `Random.rand!` draw symbols from, when filling
a sequence with the alphabet `A` and no distribution is given.

The result can be anything that `rand(rng, x)` can draw symbols of `A` from, such as a tuple
of symbols or a [`SamplerWeighted`](@ref). The default is `symbols(A)`, i.e. uniform across all
symbols. Custom alphabets may add a method to use another distribution.

# Examples
```jldoctest
julia> BioSequences.default_sampler(DNAAlphabet{4}())
(DNA_A, DNA_C, DNA_G, DNA_T)
```
"""
default_sampler(A::Alphabet) = symbols(A)
default_sampler(::DNAAlphabet) = symbols(DNAAlphabet{2}())
default_sampler(::RNAAlphabet) = symbols(RNAAlphabet{2}())

const STANDARD_AMINO_ACIDS = Tuple(aa"ACDEFGHIKLMNPQRSTVWY")
default_sampler(::AminoAcidAlphabet) = STANDARD_AMINO_ACIDS

"""
    SamplerWeighted{T}

Weighted sampler of type `T`. Instantiate with a collection with eltype `T` containing
the elements to sample and an ordered collection of probabilities to sample
each element except the last. The last probability is the remaining probability
up to 1.

# Examples
```
julia> sp = SamplerWeighted(rna"ACGUN", fill(0.2475, 4));
```
"""
struct SamplerWeighted{T} <: Sampler{T}
    elems::Vector{T}
    cumulative_probs::Vector{Float64}

    function SamplerWeighted{T}(elems, probs) where {T}
        elemsvector = vec(collect(T, elems))
        thresholds = vec(collect(Float64, probs))
        if length(elemsvector) != length(thresholds) + 1
            throw(ArgumentError("length of elems must be length of probs + 1"))
        end
        if !all(p -> 0.0 <= p <= 1.0, thresholds)
            throw(ArgumentError("probabilities must be in [0, 1]"))
        end
        if sum(thresholds) > 1.0
            throw(ArgumentError("sum of probabilities cannot exceed 1.0"))
        end
        # The last element gets the remaining probability without a rounded cutoff.
        cumsum!(thresholds, thresholds)
        return new(elemsvector, thresholds)
    end
end

SamplerWeighted(elems, probs) = SamplerWeighted{eltype(elems)}(elems, probs)
Base.eltype(::Type{SamplerWeighted{T}}) where {T} = T

function Base.rand(rng::AbstractRNG, sp::SamplerWeighted)
    r = rand(rng)
    for (i, threshold) in enumerate(sp.cumulative_probs)
        r < threshold && return sp.elems[i]
    end
    return last(sp.elems)
end
Base.rand(sp::SamplerWeighted) = rand(default_rng(), sp)

###################### Generic longsequence methods ############################
# If no RNG is passed, use the global one
Random.rand!(seq::SeqOrView) = rand!(default_rng(), seq)
Random.rand!(seq::SeqOrView, x) = rand!(default_rng(), seq, x)
randseq(A::Alphabet, len::Integer) = randseq(default_rng(), A, len)
randseq(A::Alphabet, x, len::Integer) = randseq(default_rng(), A, x, len)
randdnaseq(len::Integer) = randdnaseq(default_rng(), len)
randrnaseq(len::Integer) = randrnaseq(default_rng(), len)
randaaseq(len::Integer) = randaaseq(default_rng(), len)

"""
    randseq([rng::AbstractRNG], A::Alphabet, len::Integer)

Generate a `LongSequence{A}` of length `len` from the specified alphabet, drawn
from the default distribution.

For RNA and DNA alphabets, the default distribution is uniform across A, C, G,
and T/U.
For AminoAcidAlphabet, it is uniform across the 20 standard amino acids.
For a user-defined alphabet `A`, the default is uniform across all elements of
`symbols(A)`. To customize this distribution, add a method to
[`BioSequences.default_sampler`](@ref).

# Examples
```
julia> seq = randseq(AminoAcidAlphabet(), 50)
50aa Amino Acid Sequence:
VFMHSIRMIRLMVHRSWKMHSARHVNFIRCQDKKWKSADGIYTDICKYSM
```
"""
function randseq(rng::AbstractRNG, A::Alphabet, len::Integer)
    return rand!(rng, LongSequence{typeof(A)}(undef, len))
end

"""
    randseq([rng::AbstractRNG], A::Alphabet, x, len::Integer)

Generate a `LongSequence{A}` of length `len` with elements drawn from `x`.

`x` can be anything that `rand(rng, x)` can draw elements from. Use a collection, such as
a vector or a sequence, to draw uniformly from its elements, or a [`SamplerWeighted`](@ref)
to give each element its own probability.

# Examples
```
julia> seq = randseq(DNAAlphabet{2}(), dna"AT", 10)
10nt DNA Sequence:
AATTTATTTA

# Generate length-50 RNA with 4% chance of N, 24% for A, C, G, or U
julia> sp = SamplerWeighted(rna"ACGUN", fill(0.24, 4))
julia> seq = randseq(RNAAlphabet{4}(), sp, 50)
50nt RNA Sequence:
CUNGGGCCCGGGNAAACGUGGUACACCCUGUUAAUAUCAACNNGCGCUNU
```
"""
function randseq(rng::AbstractRNG, A::Alphabet, x, len::Integer)
    return rand!(rng, LongSequence{typeof(A)}(undef, len), x)
end

function Random.rand!(rng::AbstractRNG, seq::LongSequence{A}) where {A}
    x = default_sampler(A())
    if iscomplete(A()) && x === symbols(A())
        # Every bit pattern encodes a valid symbol, and all symbols are equally likely.
        rand!(rng, seq.data)
        return seq
    end
    return rand!(rng, seq, x)
end

# Draw individual symbols for offset sequences to preserve neighboring bits.
function Random.rand!(rng::AbstractRNG, seq::OffsetSeq)
    return rand!(rng, seq, default_sampler(Alphabet(seq)))
end

####################### Implementations #######################################

# As in Random, create the sampler once, then draw from it
Random.rand!(rng::AbstractRNG, seq::SeqOrView, x) = rand!(rng, seq, Sampler(rng, x))

# If given a sampler explicitly, just draw from that
function Random.rand!(rng::AbstractRNG, seq::SeqOrView, sp::Sampler)
    @inbounds for i in eachindex(seq)
        letter = rand(rng, sp)
        seq[i] = letter
    end
    return seq
end

# Start each nibble at A (0001). Independently shift its set bit by
# zero or one position, then by zero or two. Each one-hot encoding
# (0001, 0010, 0100, 1000) is therefore equally likely.
function random_nucleotide_word(mask::UInt64)
    nuc = 0x1111111111111111
    nuc = ((nuc & mask) << 1) | (nuc & ~mask)
    mask >>>= 1
    return ((nuc & mask) << 2) | (nuc & ~mask)
end

function Random.rand!(rng::AbstractRNG, seq::LongSequence{<:FourBitNucleotideAlphabet})
    data = seq.data
    rand!(rng, data)
    @inbounds for i in eachindex(data)
        data[i] = random_nucleotide_word(data[i])
    end
    return seq
end

############################ Aliases for convenience ########################
"""
    randdnaseq([rng::AbstractRNG], len::Integer)

Generate a random `LongSequence{DNAAlphabet{4}}` sequence of length `len`,
with bases sampled uniformly from [`A`, `C`, `G`, `T`].
"""
randdnaseq(rng::AbstractRNG, len::Integer) = randseq(rng, DNAAlphabet{4}(), len)

"""
    randrnaseq([rng::AbstractRNG], len::Integer)

Generate a random `LongSequence{RNAAlphabet{4}}` sequence of length `len`,
with bases sampled uniformly from [`A`, `C`, `G`, `U`].
"""
randrnaseq(rng::AbstractRNG, len::Integer) = randseq(rng, RNAAlphabet{4}(), len)

"""
    randaaseq([rng::AbstractRNG], len::Integer)

Generate a random `LongSequence{AminoAcidAlphabet}` sequence of length `len`,
with amino acids sampled uniformly from the 20 standard amino acids.
"""
randaaseq(rng::AbstractRNG, len::Integer) = randseq(rng, AminoAcidAlphabet(), len)
