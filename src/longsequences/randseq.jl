###
### Random Sequence Generator
###
###
### Random LongSequence generator.
###
### This file is a part of BioJulia.
### License is MIT: https://github.com/BioJulia/BioSequences.jl/blob/master/LICENSE.md

import Random: Sampler, rand!, default_rng

"""
    SamplerUniform{T}

Uniform sampler of type `T`. Instantiate with a collection with eltype `T` containing
the elements to sample.

# Examples
```
julia> sp = SamplerUniform(rna"ACGU");
```
"""
struct SamplerUniform{T} <: Sampler{T}
    elems::Vector{T}

    function SamplerUniform{T}(elems) where {T}
        elemsvector = vec(collect(T, elems))
        if isempty(elemsvector)
            throw(ArgumentError("elements collection must be non-empty"))
        end
        return new(elemsvector)
    end
end

SamplerUniform(elems) = SamplerUniform{eltype(elems)}(elems)
Base.eltype(::Type{SamplerUniform{T}}) where {T} = T
Base.rand(rng::AbstractRNG, sp::SamplerUniform) = rand(rng, sp.elems)
Base.rand(sp::SamplerUniform) = rand(default_rng(), sp.elems)

const DEFAULT_DNA_SAMPLER = SamplerUniform(dna"ACGT")
const DEFAULT_RNA_SAMPLER = SamplerUniform(rna"ACGU")
const DEFAULT_AA_SAMPLER = SamplerUniform(aa"ACDEFGHIKLMNPQRSTVWY")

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
Random.rand!(seq::SeqOrView, sp::Sampler) = rand!(default_rng(), seq, sp)
randseq(A::Alphabet, len::Integer) = randseq(default_rng(), A, len)
randseq(A::Alphabet, sp::Sampler, len::Integer) = randseq(default_rng(), A, sp, len)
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
`symbols(A)`. To customize this distribution, specialize
`Random.rand!(rng::AbstractRNG, seq::LongSequence{A})`.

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
    randseq([rng::AbstractRNG], A::Alphabet, sp::Sampler, len::Integer)

Generate a LongSequence{A} of length `len` with elements drawn from
the given sampler.

# Examples
```
# Generate length-50 RNA with 4% chance of N, 24% for A, C, G, or U
julia> sp = SamplerWeighted(rna"ACGUN", fill(0.24, 4))
julia> seq = randseq(RNAAlphabet{4}(), sp, 50)
50nt RNA Sequence:
CUNGGGCCCGGGNAAACGUGGUACACCCUGUUAAUAUCAACNNGCGCUNU
```
"""
function randseq(rng::AbstractRNG, A::Alphabet, sp::Sampler, len::Integer)
    return rand!(rng, LongSequence{typeof(A)}(undef, len), sp)
end

function Random.rand!(rng::AbstractRNG, seq::LongSequence{A}) where {A}
    if iscomplete(A())
        # Every bit pattern encodes a valid symbol.
        rand!(rng, seq.data)
        return seq
    end
    return rand!(rng, seq, SamplerUniform{eltype(A())}(symbols(A())))
end

# Draw individual symbols for offset sequences to preserve neighboring bits.
function Random.rand!(rng::AbstractRNG, seq::OffsetSeq)
    return rand!(rng, seq, SamplerUniform(symbols(Alphabet(seq))))
end

Random.rand!(rng::AbstractRNG, seq::OffsetSeq{AminoAcidAlphabet}) = rand!(rng, seq, DEFAULT_AA_SAMPLER)
Random.rand!(rng::AbstractRNG, seq::OffsetSeq{<:DNAAlphabet}) = rand!(rng, seq, DEFAULT_DNA_SAMPLER)
Random.rand!(rng::AbstractRNG, seq::OffsetSeq{<:RNAAlphabet}) = rand!(rng, seq, DEFAULT_RNA_SAMPLER)

####################### Implementations #######################################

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

Random.rand!(rng::AbstractRNG, seq::LongAA) = rand!(rng, seq, DEFAULT_AA_SAMPLER)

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
