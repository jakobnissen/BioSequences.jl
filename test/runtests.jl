module TestBioSequences

using Test

using Random
using StableRNGs
using LinearAlgebra: normalize
using BioSymbols
using BioSequences
using MemoryViews: MemoryView, MutableMemoryView, ImmutableMemoryView
using StatsBase
using YAML
using Aqua

@testset "Aqua" begin
    Aqua.test_all(BioSequences)
end

# Test for the absence of ubound type parameters in the package
@test length(Test.detect_unbound_args(BioSequences, recursive = true)) == 0

@testset "Private field constructors" begin
    seq = dna"ACGT"
    re = biore"AC"d
    for (constructor, value) in (
            (LongSequence, seq),
            (ResizableSeq, ResizableSeq(seq)),
            (LongSubSeq, view(seq, 2:3)),
            (ExactSearchQuery, ExactSearchQuery(seq)),
            (ApproximateSearchQuery, ApproximateSearchQuery(seq)),
            (BioRegexMatch, match(re, seq)),
            (BioSequences.RE.RegexMatchIterator, eachmatch(re, seq)),
            (BioSequences.Search, BioSequences.search(DNA_A, seq)),
            (BioSequences.EncodeError, BioSequences.EncodeError(DNAAlphabet{2}(), DNA_N)),
        )
        fields = ntuple(i -> getfield(value, i), fieldcount(typeof(value)))
        @test !applicable(constructor, fields...)
        @test !applicable(typeof(value), fields...)
    end
    matrix = zeros(4, 2)
    @test !applicable(PFM{DNA, Float64}, matrix)
    @test !applicable(PWM{DNA, Float64}, matrix)
    pwm = PWM{DNA}(matrix)
    query = PWMSearchQuery(pwm, 1.0)
    @test !applicable(typeof(query), pwm, 1.0)
end

# Test utils not dependent on BioSymbols
include("utils.jl")
include("bit-manipulation.jl")

@testset "Alphabet" begin
    include("alphabet.jl")
end

@testset "BioSequences" begin
    include("biosequences/biosequence.jl")
    include("biosequences/indexing.jl")
    include("biosequences/ownership.jl")
    include("biosequences/misc.jl")
end

@testset "LongSequences" begin
    include("longsequences/basics.jl")
    include("recoding.jl")
    include("longsequences/conversion.jl")
    include("longsequences/seqview.jl")
    include("longsequences/hashing.jl")
    include("longsequences/words.jl")
    include("longsequences/iteration.jl")
    include("longsequences/mutability.jl")
    include("longsequences/resizable.jl")
    include("longsequences/aliasing.jl")
    include("longsequences/print.jl")
    include("longsequences/transformations.jl")
    include("longsequences/predicates.jl")
    include("longsequences/find.jl")
    include("longsequences/matching.jl")
    include("longsequences/randseq.jl")
    include("longsequences/shuffle.jl")
end
include("translation.jl")
include("counting.jl")

@testset "Search" begin
    include("search/ExactSearchQuery.jl")
    include("search/ApproximateSearchQuery.jl")
    include("search/regex.jl")
    include("search/pwm.jl")
end

end
