# An immutable sequence with only the required methods.
struct ImmutableSeq <: BioSequence{RNAAlphabet{2}}
    codes::NTuple{3, UInt}
end
Base.length(::ImmutableSeq) = 3
Base.copy(x::ImmutableSeq) = x
BioSequences.encoded_data_eltype(::Type{ImmutableSeq}) = UInt
BioSequences.extract_encoded_element(x::ImmutableSeq, i::Integer) = x.codes[i]

# A mutable sequence that can neither be resized nor viewed.
struct FixedLengthSeq <: BioSequence{RNAAlphabet{2}}
    codes::Vector{UInt}
end
FixedLengthSeq(::UndefInitializer, n::Integer) = FixedLengthSeq(zeros(UInt, n))
Base.length(x::FixedLengthSeq) = length(x.codes)
BioSequences.encoded_data_eltype(::Type{FixedLengthSeq}) = UInt
BioSequences.extract_encoded_element(x::FixedLengthSeq, i::Integer) = x.codes[i]
BioSequences.encoded_setindex!(x::FixedLengthSeq, e::UInt, i::Integer) = x.codes[i] = e

@testset "Types of derived sequences" begin
    derived = [
        (x -> x[1:2]) => "CU",
        (x -> x[3:2]) => "",
        (x -> x[[true, false, true]]) => "CA",
        (x -> x[[3, 1]]) => "AC",
        (x -> x[Int[]]) => "",
        (x -> x[:]) => "CUA",
        empty => "",
        (x -> x * x) => "CUACUA",
        (x -> x^2) => "CUACUA",
        reverse => "AUC",
        complement => "GAU",
        reverse_complement => "UAG",
        (x -> filter(isGC, x)) => "C",
        (x -> map(identity, x)) => "CUA",
        ungap => "CUA",
    ]

    fixed = copyto!(FixedLengthSeq(undef, 3), rna"CUA")
    long = LongRNA{2}("CUA")
    resizable = ResizableSeq(long)
    for (x, T) in [
            fixed => FixedLengthSeq,
            BioSequences.region(fixed, 1:3) => FixedLengthSeq,
            long => LongRNA{2},
            view(long, 1:3) => LongRNA{2},
            resizable => typeof(resizable),
            view(resizable, 1:3) => LongRNA{2},
        ]
        @test @inferred(BioSequences.owning_type(x)) === T
        @test BioSequences.owning_type(typeof(x)) === T
        @test similar(x) isa T
        for (f, expected) in [derived; copy => "CUA"; canonical => "CUA"]
            y = @inferred f(x)
            @test y isa T
            @test String(y) == expected
        end
        @test @inferred(empty(typeof(x))) isa T
        @test isempty(empty(typeof(x)))
        @test shuffle(x) isa T
        @test String(x) == "CUA"
    end

    immutable = ImmutableSeq((1, 3, 0))
    @test copy(immutable) === immutable
    @test_throws MethodError similar(immutable)
    for (f, _) in derived
        @test_throws MethodError f(immutable)
    end

    # Defining similar must not change the type of other functions
    @eval Base.similar(::ImmutableSeq, n::Integer) = LongRNA{2}(undef, n)
    @test Base.invokelatest(similar, immutable) isa LongRNA{2}
    for (f, _) in derived
        @test_throws MethodError Base.invokelatest(f, immutable)
    end

    # x[:] follows range indexing
    @eval Base.getindex(x::ImmutableSeq, r::AbstractUnitRange{<:Integer}) = LongRNA{2}([x[i] for i in r])
    @test Base.invokelatest(getindex, immutable, :) == rna"CUA"
end

# Implementing resize! without isresizable does not make a type resizable
Base.resize!(::FixedLengthSeq, ::Int) = error("must not be called")

@testset "Resizability" begin
    fixed = copyto!(FixedLengthSeq(undef, 3), rna"CUA")
    long = LongRNA{2}("CUA")
    resizable = ResizableSeq(long)

    for x in (resizable, SimpleSeq(long))
        @test @inferred(BioSequences.isresizable(x))
        @test BioSequences.isresizable(typeof(x))
        @test String(push!(x, RNA_G)) == "CUAG"
    end

    for x in (fixed, BioSequences.region(fixed, 1:3), long, view(long, 1:3), view(resizable, 1:3))
        @test !@inferred(BioSequences.isresizable(x))
        @test !BioSequences.isresizable(typeof(x))
        for f in [
                empty!,
                x -> push!(x, RNA_A),
                pop!,
                x -> pushfirst!(x, RNA_A),
                popfirst!,
                x -> insert!(x, 2, RNA_A),
                x -> insert!(x, 4, RNA_A),
                x -> append!(x, rna"AC"),
                x -> deleteat!(x, 1),
                x -> deleteat!(x, 1:2),
                x -> filter!(isGC, x),
                x -> spliceinto!(x, 1, rna"AC"),
                x -> spliceinto!(x, 4, rna"AC"),
                x -> spliceinto!(x, 1:1, rna"AC"),
                x -> spliceinto!(x, 1:2, rna"A"),
            ]
            @test_throws "BioSequences.isresizable" f(x)
            @test String(x) == "CUA"
        end
        @test_throws DimensionMismatch copy!(x, rna"AC")
        @test_throws DimensionMismatch join!(x, [rna"AC", rna"AC"])
        @test String(x) == "CUA"

        # These do not change the length
        @test String(spliceinto!(x, 1:2, rna"AC")) == "ACA"
        @test String(copy!(x, rna"CUA")) == "CUA"
    end
end
