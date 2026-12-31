@testset "Constructing empty sequences" begin
    @test isempty(LongDNA{4}())
    @test isempty(LongRNA{4}())
    @test isempty(LongAA())
end

@testset "Constructing uninitialized sequences" begin
    @test isa(LongSequence{DNAAlphabet{2}}(undef, 0), LongSequence)
    @test isa(LongSequence{DNAAlphabet{4}}(undef, 10), LongSequence)
    @test isa(LongSequence{RNAAlphabet{2}}(undef, 0), LongSequence)
    @test isa(LongSequence{RNAAlphabet{4}}(undef, 10), LongSequence)
    @test isa(LongSequence{AminoAcidAlphabet}(undef, 10), LongSequence)

    @test_throws ArgumentError LongSequence{DNAAlphabet{2}}(undef, -1)
    @test_throws ArgumentError LongSequence{DNAAlphabet{4}}(undef, -1)
    @test_throws ArgumentError LongSequence{RNAAlphabet{2}}(undef, -1)
    @test_throws ArgumentError LongSequence{RNAAlphabet{4}}(undef, -1)
    @test_throws ArgumentError LongSequence{AminoAcidAlphabet}(undef, -1)
end

@testset "Conversion from/to strings" begin
    # Check that sequences in strings survive round trip conversion:
    #   String → LongSequence → String
    function test_string_construction(A::Type, seq::AbstractString)
        @test String(LongSequence{A}(seq)) == uppercase(seq)
    end

    function test_string_parse(A::Type, seq::AbstractString)
        @test parse(LongSequence{A}, seq) == LongSequence{A}(seq)
    end

    for len in [0, 1, 3, 10, 32, 100]
        test_string_construction(DNAAlphabet{4}, random_dna(len))
        test_string_construction(DNAAlphabet{4}, SubString(random_dna(len), 1:len))
        test_string_construction(DNAAlphabet{4}, lowercase(random_dna(len)))
        test_string_construction(RNAAlphabet{4}, lowercase(random_rna(len)))
        test_string_construction(RNAAlphabet{4}, random_rna(len))
        test_string_construction(AminoAcidAlphabet, random_aa(len))
        test_string_construction(AminoAcidAlphabet, lowercase(random_aa(len)))

        test_string_parse(DNAAlphabet{4}, random_dna(len))
        test_string_parse(DNAAlphabet{4}, SubString(random_dna(len), 1:len))
        test_string_parse(DNAAlphabet{4}, lowercase(random_dna(len)))
        test_string_parse(RNAAlphabet{4}, lowercase(random_rna(len)))
        test_string_parse(RNAAlphabet{4}, random_rna(len))
        test_string_parse(AminoAcidAlphabet, random_aa(len))
        test_string_parse(AminoAcidAlphabet, lowercase(random_aa(len)))

        probs = [0.25, 0.25, 0.25, 0.25, 0.0]
        test_string_construction(DNAAlphabet{2}, random_dna(len, probs))
        test_string_construction(DNAAlphabet{2}, lowercase(random_dna(len, probs)))
        test_string_construction(RNAAlphabet{2}, random_rna(len, probs))
        test_string_construction(RNAAlphabet{2}, lowercase(random_rna(len, probs)))

        test_string_parse(DNAAlphabet{2}, random_dna(len, probs))
        test_string_parse(DNAAlphabet{2}, lowercase(random_dna(len, probs)))
        test_string_parse(RNAAlphabet{2}, random_rna(len, probs))
        test_string_parse(RNAAlphabet{2}, lowercase(random_rna(len, probs)))
    end

    # non-standard string literal
    @test isa(dna"ACGTMRWSYKVHDBN-", LongDNA{4})
    @test isa(rna"ACGUMRWSYKVHDBN-", LongRNA{4})
    @test isa(aa"ARNDCQEGHILKMFPSTWYVBJZXOU*-", LongAA)

    # Non-nucleotide characters should throw
    @test_throws Exception LongDNA{4}("ACCNNCATTTTTTAGATXATAG")
    @test_throws Exception LongRNA{4}("ACCNNCATTTTTTAGATXATAG")
    @test_throws Exception LongAA("ATGHLMY@ZACAGNM")

    # LazyString from BioSequence
    @static if VERSION >= v"1.8"
        @test string(LazyString(aa"MQLLCP")) == "MQLLCP"
    end
end

@testset "Construction from vectors" begin
    function test_vector_construction(A, seq::AbstractString)
        T = eltype(A)
        xs = T[convert(T, c) for c in seq]
        @test LongSequence{A}(xs) == LongSequence{A}(seq)
    end

    # Construct from abstract vector
    @test_throws ArgumentError LongDNA{4}(0x61:0x64)
    @test_throws ArgumentError LongDNA{4}(view(0x61:0x64, 3:4))
    @test_throws ArgumentError LongRNA{2}(0x61:0x61)
    LongDNA{4}(Test.GenericString("AGCTMYWK")) == LongDNA{4}("AGCTMYWK")
    LongAA(Test.GenericString("KMSPIYT")) == LongAA("KMSPIYT")

    for len in [0, 1, 10, 32, 1000]
        test_vector_construction(DNAAlphabet{4}, random_dna(len))
        test_vector_construction(RNAAlphabet{4}, random_rna(len))
        test_vector_construction(AminoAcidAlphabet, random_aa(len))

        probs = [0.25, 0.25, 0.25, 0.25, 0.0]
        test_vector_construction(DNAAlphabet{2}, random_dna(len, probs))
        test_vector_construction(RNAAlphabet{2}, random_rna(len, probs))
    end
end

@testset "Encode_copy!" begin
    # Note: Other packages use this function, so we need to test it
    # Even though this is NOT exported or part of the API in a normal sense
    function test_copyto!(dst::LongSequence, doff, src, soff, N)
        BioSequences.copyto!(dst, doff, src, soff, N)
        @test String(dst[doff:(doff + N - 1)]) == String(src[soff:(soff + N - 1)])
    end

    probs = [0.25, 0.25, 0.25, 0.25]
    for len in [0, 1, 10, 100]
        for f in [identity, Vector{Char}]
            test_copyto!(LongSequence{DNAAlphabet{2}}(undef, len), 1, f(random_dna(len, probs)), 1, len)
            test_copyto!(LongSequence{RNAAlphabet{2}}(undef, len), 1, f(random_rna(len, probs)), 1, len)
            test_copyto!(LongSequence{DNAAlphabet{4}}(undef, len), 1, f(random_dna(len)), 1, len)
            test_copyto!(LongSequence{RNAAlphabet{4}}(undef, len), 1, f(random_rna(len)), 1, len)
            test_copyto!(LongSequence{AminoAcidAlphabet}(undef, len), 1, f(random_aa(len)), 1, len)
        end
    end

    for len in [10, 32, 100]
        for f in [identity, Vector{Char}]
            test_copyto!(LongSequence{DNAAlphabet{2}}(undef, len + 7), 5, f(random_dna(len + 11, probs)), 3, len)
            test_copyto!(LongSequence{RNAAlphabet{2}}(undef, len + 7), 5, f(random_rna(len + 11, probs)), 3, len)
            test_copyto!(LongSequence{DNAAlphabet{4}}(undef, len + 7), 5, f(random_dna(len + 11)), 3, len)
            test_copyto!(LongSequence{RNAAlphabet{4}}(undef, len + 7), 5, f(random_rna(len + 11)), 3, len)
            test_copyto!(LongSequence{AminoAcidAlphabet}(undef, len + 7), 5, f(random_aa(len + 11)), 3, len)
        end
    end
end

@testset "Sequence conversion preserves identity" begin
    seq = dna"ACGT"
    sequences = (seq, ResizableSeq(seq), view(seq, :), LongDNA{2}(seq), rna"ACGU")
    for x in sequences
        @test convert(typeof(x), x) === x
        for y in sequences
            typeof(x) === typeof(y) && continue
            @test_throws MethodError convert(typeof(y), x)
        end
    end
    packed = LongDNA{2}(seq)
    @test_throws MethodError push!(LongDNA{4}[], packed)
    mixed = [packed, seq]
    @test mixed[1] === packed
    @test mixed[2] === seq
end

@testset "Conversion between 2-bit and 4-bit encodings" begin
    function test_conversion(A1, A2, seq)
        @test LongSequence{A1}(LongSequence{A2}(seq)) == LongSequence{A1}(seq)
    end

    test_conversion(DNAAlphabet{2}, DNAAlphabet{4}, "")
    test_conversion(DNAAlphabet{4}, DNAAlphabet{2}, "")
    test_conversion(RNAAlphabet{4}, RNAAlphabet{2}, "")
    test_conversion(RNAAlphabet{2}, RNAAlphabet{4}, "")

    test_conversion(DNAAlphabet{2}, DNAAlphabet{4}, "ACGT")
    test_conversion(DNAAlphabet{4}, DNAAlphabet{2}, "ACGT")
    test_conversion(RNAAlphabet{4}, RNAAlphabet{2}, "ACGU")
    test_conversion(RNAAlphabet{2}, RNAAlphabet{4}, "ACGU")

    test_conversion(DNAAlphabet{2}, DNAAlphabet{4}, "ACGT"^100)
    test_conversion(DNAAlphabet{4}, DNAAlphabet{2}, "ACGT"^100)
    test_conversion(RNAAlphabet{4}, RNAAlphabet{2}, "ACGU"^100)
    test_conversion(RNAAlphabet{2}, RNAAlphabet{4}, "ACGU"^100)

    # ambiguous nucleotides cannot be stored in 2-bit encoding
    EncodeError = BioSequences.EncodeError
    @test_throws EncodeError LongDNA{2}(dna"AN")
    @test_throws EncodeError LongRNA{2}(rna"AN")
end

@testset "Conversion between RNA and DNA" begin
    @test LongRNA{4}(LongDNA{4}("ACGTN")) == rna"ACGUN"
    @test LongDNA{4}(LongRNA{4}("ACGUN")) == dna"ACGTN"
end
