# Note: This test suite has many hard coded values in it.
# While that is normally a bad idea, we need to guarantee reproducible results
# when using the same seed.

global SEED = 0 # Do not change this
struct MyAlphabet <: Alphabet end
struct CompleteAlphabet <: Alphabet end

struct FixedDrawRNG <: AbstractRNG
    draw::Float64
end
Random.rand(rng::FixedDrawRNG) = rng.draw

@testset "Random LongSequences" begin
    function test_sampler(sampler, seed, elements, firstten, T)
        rng = StableRNG(seed)
        sampled1 = [rand(rng, sampler) for i in 1:1000]
        sampled2 = rand(StableRNG(seed), sampler, 1000)
        @test sampled1 == sampled2
        @test Set(sampled1) == Set(T[convert(T, i) for i in elements])
        @test eltype(sampler) == T
        @test eltype(firstten) == T
        @test rand(StableRNG(seed), sampler, 10) == firstten
    end

    function test_isseq(seq, alphabettype, len)
        @test seq isa LongSequence{alphabettype}
        @test length(seq) == len
    end

    @testset "Sampling from sequences" begin
        for seq in (dna"ACGW", rna"ACGW", aa"ACGW", LongDNA{2}("ACG"), view(dna"TTACGTT", 3:5), ResizableSeq(dna"ACG"))
            symbols = collect(seq)
            drawn = rand(StableRNG(SEED), seq, 1000)
            @test drawn isa Vector{eltype(seq)}
            @test drawn == rand(StableRNG(SEED), symbols, 1000)
            @test Set(drawn) == Set(symbols)

            # Single draws do not copy the sequence, but must give the same symbols
            rng = StableRNG(SEED)
            @test [rand(rng, seq) for i in 1:1000] == drawn
            @test rand(seq) in symbols
        end

        @test_throws ArgumentError rand(dna"")
        @test_throws ArgumentError rand(dna"", 2)
    end

    @testset "SamplerWeighted" begin
        # Must have one less weight than elements
        @test_throws ArgumentError SamplerWeighted{DNA}([DNA_A], [0.5])
        @test_throws ArgumentError SamplerWeighted{DNA}([DNA_A, DNA_C], [0.5, 0.5])
        @test_throws ArgumentError SamplerWeighted{DNA}([DNA_A], [0.5, 0.5])

        # Weights cannot exceed one
        @test_throws ArgumentError SamplerWeighted{DNA}([DNA_A, DNA_C], [1.1])
        @test_throws ArgumentError SamplerWeighted{DNA}([DNA_A, DNA_C, DNA_G], [1.00001, 0.0])

        # Weights cannot be negative
        @test_throws ArgumentError SamplerWeighted{DNA}([DNA_A, DNA_C, DNA_G], [0.5, -0.001])
        @test_throws ArgumentError SamplerWeighted{DNA}([DNA_A, DNA_C, DNA_A], [1.1, -0.2])

        @test_throws ArgumentError SamplerWeighted(dna"AC", [NaN])
        @test_throws ArgumentError SamplerWeighted(dna"ACG", [0.6, 0.5])

        # Exact cutoffs belong to the next nonempty interval.
        s = SamplerWeighted(dna"ACGT", [0.0, 0.25, 0.0])
        @test rand(FixedDrawRNG(0.0), s) == DNA_C
        @test rand(FixedDrawRNG(prevfloat(0.25)), s) == DNA_C
        @test rand(FixedDrawRNG(0.25), s) == DNA_T
        @test rand(FixedDrawRNG(prevfloat(1.0)), SamplerWeighted(dna"AC", [1.0])) == DNA_A
        @test rand(FixedDrawRNG(0.0), SamplerWeighted(dna"A", [])) == DNA_A

        # Sequential accumulation can round below one even with the remainder included.
        s = SamplerWeighted(1:1028, fill(0.9 / 1027, 1027))
        @test rand(FixedDrawRNG(prevfloat(1.0)), s) == 1028

        sampler = SamplerWeighted{DNA}([DNA_N, DNA_C, DNA_W, DNA_T], [0.1, 0.2, 0.3])
        firstten = DNA[DNA_C, DNA_N, DNA_T, DNA_T, DNA_T, DNA_N, DNA_W, DNA_C, DNA_W, DNA_N]
        test_sampler(sampler, 0, sampler.elems, firstten, DNA)

        sampler = SamplerWeighted{RNA}([DNA_N, DNA_C, DNA_W, DNA_T], [0.15, 0.5, 0.2])
        firstten = RNA[RNA_C, RNA_N, RNA_U, RNA_W, RNA_U, RNA_N, RNA_C, RNA_C, RNA_C, RNA_N]
        test_sampler(sampler, 0, sampler.elems, firstten, RNA)

        @test_throws MethodError s = SamplerWeighted{AminoAcid}([DNA_A, DNA_C], [0.1])

        # Casual test to see that it can use the global RNG automatically
        sampler = SamplerWeighted{RNA}([DNA_N, DNA_C, DNA_W, DNA_T], [0.15, 0.5, 0.2])
        @test typeof(rand(sampler)) == RNA

    end # SamplerWeighted

    @testset "randseq Sampler" begin
        # Cannot instantiate < 0-length seq
        @test_throws ArgumentError randseq(DNAAlphabet{2}(), dna"ACG", -1)
        @test_throws ArgumentError randseq(AminoAcidAlphabet(), aa"VTW", -1)
        @test_throws ArgumentError randseq(RNAAlphabet{4}(), SamplerWeighted(dna"ACG", ones(2) / 3), -1)

        # CAN make empty sequence with mismatching alphabets
        # Or with matching alphabets
        @test randseq(DNAAlphabet{2}(), aa"AV", 0) == LongSequence{DNAAlphabet{2}}()
        @test randseq(DNAAlphabet{2}(), rna"U", 2) == LongSequence{DNAAlphabet{2}}(dna"TT")

        # Cannot make nonzero sequence with mismatching alphabets
        @test_throws MethodError randseq(RNAAlphabet{4}(), aa"AV", 1)
        @test_throws MethodError randseq(AminoAcidAlphabet(), dna"ACG", 10)

        # A few samplings
        sampler = aa"TVVWYAEDK"
        @test randseq(StableRNG(SEED), AminoAcidAlphabet(), sampler, 10) == aa"VEVTKTTADY"

        sampler = dna"TGAWYKN"
        @test randseq(StableRNG(SEED), DNAAlphabet{4}(), sampler, 10) == dna"GWNGGGKTTT"

        sampler = SamplerWeighted(rna"UGCMKYN", [0.1, 0.05, 0.2, 0.15, 0.15, 0.2])
        @test randseq(StableRNG(SEED), DNAAlphabet{4}(), sampler, 10) == dna"CTNYNTKCMT"

        # Casual tests to see that it can use the global RNG automatically
        sampler = aa"TVVWYAEDK"
        seq = randseq(AminoAcidAlphabet(), sampler, 25)
        test_isseq(seq, AminoAcidAlphabet, 25)

        sampler = SamplerWeighted(rna"UGCMKYN", [0.1, 0.05, 0.2, 0.15, 0.15, 0.2])
        seq = randseq(RNAAlphabet{4}(), sampler, 25)
        test_isseq(seq, RNAAlphabet{4}, 25)

        sampler = dna"AGC"
        seq = randseq(DNAAlphabet{2}(), sampler, 25)
        test_isseq(seq, DNAAlphabet{2}, 25)

        # Test that rand! correctly works
        seq = LongDNA{4}("ATGCTAMWKSSWKHHNNNATVVCGATADGCTTWWSYKMMNKATCGACTAYSWTACCCGATC")
        Random.rand!(seq)
        @test Set(seq) == Set(symbols(DNAAlphabet{2}()))

        @test Random.rand!(seq, sampler) === seq
        @test Set(seq) == Set([DNA_A, DNA_G, DNA_C])

        # Any collection can be used, and gives the same symbols
        expected = randseq(StableRNG(SEED), DNAAlphabet{4}(), dna"TGAWYKN", 100)
        for x in (collect(dna"TGAWYKN"), Tuple(dna"TGAWYKN"), "TGAWYKN", rna"UGAWYKN")
            @test randseq(StableRNG(SEED), DNAAlphabet{4}(), x, 100) == expected
        end
        @test_throws ArgumentError randseq(DNAAlphabet{4}(), DNA[], 5)

        # Draw from the symbols in the sequence before it is modified
        seq = dna"ACGTWN"^20
        expected = rand!(StableRNG(SEED), copy(seq), collect(seq))
        @test rand!(StableRNG(SEED), seq, seq) == expected
    end # randseq Sampler

    @testset "Four-bit nucleotide generation" begin
        # Pack each possible input nibble once, then check the output frequencies.
        word = BioSequences.random_nucleotide_word(0xfedcba9876543210)
        nibbles = [(word >> shift) & 0x0f for shift in 0:4:60]
        for base in (1, 2, 4, 8)
            @test count(==(base), nibbles) == 4
        end
    end

    @testset "Unaligned random fills" begin
        for seq in (dna"N"^40, rna"N"^40)
            original = copy(seq)
            region = view(seq, 4:35)
            @test rand!(StableRNG(SEED), region) === region
            @test all(iscertain, region)
            @test seq[1:3] == original[1:3]
            @test seq[36:40] == original[36:40]
        end
    end

    @testset "randseq" begin
        sampler = aa"ACDEFGHIKLMNPQRSTVWY"
        automatic = randseq(StableRNG(SEED), AminoAcidAlphabet(), 1000)
        manual = randseq(StableRNG(SEED), AminoAcidAlphabet(), sampler, 1000)
        @test automatic == manual
        @test Set(automatic) == Set(aa"ACDEFGHIKLMNPQRSTVWY")

        @test randseq(StableRNG(SEED), DNAAlphabet{4}(), 20) == dna"CTCTTCGTATGCCGTACCGT"
        @test randseq(StableRNG(SEED), DNAAlphabet{2}(), 20) == dna"CATCCGCTCCTAGGCCATTT"

        @test randseq(StableRNG(SEED), RNAAlphabet{4}(), 20) == rna"CUCUUCGUAUGCCGUACCGU"
        @test randseq(StableRNG(SEED), RNAAlphabet{2}(), 20) == rna"CAUCCGCUCCUAGGCCAUUU"

        # Casual tests to see that it can use the global RNG automatically
        seq = randseq(DNAAlphabet{2}(), 100)
        test_isseq(seq, DNAAlphabet{2}, 100)

        seq = randseq(RNAAlphabet{4}(), 100)
        test_isseq(seq, RNAAlphabet{4}, 100)

        seq = randseq(AminoAcidAlphabet(), 100)
        test_isseq(seq, AminoAcidAlphabet, 100)
    end # randseq

    @testset "Simple constructors" begin
        manual = randseq(StableRNG(SEED), AminoAcidAlphabet(), 100)
        automatic = randaaseq(StableRNG(SEED), 100)
        @test automatic == manual

        manual = randseq(StableRNG(SEED), DNAAlphabet{4}(), 100)
        automatic = randdnaseq(StableRNG(SEED), 100)
        @test automatic == manual

        manual = randseq(StableRNG(SEED), RNAAlphabet{4}(), 100)
        automatic = randrnaseq(StableRNG(SEED), 100)
        @test automatic == manual

        # Casual tests to see that it can use the global RNG automatically
        seq = randdnaseq(10)
        test_isseq(seq, DNAAlphabet{4}, 10)

        seq = randrnaseq(10)
        test_isseq(seq, RNAAlphabet{4}, 10)

        seq = randaaseq(10)
        test_isseq(seq, AminoAcidAlphabet, 10)
    end # simple constructors

    @testset "Custom alphabet" begin
        Base.length(A::MyAlphabet) = 6
        BioSequences.symbols(A::MyAlphabet) = (DNA_A, DNA_C, DNA_G, DNA_T, RNA_U, DNA_N)
        BioSequences.BitsPerSymbol(A::MyAlphabet) = BioSequences.BitsPerSymbol{8}()
        BioSequences.tryencode(A::MyAlphabet, x::DNA) = reinterpret(UInt8, x)
        BioSequences.tryencode(A::MyAlphabet, x::RNA) = reinterpret(UInt8, x) | 0x10
        Base.eltype(A::MyAlphabet) = NucleicAcid

        function BioSequences.decode(A::MyAlphabet, x::UInt64)
            uint = UInt8(x)
            if uint & 0x10 == 0x10
                return reinterpret(RNA, uint & 0x0f)
            else
                return reinterpret(DNA, uint)
            end
        end

        seq = randseq(MyAlphabet(), 1000)
        @test typeof(seq) == LongSequence{MyAlphabet}
        @test length(seq) == 1000
        @test Set(seq) == Set(symbols(MyAlphabet()))

        # All sequence types use the default sampler
        BioSequences.default_sampler(::MyAlphabet) = (DNA_A, RNA_U)
        for seq in (
                LongSequence{MyAlphabet}(undef, 100),
                ResizableSeq{MyAlphabet}(undef, 100),
                view(LongSequence{MyAlphabet}(undef, 103), 3:102),
            )
            @test Set(rand!(seq)) == Set([DNA_A, RNA_U])
        end
        @test Set(randseq(MyAlphabet(), 100)) == Set([DNA_A, RNA_U])
    end # Custom Alphabet

    @testset "Default sampler of a complete alphabet" begin
        # Without a custom sampler, this alphabet could be filled with random bits
        BioSequences.symbols(::CompleteAlphabet) = symbols(DNAAlphabet{2}())
        BioSequences.BitsPerSymbol(::CompleteAlphabet) = BioSequences.BitsPerSymbol{2}()
        BioSequences.tryencode(::CompleteAlphabet, x::DNA) = BioSequences.tryencode(DNAAlphabet{2}(), x)
        BioSequences.decode(::CompleteAlphabet, x::UInt) = BioSequences.decode(DNAAlphabet{2}(), x)
        Base.eltype(::Type{CompleteAlphabet}) = DNA

        @test BioSequences.iscomplete(CompleteAlphabet())
        @test Set(randseq(CompleteAlphabet(), 200)) == Set(dna"ACGT")
        BioSequences.default_sampler(::CompleteAlphabet) = dna"AT"
        @test Set(randseq(CompleteAlphabet(), 200)) == Set(dna"AT")
    end
end # Entire Random LongSequences testset
