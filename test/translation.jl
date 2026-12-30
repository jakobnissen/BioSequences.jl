@testset "Translation" begin
    # Resolve a triplet independently by scanning the 64 canonical codons.
    function reference_aa(code, codon)
        any(isgap, codon) && return AA_Gap
        aas = Set(aa for (key, aa) in code if all(map(iscompatible, key, codon)))
        length(aas) == 1 && return only(aas)
        aas == Set((AA_N, AA_D)) && return AA_B
        aas == Set((AA_I, AA_L)) && return AA_J
        aas == Set((AA_Q, AA_E)) && return AA_Z
        return AA_X
    end

    standard_genetic_code_dict = let
        d_ = Dict{String, Char}(
            "AAA" => 'K', "AAC" => 'N', "AAG" => 'K', "AAU" => 'N',
            "ACA" => 'T', "ACC" => 'T', "ACG" => 'T', "ACU" => 'T',
            "AGA" => 'R', "AGC" => 'S', "AGG" => 'R', "AGU" => 'S',
            "AUA" => 'I', "AUC" => 'I', "AUG" => 'M', "AUU" => 'I',
            "CAA" => 'Q', "CAC" => 'H', "CAG" => 'Q', "CAU" => 'H',
            "CCA" => 'P', "CCC" => 'P', "CCG" => 'P', "CCU" => 'P',
            "CGA" => 'R', "CGC" => 'R', "CGG" => 'R', "CGU" => 'R',
            "CUA" => 'L', "CUC" => 'L', "CUG" => 'L', "CUU" => 'L',
            "GAA" => 'E', "GAC" => 'D', "GAG" => 'E', "GAU" => 'D',
            "GCA" => 'A', "GCC" => 'A', "GCG" => 'A', "GCU" => 'A',
            "GGA" => 'G', "GGC" => 'G', "GGG" => 'G', "GGU" => 'G',
            "GUA" => 'V', "GUC" => 'V', "GUG" => 'V', "GUU" => 'V',
            "UAA" => '*', "UAC" => 'Y', "UAG" => '*', "UAU" => 'Y',
            "UCA" => 'S', "UCC" => 'S', "UCG" => 'S', "UCU" => 'S',
            "UGA" => '*', "UGC" => 'C', "UGG" => 'W', "UGU" => 'C',
            "UUA" => 'L', "UUC" => 'F', "UUG" => 'L', "UUU" => 'F',
        )
        code = Dict(map(RNA, Tuple(k)) => AminoAcid(v) for (k, v) in d_)
        result = Dict(
            join(k) => Char(reference_aa(code, k))
                for k in Iterators.product(alphabet(RNA), alphabet(RNA), alphabet(RNA))
        )
        for (k, v) in result
            if 'U' in k
                result[replace(k, 'U' => 'T')] = v
            end
        end
        result
    end

    function string_translate(seq::AbstractString)
        @assert length(seq) % 3 == 0
        aaseq = Vector{Char}(undef, div(length(seq), 3))
        for i in 1:3:(length(seq) - 3 + 1)
            aaseq[div(i, 3) + 1] = standard_genetic_code_dict[seq[i:(i + 2)]]
        end
        return String(aaseq)
    end

    @testset "GeneticCode" begin
        code = ncbi_trans_table[1]
        @test code isa AbstractDict{NTuple{3, RNA}, AminoAcid}
        @test length(code) == 64
        @test code[RNA_A, RNA_U, RNA_G] == AA_M
        @test code[(RNA_U, RNA_G, RNA_A)] == AA_Term
        @test collect(code) == collect(pairs(code))
        @test collect(values(code)) == [code[key] for key in keys(code)]
        for (key, aa) in code
            @test Char(aa) == standard_genetic_code_dict[join(key)]
        end
        for key in (
                UInt64(0), (RNA_G, RNA_C, RNA_N), (RNA_Gap, RNA_C, RNA_A),
                (DNA_A, DNA_T, DNA_G), (reinterpret(RNA, 0x10), RNA_A, RNA_A),
            )
            @test !haskey(code, key)
            @test get(code, key, nothing) === nothing
            @test_throws KeyError code[key]
            @test_throws ArgumentError GeneticCode("Invalid", [key => AA_M])
        end
        d = Dict(code)
        @test GeneticCode("Copy", (k => v for (k, v) in d)) == code
        @test_throws ArgumentError GeneticCode("Invalid", code.tbl)
        @test_throws ArgumentError GeneticCode("Duplicate", [collect(code); first(code)])
        delete!(d, (RNA_U, RNA_G, RNA_A))
        @test_throws "UGA" GeneticCode("Missing", d)
        for aa in (AA_B, AA_J, AA_Z, AA_X, AA_Gap, reinterpret(AminoAcid, 0xff))
            d[RNA_U, RNA_G, RNA_A] = aa
            @test_throws ArgumentError GeneticCode("Invalid", d)
        end
        d[RNA_U, RNA_G, RNA_A] = AA_U
        d[RNA_U, RNA_A, RNA_G] = AA_O
        custom = GeneticCode("Custom", d)
        @test translate(dna"TGATAG"; code = custom) == aa"UO"
        @test translate(dna"TAR"; code = custom) == aa"X"
        @test translate(dna"TAR") == aa"*"
        @test translate(dna"TGATAG") == aa"**"
        @test occursin("UGA: U", repr("text/plain", custom))
    end

    @testset "NCBI tables" begin
        @test ncbi_trans_table isa AbstractDict{Int, GeneticCode}
        @test ncbi_trans_table[1] === BioSequences.standard_genetic_code
        @test collect(keys(ncbi_trans_table)) == [1:6; 9:16; 21:25]
        @test length(ncbi_trans_table) == 19
        @test translate(rna"UGA"; code = ncbi_trans_table[0x02]) == aa"W"
        for id in (0, 7, 26, typemax(UInt), :invalid)
            @test !haskey(ncbi_trans_table, id)
            @test get(ncbi_trans_table, id, nothing) === nothing
            @test_throws KeyError ncbi_trans_table[id]
        end
        @test occursin("1. The Standard Code", repr(ncbi_trans_table))
    end

    @testset "Single codons" begin
        @test translate((DNA_T, DNA_G, DNA_A); code = ncbi_trans_table[2]) == AA_W
        @test translate((RNA_G, RNA_C, RNA_N); allow_ambiguous_aa = false) == AA_A
        @test translate((DNA_A, DNA_A, DNA_N)) == AA_X
        @test_throws TranslationError(0, 3, BioSequences.AMBIGUOUS_TRANSLATION) translate(
            (RNA_A, RNA_A, RNA_N); allow_ambiguous_aa = false
        )
        @test_throws TranslationError(0, 2, BioSequences.GAP_IN_CODON) translate(
            (DNA_N, DNA_Gap, DNA_Gap); allow_ambiguous_aa = false
        )
        @test_throws ArgumentError translate((reinterpret(RNA, 0x10), RNA_A, RNA_A))
    end

    @testset "All triplets" begin
        src = rna"AAA"
        dst = aa"A"
        for code in values(ncbi_trans_table)
            for codon in Iterators.product(alphabet(RNA), alphabet(RNA), alphabet(RNA))
                src[1], src[2], src[3] = codon
                aa = reference_aa(code, codon)
                isgap(aa) || @test translate(codon; code) == aa
                for allow_ambiguous_aa in (true, false)
                    result = try_translate!(dst, src; code, allow_ambiguous_aa)
                    if isgap(aa)
                        @test result === TranslationError(0, findfirst(isgap, codon), BioSequences.GAP_IN_CODON)
                    elseif !allow_ambiguous_aa && !iscertain(aa)
                        @test result === TranslationError(0, findfirst(!iscertain, codon), BioSequences.AMBIGUOUS_TRANSLATION)
                    else
                        @test result === dst && dst[1] == aa
                    end
                end
            end
        end
    end

    @testset "Offset views" begin
        for N in (2, 4)
            src = LongDNA{N}("C" * "ATGGCT"^8 * "T")
            dst = LongAA("K"^18)
            v = view(dst, 2:17)
            @test translate!(v, view(src, 2:49)) === v
            @test dst == LongAA("K" * "MA"^8 * "K")
        end
    end

    @testset "Translation failures" begin
        @test isbitstype(TranslationError)
        dst = ResizableSeq(aa"KKK")
        for seq in (dna"G-GT", rna"AG", LongDNA{2}("AAAAA"))
            err = TranslationError(0, length(seq) < 3 ? 1 : 4, BioSequences.INCOMPLETE_CODON)
            @test try_translate!(dst, seq) === err
            @test_throws err translate!(dst, seq)
            @test_throws err translate(seq)
            @test dst == aa"KKK"
            @test try_translate!(aa"", seq) === err
        end
        @test_throws DimensionMismatch try_translate!(aa"", dna"ATG")
        for (seq, index, kind) in (
                (rna"GUG-AA", 4, BioSequences.GAP_IN_CODON),
                (view(dna"AGTGN-A", 2:7), 5, BioSequences.GAP_IN_CODON),
                (dna"GTGAA-", 6, BioSequences.GAP_IN_CODON),
                (rna"GUGNAA", 4, BioSequences.AMBIGUOUS_TRANSLATION),
                (dna"GTGANN", 5, BioSequences.AMBIGUOUS_TRANSLATION),
                (rna"GUGAAN", 6, BioSequences.AMBIGUOUS_TRANSLATION),
            )
            err = TranslationError(1, index, kind)
            opts = (; allow_ambiguous_aa = false)
            @test try_translate!(dst, seq; opts...) === err
            @test length(dst) == 2 && dst[1] == AA_V
            @test_throws err translate!(dst, seq; opts...)
            @test_throws err translate(seq; opts...)
            @test occursin("nucleotide $index", sprint(showerror, err))
        end
        @test try_translate!(dst, dna"---") === TranslationError(0, 1, BioSequences.GAP_IN_CODON)
        @test try_translate!(dst, rna"GCN"; allow_ambiguous_aa = false) === dst
        @test dst == aa"A"
        @test try_translate!(dst, LongRNA{2}("GUG")) === dst
        @test dst == aa"V"
        @test try_translate!(dst, dna"") === dst
        @test isempty(dst)
    end

    # Test translation values
    sampler = SamplerWeighted(rna"ACGUMRSVWYHKDBN", [fill(0.2, 4); fill(0.018181818, 10)])
    for len in [3, 9, 54, 102]
        for A in [DNAAlphabet{4}(), RNAAlphabet{4}()]
            for attempt in 1:25
                seq = randseq(A, sampler, len)
                @test string(translate(seq)) == string_translate(string(seq))
                for window in [1:3, 5:13, 11:67]
                    checkbounds(Bool, eachindex(seq), window) || continue
                    v = view(seq, window)
                    @test string(translate(v)) == string_translate(string(v))
                end
            end
        end
        for A in [DNAAlphabet{2}(), RNAAlphabet{2}()]
            seq = randseq(A, len)
            @test string(translate(seq)) == string_translate(string(seq))
        end
    end

    # ambiguous codons
    @test translate(rna"YUGMGG") == aa"LR"
    @test translate(rna"GAYGARGAM") == aa"DEX"
    @test translate(rna"MUCGGG") == aa"JG"
    @test translate(rna"AAASAAUUU") == aa"KZF"

    # BioSequences{RNAAlphabet{2}}
    @test translate(LongSequence{RNAAlphabet{2}}("AAAUUUGGGCCC")) == translate(rna"AAAUUUGGGCCC")
    @test translate(LongSequence{DNAAlphabet{2}}("AAATTTGGGCCC")) == translate(dna"AAATTTGGGCCC")

    # LongDNA{4}
    @test translate(dna"ATGTAA") == aa"M*"

    @test translate(rna"GUGUAA") == aa"V*"

    @test_throws TranslationError translate(rna"ACGUACGU")  # can't translate non-multiples of three
    # can't translate N
    @test_throws TranslationError translate(rna"ACGUACGNU", allow_ambiguous_aa = false)

    # Can't translate gaps
    @test_throws TranslationError translate(dna"A-G")
    @test_throws TranslationError translate(dna"---")
    @test_throws TranslationError translate(dna"AACGAT-A-")

    # issue #133
    @test translate(rna"GAN") == aa"X"

    # Test views
    seq = dna"TAGTGCNTAGDACGGGWAAABCCGTAC"
    @test translate(view(seq, 1:0)) == aa""
    @test translate(LongSubSeq{RNAAlphabet{4}}(seq, 2:(length(seq) - 2))) == translate(seq[2:(end - 2)])
end
