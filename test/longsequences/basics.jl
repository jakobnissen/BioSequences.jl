@testset "Basics" begin
    seq = LongSequence{DNAAlphabet{2}}()
    @test isempty(seq)

    @test similar(seq) == seq

    seq = LongSequence{DNAAlphabet{2}}([DNA(i) for i in "TAGCA"])
    @test seq isa LongSequence
    @test seq isa LongSequence{DNAAlphabet{2}}
    sim = similar(seq)
    @test typeof(sim) == typeof(seq)
    @test length(sim) == length(seq)

    # Construct from other sequences
    seq = LongAA("AGCTVMN")
    @test LongSequence(seq) == LongAA("AGCTVMN")
    @test LongSequence(view(seq, 2:5)) == LongAA("GCTV")
    @test LongSequence(SimpleSeq("AUCGU")) isa LongRNA{2}
    @test LongSequence(SimpleSeq("AUCGU")) == LongRNA{2}("AUCGU")
    LongDNA{4}(LongRNA{4}("AUCGUA")) == LongDNA{4}("ATCGTA")

    @test_throws BioSequences.EncodeError LongDNA{4}("ACWpNS")
    @test_throws BioSequences.EncodeError LongRNA{2}("AGCUGUAGUCGGUAUAUAGGCGCGCUCGAUGAUGAUGCGUGCUGCUATDNANCUG")
end

@testset "Copy sequence" begin
    # Test copy from sequence to sequence
    function test_copy(A, str)
        seq = LongSequence{A}(str)
        str2 = String(copy(seq))
        @test (str == str2 == String(seq))
    end

    for len in [0, 1, 15, 33]
        test_copy(DNAAlphabet{4}, random_dna(len))
        test_copy(RNAAlphabet{2}, random_rna(len, [0.25, 0.25, 0.25, 0.25]))
        test_copy(AminoAcidAlphabet, random_aa(len))
    end
end # testset

@testset "Copy! sequence" begin
    function test_copy!(A, srctxt)
        src = LongSequence{A}(srctxt)
        dst = ResizableSeq{A}(undef, 0)
        for len in [max(0, length(src) - 3), length(src), length(src) + 4]
            resize!(dst, len)
            copy!(dst, src)
            @test String(dst) == String(src)
        end
    end

    test_copy!(DNAAlphabet{4}, random_dna(14))
    test_copy!(RNAAlphabet{2}, random_rna(55, [0.25, 0.25, 0.25, 0.25]))
    test_copy!(AminoAcidAlphabet, random_aa(18))

    #  Also works across nucleotide types!
    for N in (2, 4)
        src = ResizableSeq{DNAAlphabet{N}}(random_dna(33, [0.25, 0.25, 0.25, 0.25]))
        dst = ResizableSeq{RNAAlphabet{N}}(random_rna(31, [0.25, 0.25, 0.25, 0.25]))
        copy!(dst, src)
        @test String(typeof(dst)(src)) == String(dst)
        resize!(dst, 16)
        copy!(src, dst)
        @test String(typeof(dst)(src)) == String(dst)
    end

    # Doesn't work for wrong types
    @test_throws Exception copy!(LongDNA{4}("TAG"), LongAA("WGM"))
    @test_throws Exception copy!(LongDNA{2}("TAG"), LongRNA{4}("UGM"))
end

@testset "Copyto! sequence" begin
    function test_copyto!1(A1, dst, A2, src)
        dst_ = LongSequence{A1}(dst)
        src_ = LongSequence{A2}(src)
        copyto!(dst_, src_)
        @test String(src_) == String(dst_[1:length(src_)])
    end

    test_copyto!1(DNAAlphabet{4}, random_dna(19), DNAAlphabet{4}, random_dna(17))
    test_copyto!1(
        RNAAlphabet{2}, random_rna(31, [0.25, 0.25, 0.25, 0.25]),
        RNAAlphabet{2}, random_rna(11, [0.25, 0.25, 0.25, 0.25])
    )
    test_copyto!1(AminoAcidAlphabet, random_aa(61), AminoAcidAlphabet, random_aa(61))

    function test_copyto2!(A, F)
        for len in [10, 17, 51]
            start = rand(1:3)
            N = len - rand(1:4) - start
            src = LongSequence{A}(F(len))
            dst = LongSequence{A}(F(len))
            copyto!(dst, start, src, start + 1, N)
            @test String(dst[start:(start + N - 1)]) == String(src[(start + 1):(start + N)])
        end
    end

    test_copyto2!(DNAAlphabet{2}, len -> random_dna(len, [0.25, 0.25, 0.25, 0.25]))
    test_copyto2!(RNAAlphabet{4}, random_rna)
    test_copyto2!(AminoAcidAlphabet, random_aa)

    # Test bug when copying to self
    src = LongDNA{4}("A"^16 * "C"^16 * "A"^16)
    copyto!(src, 17, src, 1, 32)
    @test String(src) == "A"^32 * "C"^16

    # Can't copy over edge
    dst = LongDNA{4}("TAGCA")
    @test_throws Exception copyto!(dst, 1, fill(0x61, 2), 2, 3)
end

@testset "Copy! data" begin
    function test_copy!(seq, src)
        @test String(src) == String(copy!(seq, src))
    end
    # Needed because conversion to String truncates vector.
    function test_copy!(seq, src::Vector)
        @test String(copy(src)) == String(copy!(copy(seq), src))
    end

    probs = [0.25, 0.25, 0.25, 0.25, 0.0]
    dna2 = ResizableSeq{DNAAlphabet{2}}(undef, 6)
    dna4 = ResizableSeq{DNAAlphabet{4}}(undef, 6)
    rna2 = ResizableSeq{RNAAlphabet{2}}(undef, 6)
    rna4 = ResizableSeq{RNAAlphabet{4}}(undef, 6)
    aa = ResizableSeq{AminoAcidAlphabet}(undef, 6)
    for dtype in [Vector{Char}, String, Test.GenericString]
        for len in [0, 1, 5, 16, 32, 100]
            test_copy!(dna2, dtype(random_dna(len, probs)))
            test_copy!(dna4, dtype(random_dna(len)))
            test_copy!(rna2, dtype(random_rna(len, probs)))
            test_copy!(rna4, dtype(random_rna(len)))
            test_copy!(aa, dtype(random_aa(len)))
        end
    end
end

@testset "Copyto! data" begin
    @testset "String copying preserves surrounding symbols" begin
        for T in (LongDNA{2}, LongDNA{4}, LongRNA{2}, LongRNA{4}, LongAA)
            for len in (0, 1, 16, 17, 32, 33), offset in (0, 1, 17)
                for src in ("G"^len, SubString("X" * "G"^len * "X", 2:(len + 1)))
                    seq = T("C"^64)
                    dst = iszero(offset) ? seq : view(seq, (offset + 1):(offset + len + 1))
                    @test copyto!(dst, src) === dst
                    @test String(seq) == "C"^offset * "G"^len * "C"^(64 - offset - len)
                end
            end
        end
    end

    function test_twoarg_copyto!(seq, src)
        copyto!(seq, src)
        @test String(src[1:length(src)]) == String(src)
    end
    # Needed because conversion to String truncates vector.
    function test_twoarg_copyto!(seq, src::Vector)
        copyto!(seq, src)
        @test String(src[1:length(src)]) == String(copy(src))
    end

    probs = [0.25, 0.25, 0.25, 0.25, 0.0]
    dna2 = LongDNA{2}(undef, 50)
    dna4 = LongDNA{4}(undef, 50)
    rna2 = LongRNA{2}(undef, 50)
    rna4 = LongRNA{4}(undef, 50)
    aa = LongAA(undef, 50)
    for dtype in [Vector{Char}, String, Test.GenericString]
        for len in [0, 1, 10, 16, 32, 5]
            test_twoarg_copyto!(dna2, dtype(random_dna(len, probs)))
            test_twoarg_copyto!(dna4, dtype(random_dna(len)))
            test_twoarg_copyto!(rna2, dtype(random_rna(len, probs)))
            test_twoarg_copyto!(rna4, dtype(random_rna(len)))
            test_twoarg_copyto!(aa, dtype(random_aa(len)))
        end
    end

    # Five-arg copyto!
    function test_fivearg_copyto!(seq, src)
        for soff in (1, 3)
            for doff in (1, 5)
                for N in (0, 5, 18, 30)
                    copyto!(seq, doff, src, soff, N)
                    @test String(seq[doff:(doff + N - 1)]) == String(src[soff:(soff + N - 1)])
                end
            end
        end
    end

    for dtype in [Vector{Char}, String, Test.GenericString]
        test_fivearg_copyto!(dna2, dtype(random_dna(60, probs)))
        test_fivearg_copyto!(dna4, dtype(random_dna(60)))
        test_fivearg_copyto!(rna2, dtype(random_rna(60, probs)))
        test_fivearg_copyto!(rna4, dtype(random_rna(60)))
        test_fivearg_copyto!(aa, dtype(random_aa(60)))
    end

end

################

@testset "Concatenation" begin
    function test_concatenation(A, chunks)
        parts = UnitRange{Int}[]
        for i in 1:lastindex(chunks)
            start = rand(1:length(chunks[i]))
            stop = rand(start:length(chunks[i]))
            push!(parts, start:stop)
        end
        str = string([chunk[parts[i]] for (i, chunk) in enumerate(chunks)]...)
        seq = *([LongSequence{A}(chunk)[parts[i]] for (i, chunk) in enumerate(chunks)]...)
        @test String(seq) == uppercase(str)
    end

    for _ in [1, 2, 5, 10, 18, 32, 55, 64, 70]
        n = rand(1:10)
        chunks = [random_dna(rand(1:100)) for _ in 1:n]
        test_concatenation(DNAAlphabet{4}, chunks)

        chunks = [random_rna(rand(1:100)) for _ in 1:n]
        test_concatenation(RNAAlphabet{4}, chunks)

        chunks = [random_aa(rand(1:100)) for _ in 1:n]
        test_concatenation(AminoAcidAlphabet, chunks)

        probs = [0.25, 0.25, 0.25, 0.25, 0.0]
        chunks = [random_dna(rand(1:100), probs) for _ in 1:n]
        test_concatenation(DNAAlphabet{2}, chunks)

        chunks = [random_rna(rand(1:100), probs) for _ in 1:n]
        test_concatenation(RNAAlphabet{2}, chunks)
    end
end

@testset "Concatenation of different alphabets" begin
    d2, d4, r2, r4 = LongDNA{2}("TA"), dna"TN", LongRNA{2}("UA"), rna"UN"
    for (seqs, T, expected) in [
            ((d2, d4), LongDNA{4}, "TATN"),
            ((d4, d2), LongDNA{4}, "TNTA"),
            ((d2, d2), LongDNA{2}, "TATA"),
            ((r2, r4), LongRNA{4}, "UAUN"),
            ((d2, as_dna(r4)), LongDNA{4}, "TATN"),
            ((r2, as_rna(d2), as_rna(d4), r2), LongRNA{4}, "UAUAUNUA"),
            ((view(d2, 1:1), d4), LongDNA{4}, "TTN"),
            ((ResizableSeq(d2), d4), ResizableSeq{DNAAlphabet{4}}, "TATN"),
            ((d2, ResizableSeq(d4)), LongDNA{4}, "TATN"),
        ]
        seq = @inferred *(seqs...)
        @test seq isa T
        @test String(seq) == expected
    end
    @test_throws Exception dna"TAG" * aa"K"

    # Mixing DNA and RNA is ambiguous, also if the sequences are empty
    for seqs in [(d2, r2), (d2, r4), (r2, d4), (d2, d4, r2), (view(d2, 1:1), r2), (dna"", rna"")]
        @test_throws(ArgumentError, *(seqs...))
    end
    @test_throws ArgumentError (SimpleSeq("UA") * dna"G")

    # Other sequence types keep their alphabet
    @test SimpleSeq("UA") * rna"G" isa SimpleSeq
    @test_throws Exception SimpleSeq("UA") * rna"N"
end

@testset "Repetition" begin
    function test_repetition(A, chunk)
        start = rand(1:length(chunk))
        stop = rand(start:length(chunk))
        n = rand(1:10)
        str = chunk[start:stop]^n
        seq = LongSequence{A}(chunk)[start:stop]^n
        @test String(seq) == uppercase(str)
    end

    for _ in 1:10
        chunk = random_dna(rand(1:100))
        test_repetition(DNAAlphabet{4}, chunk)

        chunk = random_rna(rand(1:100))
        test_repetition(RNAAlphabet{4}, chunk)

        chunk = random_aa(rand(1:100))
        test_repetition(AminoAcidAlphabet, chunk)

        probs = [0.25, 0.25, 0.25, 0.25, 0.0]
        chunk = random_dna(rand(1:100), probs)
        test_repetition(DNAAlphabet{2}, chunk)

        chunk = random_rna(rand(1:100), probs)
        test_repetition(RNAAlphabet{2}, chunk)
    end
end

@testset "Join" begin
    function test_join(::Type{T}, seqs, result) where {T}
        @test join(T, seqs) == result
        @test join!(ResizableSeq(T()), seqs) == result
        long_seq = ResizableSeq{typeof(Alphabet(T))}(undef, 1000)
        @test join!(long_seq, seqs) == result
    end

    base_seq = dna"TGATGCTAVWMMKACGAS" # used for seqviews in testing
    test_join(LongDNA{4}, [dna"TACG", dna"ACCTGT", @view(base_seq[16:18])], dna"TACGACCTGTGAS")
    test_join(LongRNA{4}, Set([]), LongRNA{4}())

    base_aa_seq = aa"KMAEEHPAIYWLMN"
    test_join(LongAA, (aa"KMVLE", aa"", (@view base_aa_seq[3:6])), aa"KMVLEAEEH")

    # Joining seqs and symbols
    test_join(LongAA, [AA_G, AA_P, AA_L, aa"MNVWEED", AA_K], aa"GPLMNVWEEDK")
    test_join(LongRNA{4}, [RNA_M, RNA_U, RNA_S, rna"AGCGSK"], rna"MUSAGCGSK")
    test_join(LongDNA{2}, [dna"ATGCTTA", DNA_G, DNA_G, DNA_A, DNA_A, DNA_A], dna"ATGCTTAGGAAA")

    # Arbitrary iterators are collected before joining and resize an existing
    # destination to their final length.
    for (n, result) in [(0, dna""), (1, dna"C"), (4, dna"CCCC"), (6, dna"CCCCCC")]
        @test join(LongDNA{4}, (dna"C" for _ in 1:n)) == result
        seq = ResizableSeq{DNAAlphabet{4}}("AAAA")
        @test join!(seq, (dna"C" for _ in 1:n)) == result
        @test length(seq) == n
    end
end

@testset "Length" begin
    for len in [0, 1, 2, 10, 16, 32, 1000]
        seq = LongDNA{4}(random_dna(len))
        @test length(seq) === lastindex(seq) === len

        seq = LongRNA{4}(random_rna(len))
        @test length(seq) === lastindex(seq) === len

        seq = LongAA(random_aa(len))
        @test length(seq) === lastindex(seq) === len
    end
end

@testset "Access" begin
    dna_seq = dna"ACTG"

    @test dna_seq[1] === DNA_A
    @test dna_seq[2] === DNA_C
    @test dna_seq[3] === DNA_T
    @test dna_seq[4] === DNA_G

    # Access indexes out of bounds
    @test_throws BoundsError dna_seq[-1]
    @test_throws BoundsError dna_seq[0]
    @test_throws BoundsError dna_seq[5]

    @test dna"ACTGNACTGN"[1:5] == dna"ACTGN"
    @test dna"ACTGNACTGN"[5:1] == dna""

    rna_seq = rna"ACUG"
    @test rna_seq[1] === RNA_A
    @test rna_seq[2] === RNA_C
    @test rna_seq[3] === RNA_U
    @test rna_seq[4] === RNA_G

    # Access indexes out of bounds
    @test_throws BoundsError rna_seq[-1]
    @test_throws BoundsError rna_seq[0]
    @test_throws BoundsError rna_seq[5]

    @test rna"ACUGNACUGN"[1:5] == rna"ACUGN"
    @test rna"ACUGNACUGN"[5:1] == rna""

    @test aa"KSAAV"[3] == AA_A
end

@testset "Equality" begin
    @testset "Mixed nucleotide encodings" begin
        for n in (0, 1, 15, 16, 17, 31, 32, 33, 63, 64, 65, 257)
            text = ("ATGCC"^52)[1:n]
            a = view(LongDNA{2}("CCC" * text * "G"), 4:(n + 3))
            for T in (LongRNA{2}, LongRNA{4})
                parent = T("G" * replace(text, 'T' => 'U') * "C")
                b = view(parent, 2:(n + 1))
                @test a == b && b == a
                @test a != parent
                for i in unique((1, 16, 17, 32, 33, n))
                    i in eachindex(b) || continue
                    old = b[i]
                    b[i] = old == RNA_A ? RNA_C : RNA_A
                    @test a != b && b != a
                    b[i] = old
                end
            end
        end
    end

    @testset "DNA" begin
        a = dna"ACTGN"
        b = dna"ACTGN"
        @test a == b
        @test dna"ACTGN" == dna"ACTGN"
        @test dna"ACTGN" != dna"ACTGA"
        @test dna"ACTGN" != dna"ACTG"
        @test dna"ACTG" != dna"ACTGN"

        a = dna"ACGTNACGTN"
        b = dna"""
        ACGTN
        ACGTN
        """
        @test a == b

        a = randdnaseq(512)
        a[111] = DNA_G
        b = copy(a)
        @test a == b
        a[111] = DNA_C
        @test a != b
    end

    @testset "RNA" begin
        a = rna"ACUGN"
        b = rna"ACUGN"
        @test a == b
        @test rna"ACUGN" == rna"ACUGN"
        @test rna"ACUGN" != rna"ACUGA"
        @test rna"ACUGN" != rna"ACUG"
        @test rna"ACUG" != rna"ACUGN"

        a = rna"ACUGNACUGN"
        b = rna"""
        ACUGN
        ACUGN
        """
        @test a == b
    end

    @testset "AminoAcid" begin
        a = aa"ARNDCQEGHILKMFPSTWYVX"
        b = aa"ARNDCQEGHILKMFPSTWYVX"
        @test a == b
        @test a != aa"ARNDCQEGHILKMFPSTWYXV"
        @test a != aa"ARNDCQEGHLKMFPSTWYVX"

        b = aa"""
        ARNDCQEGHI
        LKMFPSTWYV
        X
        """
        @test a == b

        a = randaaseq(131)
        b = copy(a)
        @test a == b
    end
end

@testset "Custom ASCII alphabet" begin
    @test string(LongSequence{ReducedAAAlphabet}("FSPMKH")) == "FSPMKH"
    buf = IOBuffer()
    print(buf, LongSequence{ReducedAAAlphabet}("AGTDNWLE"))
    @test String(take!(buf)) == "AGTDNWLE"

    #### Now add AsciiAlphabet capacity
    BioSequences.codetype(::ReducedAAAlphabet) = BioSequences.AsciiAlphabet()
    function BioSequences.tryencode_ascii(::ReducedAAAlphabet, x::UInt8)
        for sym in symbols(ReducedAAAlphabet())
            if UInt8(Char(sym)) == x
                return encode(ReducedAAAlphabet(), sym)
            end
        end
    end

    @test string(LongSequence{ReducedAAAlphabet}("FSPMKH")) == "FSPMKH"
    buf = IOBuffer()
    print(buf, LongSequence{ReducedAAAlphabet}("AGTDNWLE"))
    @test String(take!(buf)) == "AGTDNWLE"
end

@testset "From raw words" begin
    from_raw_words = BioSequences.from_raw_words

    # The first symbol is in the lowest bits
    @test from_raw_words(LongDNA{2}, UInt64[0b11100100], 4) == dna"ACGT"
    @test from_raw_words(LongDNA{4}, UInt64[0x8421], 4) == dna"ACGT"

    for (A, str) in [
                (DNAAlphabet{2}, random_dna(70, [0.25, 0.25, 0.25, 0.25])),
                (RNAAlphabet{4}, random_rna(70)),
                (AminoAcidAlphabet, random_aa(70)),
            ],
            S in (LongSequence, ResizableSeq), n in (0, 1, 31, 32, 33, 64, 70)

        N = BioSequences.bits_per_symbol(A())
        ref = LongSequence{A}(str[1:n])
        # Unused bits and excess words must not matter
        words = fill(typemax(UInt64), cld(n * N, 64) + 1)
        for i in 1:n
            word, off = fldmod((i - 1) * N, 64)
            code = UInt64(BioSequences.encode(A(), ref[i]))
            mask = (UInt64(1) << N - 1) << off
            words[word + 1] = (words[word + 1] & ~mask) | (code << off)
        end
        seq = @inferred from_raw_words(S{A}, words, n)
        @test seq isa S{A}
        @test length(seq) == n
        @test seq == ref
        @test hash(seq) == hash(ref)
        @test String(seq) == str[1:n]
    end

    # The input is aliased, also when it does not begin at the start of its memory
    words = zeros(UInt64, 4)
    for input in (words, view(words, 2:3), MemoryView(words)[2:3])
        fill!(words, 0)
        seq = from_raw_words(LongDNA{2}, input, 33)
        seq[33] = DNA_T
        @test input[2] == 3
        @test count(!iszero, words) == 1
    end
    @test from_raw_words(LongDNA{2}, Memory{UInt64}(undef, 2), 64) isa LongDNA{2}

    # Growing within and beyond the existing storage
    seq = from_raw_words(ResizableSeq{DNAAlphabet{4}}, UInt64[0x8421], 4)
    append!(seq, dna"TTAAGGCCTTAAGG")
    pushfirst!(seq, DNA_N)
    @test seq == dna"NACGTTTAAGGCCTTAAGG"

    for T in (LongDNA{4}, ResizableSeq{DNAAlphabet{4}})
        @test isempty(from_raw_words(T, UInt64[], 0))
        @test length(from_raw_words(T, zeros(UInt64, 1), 16)) == 16
        @test_throws ArgumentError from_raw_words(T, zeros(UInt64, 1), 17)
        @test_throws ArgumentError from_raw_words(T, UInt64[], 1)
        @test_throws ArgumentError from_raw_words(T, zeros(UInt64, 1), typemax(Int))
        @test_throws ArgumentError from_raw_words(T, zeros(UInt64, 1), -1)
        # Wrong element type, and immutable memory
        @test_throws MethodError from_raw_words(T, zeros(Int64, 1), 1)
        @test_throws MethodError from_raw_words(T, ImmutableMemoryView(zeros(UInt64, 1)), 1)
    end
end

@testset "To raw words" begin
    (; from_raw_words, to_raw_words, bits_per_symbol) = BioSequences

    for (A, str) in [
                (DNAAlphabet{2}, random_dna(70, [0.25, 0.25, 0.25, 0.25])),
                (RNAAlphabet{4}, random_rna(70)),
                (AminoAcidAlphabet, random_aa(70)),
            ], n in (0, 1, 31, 32, 33, 64, 70)

        seq = LongSequence{A}(str[1:n])
        words = @inferred to_raw_words(seq)
        @test words isa MutableMemoryView{UInt64}
        @test length(words) == cld(n * bits_per_symbol(A()), 64)
        @test from_raw_words(typeof(seq), words, n) == seq
        @test from_raw_words(typeof(seq), copy(words), n) == seq
    end

    # The result aliases the sequence
    seq = dna"AAAA"
    to_raw_words(seq)[1] = 0x8421
    @test seq == dna"ACGT"

    # Excess storage is not included, and unused bits are left alone
    storage = fill(typemax(UInt64), 3)
    seq = from_raw_words(LongDNA{2}, storage, 33)
    @test length(to_raw_words(seq)) == 2
    @test all(==(typemax(UInt64)), storage)

    # These may have a bit offset
    @test_throws MethodError to_raw_words(view(dna"ACGT", 2:3))
    @test_throws MethodError to_raw_words(ResizableSeq(dna"ACGT"))
end
