@testset "Hash" begin
    s = dna"ACGTACGT"
    v = view(s, 1:lastindex(s))

    for seq in [s, v]
        @test isa(hash(seq), UInt64)
        @test hash(seq) === hash(dna"ACGTACGT")
        @test hash(seq) !== hash(seq[1:6])
        @test hash(seq) !== hash(seq[1:7])
        @test hash(seq) === hash(seq[1:8])
        @test hash(seq[1:4]) === hash(dna"ACGT")
        @test hash(seq[2:4]) === hash(dna"CGT")
        @test hash(seq[3:4]) === hash(dna"GT")
        @test hash(seq[4:4]) === hash(dna"T")
        @test hash(seq[5:8]) === hash(dna"ACGT")
    end

    @test hash(s) == hash(v)
    @test hash(s[2:4]) == hash(v[2:4])

    for i in 1:4
        s1 = LongDNA{4}("A"^(i - 1))
        s2 = LongDNA{4}("A"^i)
        @test hash(s1) != hash(s2)
        v1 = view(s2, 1:(lastindex(s2) - 1))
        v2 = view(s2, 1:lastindex(s2))
        @test hash(v1) != hash(v2)
    end

    for n in [1, 2, 3, 6, 8, 9, 11, 15, 16, 20], seq in [dna"A", dna"AC", dna"ACG", dna"ACGT", dna"ACGTN"]
        @test hash(seq^n) === hash((dna"" * seq^n)[1:end])
        @test hash(seq^n) === hash((dna"T" * seq^n)[2:end])
        @test hash(seq^n) === hash((dna"TT" * seq^n)[3:end])
        @test hash(seq^n) === hash((dna"TTT" * seq^n)[4:end])
        @test hash(seq^n) === hash((dna"TTTT" * seq^n)[5:end])

        @test hash(seq^n) === hash((seq^n * dna"")[1:end])
        @test hash(seq^n) === hash((seq^n * dna"T")[1:(end - 1)])
        @test hash(seq^n) === hash((seq^n * dna"TT")[1:(end - 2)])
        @test hash(seq^n) === hash((seq^n * dna"TTT")[1:(end - 3)])
        @test hash(seq^n) === hash((seq^n * dna"TTTT")[1:(end - 4)])
    end

    @test hash(rna"AAUU") === hash(rna"AAUU")
    @test hash(rna"AAUUAA"[3:5]) === hash(rna"UUA")
    @test hash(aa"MTTQAPMFTQPLQ") === hash(aa"MTTQAPMFTQPLQ")
    @test hash(aa"MTTQAPMFTQPLQ"[5:10]) === hash(aa"APMFTQ")

    # Test hash of longer view to engange some inner loops
    seq = randdnaseq(250)
    @test hash(seq[33:201]) == hash(view(seq, 33:201))
    @test hash(seq[23:201]) == hash(view(seq, 23:201))
    @test hash(seq[37:249]) == hash(view(seq, 37:249))
    @test hash(seq[50:250]) == hash(view(seq, 50:250))
    @test hash(seq[10:232]) == hash(view(seq, 10:232))
end

@testset "Equivalent sequence keys" begin
    seed = UInt(123)
    for n in (0:65..., 95, 96, 97, 127, 128, 129, 191, 192, 193, 513)
        str = ("TAGCACG"^74)[1:n]
        reference = LongDNA{4}(str)
        expected = hash(reference, seed)
        @test expected != hash(reference)
        for T in (LongDNA{2}, LongDNA{4}, LongRNA{2}, LongRNA{4})
            text = T <: LongRNA ? replace(str, 'T' => 'U') : str
            parent = T("G" * text * "GGGG")
            res = ResizableSeq(T("G" * text))
            popfirst!(res)
            for seq in (T(text), view(parent, 2:(n + 1)), res)
                @test isequal(seq, reference)
                @test hash(seq, seed) === expected
            end
        end
    end

    keys = Dict{BioSequence, Int}(LongDNA{2}("TAG") => 1)
    @test keys[view(rna"CUAGG", 2:4)] == 1
    @test length(Set{BioSequence}((dna"TN-", ResizableSeq(rna"UN-")))) == 1
    @test hash(dna"A") != hash(dna"A-")
    @test hash(aa"ARN") == hash(view(aa"CARNC", 2:4))
end

@testset "Sequence comparisons" begin
    @test LongRNA{2}("UAG") == dna"TAG"
    @test cmp(LongRNA{2}("UAG"), dna"TAG") == 0
    @test dna"G" < rna"U" < dna"N"
    @test rna"U" < LongDNA{2}("TA")
    @test dna"AC" != rna"AG"
    @test aa"AR" < aa"ARA"
    for (a, b) in ((dna"", aa""), (rna"A", aa"A"))
        @test_throws ArgumentError a == b
        @test_throws ArgumentError isequal(b, a)
        @test !applicable(isless, a, b)
        @test_throws MethodError a < b
    end
end

struct CustomTwoBitAlphabet <: NucleicAcidAlphabet{2} end
Base.eltype(::Type{CustomTwoBitAlphabet}) = DNA
BioSequences.BitsPerSymbol(::CustomTwoBitAlphabet) = BioSequences.BitsPerSymbol{2}()
function BioSequences.tryencode(::CustomTwoBitAlphabet, x::DNA)
    code = BioSequences.tryencode(DNAAlphabet{2}(), x)
    return isnothing(code) ? nothing : code ⊻ UInt(3)
end
BioSequences.decode(::CustomTwoBitAlphabet, x::UInt) = BioSequences.decode(DNAAlphabet{2}(), x ⊻ UInt(3))

@testset "Custom 2-bit alphabet" begin
    # T is encoded as zero. Expanding it as built-in 2-bit DNA would produce A.
    for n in (15, 32, 63, 96, 193)
        seq = LongSequence{CustomTwoBitAlphabet}(fill(DNA_T, n))
        @test count(isgap, seq) == 0
        @test hash(seq) != hash(dna"A"^n)
        @test hash(seq) == hash(view(seq, :))
        @test_throws ArgumentError seq == dna"T"^n
    end
end
