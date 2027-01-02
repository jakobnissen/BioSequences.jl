# Collection of BioSequence, LongSequence w. differing alphabets, and SubSequence
bio_seqs = BioSequence[
    SimpleSeq("UGAUCUGUAGU"),
    SimpleSeq(""),
]

long_nucs = [
    dna"",
    dna"TAGAGGAC",
    dna"WSCGCTYCG",
    dna"ATGC-CAACC",
    dna"TAGCGA--TCCGAA-TCGAAGC",
    dna"TCG-GTWYCYGYA-KKKAKCK--KNAWSSSTAGTCYKMNNACYWS",
    rna"",
    rna"UAGUGCUGAG",
    rna"WSUACGYKMNAC",
    rna"UGAUCGUAGUAGUCGUCGUGUC",
    rna"UBBSSDMHGVBRHA-YNKYDKAWSDYWC-VDCDUKCY",
]

strip_type(::Type{<:DNAAlphabet}) = DNAAlphabet
strip_type(::Type{<:RNAAlphabet}) = RNAAlphabet

for i in 1:lastindex(long_nucs)
    sq = long_nucs[i]
    if all(iscertain, sq)
        push!(long_nucs, LongSequence{strip_type(typeof(Alphabet(sq))){2}}(sq))
    end
end

long_aa = [
    aa"",
    aa"ATYCISL",
    aa"-PYCOSL",
    aa"LDJFDODIVLJK",
    aa"OIDHEOU-JNFDEDWQ",
    aa"OIDFENU-JDFDWDWQA",
    aa"WQKPC--LELIFEJ--",
]

sub_nucs = [
    view(dna"", 1:0),
    view(rna"UAGUC", 1:0),
    view(LongDNA{2}("TAGTCGTAGGCTGCGTGATGATGATAGTCGTGTCGTAGTA"), 2:38),
    view(dna"TAGTGCTATK-GAMTTWGTWSGTA-GCCCTAS-GAGTCTTA-W", 19:42),
    view(dna"TCG-GTWYCYGYA-KKKAKCK--KNAWSSSTAGTCYKMNNACYWS", 4:45),
]

for seq in long_nucs
    for span in [3:19, 7:31, 1:length(seq)]
        last(span) > length(seq) && continue
        push!(sub_nucs, view(seq, span))
    end
end

all_nucs = append!(copy(bio_seqs), long_nucs, sub_nucs)
all_seqs = append!(BioSequence[], all_nucs, long_aa)

const TU_PAIRS = ((DNA_T, RNA_U), (RNA_U, DNA_T))
same_kind(a, b) = (a isa AminoAcid) == (b isa AminoAcid)

@testset failfast = true "Counting" begin
    # GC content
    for i in all_nucs
        gcc = gc_content(i)
        @test isempty(i) ? isnan(gcc) : isapprox(gcc, sum(isGC, i; init = 0) / length(i))
        @test count(isGC, i) == sum(isGC, i; init = 0)
    end

    # Matches / mismatches
    for i in 1:(length(all_seqs) - 1), j in (i + 1):length(all_seqs)
        a = all_seqs[i]
        b = all_seqs[j]

        if length(a) != length(b)
            @test_throws DimensionMismatch mismatches(a, b)
            @test_throws DimensionMismatch matches(a, b)
        end

        # Truncate the longer sequence, since the lengths must be equal
        (a, b) = length(a) < length(b) ? (a, b) : (b, a)
        b = if length(b) == length(a)
            b
        elseif b isa SimpleSeq
            # Can't take view of a SimpleSeq
            continue
        else
            view(b, 1:length(a))
        end
        # T and U are considered equal
        n_equal = sum(Char(x) == Char(y) || (x, y) in TU_PAIRS for (x, y) in zip(a, b) if same_kind(x, y); init = 0)
        @test mismatches(a, b) == length(a) - n_equal
        @test matches(a, b) == n_equal
        @test mismatches(b, a) == length(a) - n_equal
    end

    # Gaps
    for i in all_seqs
        @test count(isgap, i) == sum(isgap, i; init = 0)
    end

    # Ambiguous
    for i in all_seqs
        @test count(isambiguous, i) == sum(isambiguous, i; init = 0)
    end

    # Certain
    for i in all_seqs
        @test count(iscertain, i) == sum(iscertain, i; init = 0)
    end

    # Count symbol
    for seq in all_seqs
        for symbol in Alphabet(seq)
            @test count(==(symbol), seq) == sum(i == symbol for i in seq; init = 0)
        end
    end
    # Symbols not in the alphabet
    for (symbol, seq) in [
            (DNA_A, rna"UAG"), (DNA_M, LongDNA{2}(dna"TAG")), (AA_C, dna"TAG"),
            (RNA_U, dna"TAG"), (RNA_N, SimpleSeq("UAG")), (DNA_A, SimpleSeq("UAG")),
        ]
        @test count(==(symbol), seq) == count(isequal(symbol), seq) == 0
    end
end

@testset "Mismatches between DNA and RNA" begin
    @test mismatches(dna"TAG", rna"UAG") == 0
    @test matches(dna"TAG", rna"UAG") == 3
    @test mismatches(SimpleSeq("UAG"), dna"TAN") == 1
    types = (LongDNA{2}, LongDNA{4}, LongRNA{2}, LongRNA{4})
    for len in (0, 1, 15, 16, 17, 31, 32, 33, 63, 64, 65, 200), S in types, T in types
        x, y = randdnaseq(len + 3), randdnaseq(len + 3)
        for (i, j) in ((1, 1), (1, 3), (4, 2))
            a, b = view(S(x), i:(i + len - 1)), view(T(y), j:(j + len - 1))
            expected = sum(x[i + k] != y[j + k] for k in 0:(len - 1); init = 0)
            @test mismatches(a, b) == expected
            @test mismatches(a, copy(b)) == expected
        end
        @test mismatches(S(x), T(x)) == 0
    end
end

struct CustomCountSeq <: BioSequence{DNAAlphabet{2}} end
Base.length(::CustomCountSeq) = 4
Base.count(::typeof(isGC), ::CustomCountSeq) = 3

@testset "gc_content uses custom count" begin
    @test gc_content(CustomCountSeq()) == 0.75
end
