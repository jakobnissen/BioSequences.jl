@testset "Ownership and offsets" begin
    fixed = LongDNA{4}("ACGT"^30)
    res = ResizableSeq(fixed)
    @test BioSequences.offset(fixed) === 0
    @test !applicable(resize!, fixed, 1)
    @test_throws ArgumentError deleteat!(fixed, 1)
    @test_throws ArgumentError filter!(!isgap, fixed)
    @test_throws DimensionMismatch copy!(fixed, dna"C")
    @test fixed == res
    popfirst!(res)
    @test BioSequences.offset(res) == 4
    sub = view(view(res, 10:100), 10:80)
    @test sub == fixed[20:90]
    @test BioSequences.offset(sub) == 12
    @test findall(DNA_A, sub, 3:12) == [6, 10]
    for (x, T) in ((fixed, LongDNA{4}), (res, typeof(res)), (sub, LongDNA{4}))
        for y in (copy(x), x[:], x[1:end], x[eachindex(x)], x[trues(length(x))])
            @test y isa T
            @test y == x
            y[1] = DNA_N
            @test x[1] != DNA_N
        end
        @test view(x, :) isa LongSubSeq
        @test x[1:0] isa T
        @test isempty(view(x, (length(x) + 1):length(x)))
        @test reverse_complement(x) isa T
        @test filter(!isgap, x) isa T
        @test x^2 isa T
    end
    sub[1] = DNA_N
    @test res[19] == DNA_N
    @test fixed[20] == DNA_T
    before = copy(sub)
    resize!(res, 10000)
    res[19] = DNA_A
    @test sub == before
    @test_throws ArgumentError resize!(res, 1 << 58)
    @test isempty(resize!(res, 0))

    x = copy(fixed)
    copyto!(view(x, 21:100), view(x, 2:81))
    @test x[21:100] == fixed[2:81]
    copy!(view(x, 17:20), "AAAA")
    @test x[16:21] == dna"TAAAAC"
    @test translate!(ResizableSeq(aa""), ResizableSeq(dna"ATG")) == aa"M"
end

@testset "Growth at both ends" begin
    for A in (DNAAlphabet{2}, RNAAlphabet{4}, AminoAcidAlphabet)
        seq = ResizableSeq{A}()
        ref = eltype(seq)[]
        letters = collect(LongSequence{A}("ACG"))
        for i in 1:150
            x = letters[mod1(i, 3)]
            pushfirst!(seq, x)
            pushfirst!(ref, x)
            push!(seq, first(letters))
            push!(ref, first(letters))
            @test collect(seq) == ref
        end
        for i in 1:99
            @test popfirst!(seq) == popfirst!(ref)
            @test seq == LongSequence{A}(ref)
        end
        prepend!(seq, "ACG")
        prepend!(ref, letters)
        prepend!(seq, seq)
        prepend!(ref, copy(ref))
        append!(seq, seq)
        append!(ref, copy(ref))
        @test collect(seq) == ref
        @test sizehint!(seq, length(seq)) === seq
        @test collect(seq) == ref
    end
end

@testset "Partial word ending at a word boundary" begin
    for A in (DNAAlphabet{2}, DNAAlphabet{4}, AminoAcidAlphabet)
        seq = ResizableSeq{A}("ACG"^12)
        n = BioSequences.symbols_per_data_element(seq)
        resize!(seq, n)
        for i in 1:n
            v = view(seq, i:n)
            @test findlast(==(seq[n]), v) == length(v)
            @test count(==(seq[n]), v) == count(==(seq[n]), collect(v))
        end
        popfirst!(seq)
        @test findlast(==(seq[end]), seq) == length(seq)
    end
end

@testset "Shared algorithms" begin
    s = ResizableSeq(dna"NNNNNN")
    v = view(s, 2:5)
    rand!(v)
    @test all(iscertain, v)
    @test s[1] == s[end] == DNA_N
    @test copy!(s, dna"AA") === s
    @test join!(s, (dna"C", dna"GT")) == dna"CGT"
    @test_throws DimensionMismatch join!(dna"AA", (dna"CCC",))
end

@testset "Amortized growth" begin
    # Count allocations while growing at the end, the front or both in turn.
    for grow in (i -> true, i -> false, isodd)
        r = ResizableSeq(aa"")
        allocations = 0
        for i in 1:20_000
            old = parent(r.data)
            grow(i) ? push!(r, AA_K) : pushfirst!(r, AA_W)
            allocations += parent(r.data) !== old
        end
        @test allocations < 100
        @test count(==(AA_K), r) == count(grow, 1:20_000)
        @test length(parent(r.data)) < 1.5 * 20_000 / 8
        resize!(r, 10_000)
        sizehint!(r, length(r))
        @test length(parent(r.data)) == 10_000 / 8
    end
end

@testset "sizehint!" begin
    for A in (DNAAlphabet{2}, DNAAlphabet{4}, AminoAcidAlphabet), first in (false, true)
        x = LongSequence{A}("ACG")[1]
        for len in (0, 1, 7, 8, 100), popped in (0, 1, 5), n in (0, 50, 1000), shrink in (false, true)
            seq = ResizableSeq{A}("ACG"^(len + popped))
            for _ in 1:popped
                popfirst!(seq)
            end
            resize!(seq, len)
            ref = collect(seq)
            capacity = length(parent(seq.data))
            @test sizehint!(seq, n; first, shrink) === seq
            @test collect(seq) == ref
            mem = parent(seq.data)
            shrink || @test length(mem) >= capacity
            # Hinting again has no effect
            sizehint!(seq, n; first, shrink)
            @test parent(seq.data) === mem
            # The hinted capacity is available without reallocating
            for _ in 1:(n - len)
                first ? pushfirst!(seq, x) : push!(seq, x)
                first ? pushfirst!(ref, x) : push!(ref, x)
            end
            @test parent(seq.data) === mem
            @test collect(seq) == ref
        end
    end

    seq = ResizableSeq(dna"ACGT"^1000)
    resize!(seq, 20)
    sizehint!(seq, 20; shrink = false)
    @test length(parent(seq.data)) >= 250
    sizehint!(seq, 0)
    @test length(parent(seq.data)) == 2
    @test seq == dna"ACGT"^5
    @test_throws ArgumentError sizehint!(seq, 1 << 58)
    @test !applicable(sizehint!, dna"A", 5)
end
