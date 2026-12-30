# Compare all operations with the same operation on independent vectors of symbols.
# Views at different offsets cover both copy directions, and overlap within
# a word, across words, and none at all.
@testset "Overlap detection" begin
    overlaps = BioSequences.overlaps
    for s in (LongDNA{2}("ACGTT"^14), LongDNA{4}("ACGTT"^8), LongAA("QMPFD"^4))
        n = length(s)
        for a in 1:3:n, b in (a - 1):5:n, c in 1:4:n, d in (c - 1):7:n
            @test overlaps(view(s, a:b), view(s, c:d)) == !isdisjoint(a:b, c:d)
        end
        @test overlaps(s, s)
        @test overlaps(s, view(s, n:n))
        @test !overlaps(s, copy(s))
    end
    # Front operations move the start of the storage
    r = ResizableSeq(LongDNA{4}("ACGTT"^10))
    v = view(r, 1:20)
    for _ in 1:20
        popfirst!(r)
    end
    @test !overlaps(r, v)
    pushfirst!(r, DNA_A)
    @test overlaps(r, v)
    @test !overlaps(dna"ACG", "ACG")
    @test !overlaps(dna"ACG", [DNA_A])
    x = SimpleSeq("ACGU")
    region = BioSequences.region
    @test overlaps(x, region(x, 2:3))
    @test overlaps(region(region(x, 2:4), 2:3), region(x, 4:4))
    @test !overlaps(region(region(x, 2:4), 2:3), region(x, 1:2))
    @test !overlaps(x, copy(x))
end

@testset "Overlapping copyto!" begin
    for S in (LongDNA{2}, LongRNA{4}, LongAA)
        pattern = S == LongAA ? "QMPFDKW" : S == LongRNA{4} ? "ACGUUNG" : "ACGTTCG"
        original = S(pattern^20)
        width = BioSequences.symbols_per_data_element(original)
        for i in (1, 2, 5, width, width + 1, 40), j in (1, 3, 5, width, width + 3, 41),
                n in (0, 1, 7, 33, 64, 97)
            expected = collect(original)
            expected[j:(j + n - 1)] = expected[i:(i + n - 1)]
            s = copy(original)
            @test copyto!(s, j, s, i, n) === s
            @test collect(s) == expected
            s = copy(original)
            copyto!(view(s, j:(j + n - 1)), view(s, i:(i + n - 1)))
            @test collect(s) == expected
            r = ResizableSeq(original)
            copyto!(r, j, r, i, n)
            @test collect(r) == expected
        end
    end
    s = LongDNA{4}("ACGTTGCA"^10)
    expected = collect(s)[[1:3; 1:77]]
    copyto!(view(s, 4:80), LongSubSeq{RNAAlphabet{4}}(s, 1:77))
    @test collect(s) == expected
    shift!(s) = copyto!(s, 2, s, 1, 70)
    shift!(s)
    @test iszero(@allocated shift!(s))
end

@testset "Overlapping setindex!" begin
    for T in (LongDNA{2}, LongDNA{4}, SimpleSeq), locs in
            (2:4, 1:3, [2, 3, 4], 3:-1:1, 3:5:13, [i in 2:4 for i in 1:60])
        s = T(LongDNA{2}("ACGTTGCAACGG"^5))
        expected = collect(s)
        expected[locs] = expected[1:3]
        source = T == SimpleSeq ? SimpleSeq("ACG") : view(s, 1:3)
        s[locs] = source
        @test collect(s) == expected
    end
    s = LongDNA{4}("ACGTTG")
    s[2:4] = LongSubSeq{RNAAlphabet{4}}(s, 1:3)
    @test s == dna"AACGTG"
    x = SimpleSeq("ACGU")
    x[4:-1:1] = x
    @test String(x) == "UGCA"
    @test_throws DimensionMismatch s[1:2] = dna"A"
    s2 = LongDNA{2}("AAAA")
    s2[2:3] = dna"CG"
    @test String(s2) == "ACGA"
    @test_throws EncodeError s2[1:1] = dna"N"
end

@testset "Overlapping resizing operations" begin
    # Spare capacity decides whether the sequence is resized in place
    for D in (DNAAlphabet{2}, DNAAlphabet{4}), spare in (0, 200), front in (0, 3, 35)
        txt = "ACGTTGCAACGGTTC"^3
        function sequence()
            r = ResizableSeq{D}("T"^front * txt * "A"^spare)
            for _ in 1:front
                popfirst!(r)
            end
            return resize!(r, length(txt))
        end
        n = length(txt)
        ref = collect(sequence())
        for rng in (1:n, 1:0, 1:5, 3:20, 17:40, 30:n)
            for (op, modelop) in ((append!, append!), (prepend!, prepend!))
                r = sequence()
                op(r, view(r, rng))
                @test collect(r) == modelop(copy(ref), ref[rng])
            end
            r = sequence()
            copy!(r, view(r, rng))
            @test collect(r) == ref[rng]
            r = sequence()
            join!(r, (view(r, rng), DNA_A, r, view(r, 2:9)))
            @test collect(r) == [ref[rng]; DNA_A; ref; ref[2:9]]
            for i in (1, 4, 18, n, n + 1)
                r = sequence()
                spliceinto!(r, i, view(r, rng))
                @test collect(r) == [ref[1:(i - 1)]; ref[rng]; ref[i:n]]
            end
            for span in (1:1, 4:8, 2:30, 18:25, 40:n, 1:n)
                r = sequence()
                spliceinto!(r, span, view(r, rng))
                @test collect(r) == [ref[1:(first(span) - 1)]; ref[rng]; ref[(last(span) + 1):n]]
            end
        end
        for (op, len) in (
                (r -> append!(r, r), 2n), (r -> prepend!(r, r), 2n),
                (r -> spliceinto!(r, 1, r), 2n), (r -> spliceinto!(r, 1:n, r), n),
            )
            @test collect(op(sequence())) == repeat(ref, div(len, n))
        end
        # Views may refer to symbols past the current end
        r = sequence()
        v = view(r, 5:20)
        expected = [ref[1:6]; ref[5:20]]
        @test collect(append!(resize!(r, 6), v)) == expected
        r = sequence()
        v = view(r, 5:10)
        @test collect(join!(resize!(r, 2), (v, v, v))) == repeat(ref[5:10], 3)
    end

    # Sequences with a generic implementation
    for (op, expected) in (
            (x -> append!(x, x), "ACGUACGU"),
            (x -> spliceinto!(x, 2, x), "AACGUCGU"),
            (x -> spliceinto!(x, 2:3, x), "AACGUU"),
            (x -> spliceinto!(x, 1:4, x), "ACGU"),
            (x -> join!(x, (x, RNA_A, x)), "ACGUAACGU"),
        )
        x = SimpleSeq("ACGU")
        @test op(x) === x
        @test String(x) == expected
    end
end

@testset "Queries do not copy their pattern" begin
    for pattern in (dna"ACG", view(dna"TACG", 2:4), ResizableSeq(dna"ACG")),
            T in (ExactSearchQuery, ApproximateSearchQuery)
        @test T(pattern).seq === pattern
    end
end
