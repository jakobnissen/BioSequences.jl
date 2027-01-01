@testset "Bit-parallel count and find" begin
    function test_predicate(f, seq, can_count)
        matches = [i for (i, x) in enumerate(collect(seq)) if f(x)]
        can_count && @test count(f, seq) == length(matches)
        @test findall(f, seq) == matches
        @test findfirst(f, seq) === (isempty(matches) ? nothing : first(matches))
        @test findlast(f, seq) === (isempty(matches) ? nothing : last(matches))
        if !isempty(seq)
            i = rand(eachindex(seq))
            @test findnext(f, seq, i) === (k = findfirst(>=(i), matches); isnothing(k) ? nothing : matches[k])
            @test findprev(f, seq, i) === (k = findlast(<=(i), matches); isnothing(k) ? nothing : matches[k])
        end
    end

    for A in (DNAAlphabet{2}(), RNAAlphabet{4}(), AminoAcidAlphabet())
        k = div(64, BioSequences.bits_per_symbol(A))
        syms = collect(symbols(A))
        predicates = Any[isgap, isambiguous, iscertain]
        A isa NucleicAcidAlphabet && push!(predicates, isGC)
        append!(predicates, (==(s) for s in (first(syms), rand(syms), last(syms))))
        for f in predicates
            yes, no = filter(f, syms), filter(!f, syms)
            for len in (0, 1, k - 1, k, k + 1, 2k, 3k + 1, 20k + 3), start in (1, 2, k, k + 2)
                # Rare matches, no matches or any symbols. The symbols outside the view
                # all match or can be anything, and must not influence the result.
                for mode in 1:3
                    parent = LongSequence{typeof(A)}(rand(syms, start + len + k))
                    isempty(yes) || rand(Bool) || (parent[eachindex(parent)] = fill(rand(yes), length(parent)))
                    span = start:(start + len - 1)
                    if mode < 3 && !isempty(no)
                        parent[span] = rand(no, len)
                        if mode == 1 && !isempty(yes) && len > 0
                            parent[rand(span)] = rand(yes)
                        end
                    end
                    resizable = ResizableSeq(parent)
                    foreach(_ -> popfirst!(resizable), 1:(start - 1))
                    resize!(resizable, len)
                    for seq in (view(parent, span), parent[span], resizable)
                        test_predicate(f, seq, true)
                        test_predicate(!f, seq, false)
                    end
                end
            end
        end
    end

    # Invalid symbols in the unused bits do not matter
    for word in (typemax(UInt64), 0x8080808080808080, zero(UInt64))
        x = (word & ~UInt64(0x00ffffff)) | 0x001a1600
        seq = BioSequences.from_raw_words(LongAA, [x], 3)
        @test seq == aa"AB*"
        for s in (seq, view(seq, 1:3), view(seq, 2:3))
            n = length(s)
            @test count(iscertain, s) == n - 1
            @test count(isambiguous, s) == 1
            @test findlast(iscertain, s) == n
            @test findlast(isambiguous, s) == n - 1
            @test findlast(!iscertain, s) == n - 1
            @test count(==(AA_A), s) == n - 2
        end
    end

    @test count(iscertain, aa"*") == length(findall(iscertain, aa"*")) == 1
end
