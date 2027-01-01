@testset "SymbolWords" begin
    (; SymbolWords, word, tail_word, n_words, n_tail_bits) = BioSequences
    (; n_word_pairs, word_pair, tail_word_pair) = BioSequences

    # Compute word i of the sequence symbol by symbol, zero-padding the end
    function naive_word(seq, i)
        N = BioSequences.bits_per_symbol(Alphabet(seq))
        k = div(64, N)
        res = zero(UInt64)
        for (shift, j) in enumerate(((i - 1) * k + 1):min(i * k, length(seq)))
            res |= UInt64(BioSequences.encode(Alphabet(seq), seq[j])) << ((shift - 1) * N)
        end
        return res
    end

    function test_words(seq)
        w = SymbolWords(seq)
        A = Alphabet(seq)
        N = BioSequences.bits_per_symbol(A)
        @test 64 * n_words(w) + n_tail_bits(w) == N * length(seq)
        @test 0 <= n_tail_bits(w) < 64
        @test all(i -> word(w, i) == naive_word(seq, i), 1:n_words(w))
        @test tail_word(w) == naive_word(seq, n_words(w) + 1)

        # Pairs are in 4-bit encoding for nucleotides
        four = A isa NucleicAcidAlphabet ? LongDNA{4}(seq) : seq
        n = n_word_pairs(A, w)
        @test all(i -> word_pair(A, w, i) == naive_word.((four,), (2i - 1, 2i)), 1:n)
        @test tail_word_pair(A, w) == naive_word.((four,), (2n + 1, 2n + 2))
    end

    for A in (DNAAlphabet{2}, DNAAlphabet{4}, AminoAcidAlphabet)
        k = div(64, BioSequences.bits_per_symbol(A()))
        parent = randseq(A(), 5k)
        for len in (0, 1, k - 1, k, k + 1, 2k - 1, 2k, 2k + 1, 3k + 2)
            test_words(parent[1:len])
            for start in (1, 2, k - 1, k, k + 1, k + 2)
                test_words(view(parent, start:(start + len - 1)))
            end
            # Do not read beyond the end of the storage
            test_words(view(parent, (5k - len + 1):5k))
        end
        resizable = ResizableSeq(parent)
        popfirst!(resizable)
        test_words(resizable)
    end
end
