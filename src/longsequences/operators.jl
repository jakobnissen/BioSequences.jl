### Comparisons
# DNA and RNA symbols have the same 4-bit representations, including T and U.
@inline comparison_key(::StandardNucleotideAlphabet, x) = reinterpret(UInt8, x)
@inline comparison_key(::Alphabet, x) = x

Base.isless(a::SeqOrView{A}, b::SeqOrView{A}) where {A <: Alphabet} = sequence_isless(a, b)
Base.isless(a::SeqOrView{<:StandardNucleotideAlphabet}, b::SeqOrView{<:StandardNucleotideAlphabet}) =
    sequence_isless(a, b)

function sequence_isless(a::SeqOrView, b::SeqOrView)
    @inbounds for i in 1:min(length(a), length(b))
        x = comparison_key(Alphabet(a), a[i])
        y = comparison_key(Alphabet(b), b[i])
        x == y || return isless(x, y)
    end
    return length(a) < length(b)
end

function Base.:(==)(a::SeqOrView{A}, b::SeqOrView{B}) where {A, B}
    if !(A <: StandardNucleotideAlphabet && B <: StandardNucleotideAlphabet)
        throw(ArgumentError("Equality is not defined between $(typeof(a)) and $(typeof(b))"))
    end
    if bits_per_symbol(A()) == bits_per_symbol(B())
        return equal_chunks(a, b)
    end
    length(a) == length(b) || return false

    # Each complete pair represents 32 nucleotides in either encoding.
    wa, wb = SymbolWords(a), SymbolWords(b)
    for i in 1:n_word_pairs(A(), wa)
        a1, a2 = word_pair(A(), wa, i)
        b1, b2 = word_pair(B(), wb, i)
        (a1 == b1) & (a2 == b2) || return false
    end
    return tail_word_pair(A(), wa) == tail_word_pair(B(), wb)
end

Base.:(==)(a::SeqOrView{A}, b::SeqOrView{A}) where {A <: Alphabet} = equal_chunks(a, b)

function equal_chunks(seq1::SeqOrView, seq2::SeqOrView)
    length(seq1) == length(seq2) || return false

    # If they share the same data
    isempty(seq1) && return true
    if seq1.data === seq2.data && firstbitindex(seq1) == firstbitindex(seq2)
        return true
    end

    wa, wb = SymbolWords(seq1), SymbolWords(seq2)
    n = n_words(wa)
    i = 1
    # Only branch once for every 8 words, so the comparisons can vectorize
    while i + 7 <= n
        same = true
        for j in i:(i + 7)
            same &= word(wa, j) == word(wb, j)
        end
        same || return false
        i += 8
    end
    for j in i:n
        word(wa, j) == word(wb, j) || return false
    end
    return tail_word(wa) == tail_word(wb)
end
