"""
    gc_content(seq::BioSequence) -> Float64

Calculate GC content of `seq`, i.e. the number of symbols that are `DNA_C` or `DNA_G`
divided by the length of the sequence.
This is computed as `count(isGC, seq) / length(seq)`, so custom sequence types can
make it faster by implementing `Base.count(::typeof(isGC), seq)`.

# Examples
```jldoctest
julia> gc_content(dna"AGCTA")
0.4

julia> gc_content(rna"UAGCGA")
0.5
```
"""
gc_content(seq::NucleotideSeq) = count(isGC, seq) / length(seq)
Base.count(::typeof(isGC), seq::NucleotideSeq) = count_naive(isGC, seq)
Base.count(::typeof(isGC), seq::StandardNucSeq) = count_matches(isGC, seq)

# Aliases
"""
    matches(a::BioSequence, b::BioSequence) -> Int

Count the number of positions where `a` and `b` are equal.
Throw a `DimensionMismatch` if the lengths of `a` and `b` differ.
This function does not provide any special handling of ambiguous symbols,
so e.g. `DNA_A` does not match `DNA_N`.
DNA and RNA are interchangeable, so `DNA_T` matches `RNA_U`.

# Examples
```jldoctest
julia> matches(dna"TAWNNA", dna"TACCTA")
3

julia> matches(dna"AAC", dna"AAG")
2

julia> matches(dna"TAG", rna"UAG")
3
```
"""
function matches end

"""
    mismatches(a::BioSequence, b::BioSequence) -> Int

Count the number of positions where `a` and `b` differ.
Throw a `DimensionMismatch` if the lengths of `a` and `b` differ.
This function does not provide any special handling of ambiguous symbols,
so e.g. `DNA_A` does not match `DNA_N`.
DNA and RNA are interchangeable, so `DNA_T` matches `RNA_U`.

# Examples
```jldoctest
julia> mismatches(dna"TAGCTA", dna"TACNTA")
2

julia> mismatches(dna"AAC", dna"AAG")
1

julia> mismatches(dna"TAG", rna"UAG")
0
```
"""
function mismatches end

Base.count(::typeof(isgap), seq::BioSequence) = count_naive(isgap, seq)
Base.count(::typeof(isgap), ::TwoBitSeq) = 0
Base.count(::typeof(isgap), seq::AmbiguousSeq) = count_symbol(seq, gap(eltype(seq)))

Base.count(::typeof(isambiguous), seq::BioSequence) = count_naive(isambiguous, seq)
Base.count(::typeof(isambiguous), ::TwoBitSeq) = 0
Base.count(::typeof(isambiguous), seq::AmbiguousSeq) = count_matches(isambiguous, seq)

Base.count(::typeof(iscertain), seq::BioSequence) = count_naive(iscertain, seq)
Base.count(::typeof(iscertain), seq::TwoBitSeq) = length(seq)
Base.count(::typeof(iscertain), seq::AmbiguousSeq) = count_matches(iscertain, seq)

# Fallback implementation
function count_naive(pred, seq::BioSequence)
    n = 0
    for i in seq
        n += pred(i)::Bool
    end
    return n
end

@noinline function throw_different_lengths(a::Int, b::Int)
    throw(DimensionMismatch("sequences must have the same length, got lengths $a and $b"))
end

# DNA and RNA are interchangeable, so T and U are the same symbol, like in `==` of sequences
same_symbol(a::DNA, b::RNA) = a === reinterpret(DNA, b)
same_symbol(a::RNA, b::DNA) = same_symbol(b, a)
same_symbol(a, b) = a == b

# Nucleotides and amino acids are never equal, so there is no need to look at the symbols
known_disjoint(::StandardNucleotideAlphabet, ::AminoAcidAlphabet) = true
known_disjoint(::AminoAcidAlphabet, ::StandardNucleotideAlphabet) = true
known_disjoint(::Alphabet, ::Alphabet) = false

function mismatches(a::BioSequence{A}, b::BioSequence{B}) where {A, B}
    len = length(a)
    len == length(b) || throw_different_lengths(len, length(b))
    return known_disjoint(A(), B()) ? len : mismatches_inner(a, b)
end

function matches(a::BioSequence, b::BioSequence)
    return length(a) - mismatches(a, b)
end

# The caller of these methods must check that the sequences have the same length
function mismatches_inner(a::BioSequence, b::BioSequence)
    n = 0
    for (i, j) in zip(a, b)
        n += !same_symbol(i, j)
    end
    return n
end

mismatches_inner(a::SeqOrView{A}, b::SeqOrView{A}) where {A} = count_different_codes(a, b)

# DNA and RNA have the same encoding, except that the number of bits may differ
function mismatches_inner(a::StandardNucSeq, b::StandardNucSeq)
    A, B = Alphabet(a), Alphabet(b)
    bits_per_symbol(A) == bits_per_symbol(B) && return count_different_codes(a, b)

    # Each pair represents 32 nucleotides in either encoding
    wa, wb = SymbolWords(a), SymbolWords(b)
    n = count_different_nibbles(tail_word_pair(A, wa), tail_word_pair(B, wb))
    for i in 1:n_word_pairs(A, wa)
        n += count_different_nibbles(word_pair(A, wa, i), word_pair(B, wb, i))
    end
    return n
end

# Resolve ambiguity between the two methods above
function mismatches_inner(a::SeqOrView{A}, b::SeqOrView{A}) where {A <: StandardNucleotideAlphabet}
    return count_different_codes(a, b)
end

@inline function count_different_nibbles((a1, a2)::NTuple{2, UInt64}, (b1, b2)::NTuple{2, UInt64})
    B = BitsPerSymbol{4}()
    return count_ones(nonzero_symbols(B, a1 ⊻ b1)) + count_ones(nonzero_symbols(B, a2 ⊻ b2))
end

# For sequences with the same encoding, XOR only tests whether each pair of codes differs.
# The meaning of the individual bit patterns does not matter.
function count_different_codes(a::SeqOrView, b::SeqOrView)
    B = BitsPerSymbol(a)
    # Alphabets with a single symbol may use zero bits
    iszero(bits_per_symbol(B)) && return 0
    wa, wb = SymbolWords(a), SymbolWords(b)

    n = count_ones(nonzero_symbols(B, tail_word(wa) ⊻ tail_word(wb)))
    for i in 1:n_words(wa)
        n += count_ones(nonzero_symbols(B, word(wa, i) ⊻ word(wb, i)))
    end
    return n
end

count_symbol(seq::BioSequence, sym::BioSymbol) = count_naive(==(sym), seq)

# A symbol which is not in the alphabet is unequal to all symbols in the sequence
function count_symbol(seq::SeqOrView, sym::BioSymbol)
    code = tryencode(Alphabet(seq), sym)
    return isnothing(code) ? 0 : count_matches(HasCode(BitsPerSymbol(seq), code), seq)
end

function Base.count(
        pred::Base.Fix2{<:Union{typeof(==), typeof(isequal)}, <:BioSymbol},
        s::BioSequence
    )
    return count_symbol(s, pred.x)
end
