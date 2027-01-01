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

# Examples
```jldoctest
julia> matches(dna"TAWNNA", dna"TACCTA")
3

julia> matches(dna"AAC", dna"AAG")
2
```
"""
function matches end

"""
    mismatches(a::BioSequence, b::BioSequence) -> Int

Count the number of positions where `a` and `b` differ.
Throw a `DimensionMismatch` if the lengths of `a` and `b` differ.
This function does not provide any special handling of ambiguous symbols,
so e.g. `DNA_A` does not match `DNA_N`.

# Examples
```jldoctest
julia> mismatches(dna"TAGCTA", dna"TACNTA")
2

julia> mismatches(dna"AAC", dna"AAG")
1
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
function count_naive(pred, seqa::BioSequence, seqb::BioSequence)
    n = 0
    for (i, j) in zip(seqa, seqb)
        n += pred(i, j)::Bool
    end
    return n
end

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

# The caller must check that the sequences have the same length
function mismatches_inner(a::BioSequence, b::BioSequence)
    return count_naive(!=, a, b)
end

# Compile-time check with conservative fallback to `false`
# for unknown alphabets
Base.@assume_effects :foldable function known_disjoint(a::KNOWN_ALPHABETS, b::KNOWN_ALPHABETS)
    for i in a, j in b
        i == j && return false
    end
    return true
end

known_disjoint(::Alphabet, ::Alphabet) = false

# For the known alphabets (vast majojrity of cases), we can tell statically
# if the alphabets don't overlap, e.g. DNAAlphabet{2} and RNAAlphabet{4}.
# In this case, every position is a mismatch.
function mismatches(a::BioSequence{A}, b::BioSequence{B}) where {A, B}
    len = length(a)
    len == length(b) || throw_different_lengths(len, length(b))
    return known_disjoint(A(), B()) ? len : mismatches_inner(a, b)
end

function matches(a::BioSequence, b::BioSequence)
    return length(a) - mismatches(a, b)
end

# For identical alphabets, XOR only tests whether each pair of codes differs.
# The meaning of the individual bit patterns does not matter.
function mismatches_inner(a::SeqOrView{A}, b::SeqOrView{A}) where {A}
    # Alphabets with a single symbol may use zero bits
    iszero(bits_per_symbol(A())) && return 0
    wa, wb = SymbolWords(a), SymbolWords(b)

    B = BitsPerSymbol(A())
    n = count_ones(nonzero_symbols(B, tail_word(wa) ⊻ tail_word(wb)))
    for i in 1:n_words(wa)
        n += count_ones(nonzero_symbols(B, word(wa, i) ⊻ word(wb, i)))
    end
    return n
end

function count_symbol(seq::BioSequence, sym::BioSymbol)
    # We encode here in order to throw an exception
    encode(Alphabet(seq), sym)
    n = 0
    for i in seq
        n += (i == sym)::Bool
    end
    return n
end

function count_symbol(seq::SeqOrView, sym::BioSymbol)
    return count_matches(HasCode(BitsPerSymbol(seq), encode(Alphabet(seq), sym)), seq)
end

function Base.count(
        pred::Base.Fix2{<:Union{typeof(==), typeof(isequal)}, <:BioSymbol},
        s::BioSequence
    )
    return count_symbol(s, pred.x)
end
