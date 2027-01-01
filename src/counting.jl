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
If `b` is given, and the length of `a` and `b` differ, look only at the indices
of the shorter sequence.
This function does not provide any special handling of ambiguous symbols,
so e.g. `DNA_A` does not match `DNA_N`.

!!! warning
    Passing in two sequences with differing lengths is deprecated. In a future,
    breaking release of BioSequences, this will error.

# Examples
```jldoctest
julia> matches(dna"TAWNNA", dna"TACCTA")
3

julia> matches(dna"AACA", dna"AAG")
2
```
"""
function matches end

@deprecate(
    Base.count(::typeof(!=), a::BioSequence, b::BioSequence),
    count(splat(!=), zip(a, b)),
    false
)

"""
    mismatches(a::BioSequence, b::BioSequence) -> Int

Count the number of positions where `a` and `b` differ.
If `b` is given, and the length of `a` and `b` differ, look only at the indices
of the shorter sequence.
This function does not provide any special handling of ambiguous symbols,
so e.g. `DNA_A` does not match `DNA_N`.

!!! warning
    Passing in two sequences with differing lengths is deprecated. In a future,
    breaking release of BioSequences, this will error.

# Examples
```jldoctest
julia> mismatches(dna"TAGCTA", dna"TACNTA")
2

julia> mismatches(dna"AACA", dna"AAG")
1
```
"""
function mismatches end

@deprecate(
    Base.count(::typeof(==), a::BioSequence, b::BioSequence),
    count(splat(==), zip(a, b)),
    false
)

"""
    n_gaps(a::BioSequence, [b::BioSequence]) -> Int

Count the number of positions where `a` (or `b`, if present) have gaps.
If `b` is given, and the length of `a` and `b` differ, look only at the indices
of the shorter sequence.

!!! warning
    Passing in two sequences is deprecated. In a future, breaking release of
    BioSequences, this will throw a `MethodError`.

# Examples
```jldoctest
julia> n_gaps(dna"--TAC-WN-ACY")
4

julia> n_gaps(dna"TC-AC-", dna"-CACG")
2
```
"""
function n_gaps end

Base.count(::typeof(isgap), seq::BioSequence) = count_naive(isgap, seq)
Base.count(::typeof(isgap), ::TwoBitSeq) = 0
Base.count(::typeof(isgap), seq::AmbiguousSeq) = count_symbol(seq, gap(eltype(seq)))

@deprecate(
    Base.count(::typeof(isgap), a::BioSequence, b::BioSequence),
    count(((i, j),) -> isgap(i) | isgap(j), zip(a, b)),
    false
)

"""
    n_ambiguous(a::BioSequence, [b::BioSequence]) -> Int

Count the number of positions where `a` (or `b`, if present) have ambiguous symbols.
If `b` is given, and the length of `a` and `b` differ, look only at the indices
of the shorter sequence.
Gaps are not ambiguous.

!!! warning
    Passing in two sequences is deprecated. In a future, breaking release of
    BioSequences, this will throw a `MethodError`.


# Examples
```jldoctest
julia> n_ambiguous(dna"--TAC-WN-ACY")
3

julia> n_ambiguous(rna"UAYWW", rna"UAW")
1
```
"""
function n_ambiguous end

Base.count(::typeof(isambiguous), seq::BioSequence) = count_naive(isambiguous, seq)
Base.count(::typeof(isambiguous), ::TwoBitSeq) = 0
Base.count(::typeof(isambiguous), seq::AmbiguousSeq) = count_matches(isambiguous, seq)

@deprecate(
    Base.count(::typeof(isambiguous), a::BioSequence, b::BioSequence),
    count(((i, j),) -> isambiguous(i) | isambiguous(j), zip(a, b)),
    false
)

"""
    n_certain(a::BioSequence, [b::BioSequence]) -> Int

Count the number of positions where `a` (and `b`, if present) have certain (i.e. non-ambiguous
and non-gap) symbols.
If `b` is given, and the length of `a` and `b` differ, look only at the indices
of the shorter sequence.
Gaps are not certain.

!!! warning
    Passing in two sequences is deprecated. In a future, breaking release of
    BioSequences, this will throw a `MethodError`.


# Examples
```jldoctest
julia> n_certain(dna"--TAC-WN-ACY")
5

julia> n_certain(rna"UAYWW", rna"UAW")
2
```
"""
function n_certain end

Base.count(::typeof(iscertain), seq::BioSequence) = count_naive(iscertain, seq)
Base.count(::typeof(iscertain), seq::TwoBitSeq) = length(seq)
Base.count(::typeof(iscertain), seq::AmbiguousSeq) = count_matches(iscertain, seq)

@deprecate(
    Base.count(::typeof(iscertain), a::BioSequence, b::BioSequence),
    count(((i, j),) -> iscertain(i) & iscertain(j), zip(a, b)),
    false
)

# Fallback implementation
# (Urgh, we really shouldn't do these kinds of overloads of Base)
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

@deprecate(
    Base.count(f::Function, a::BioSequence, b::BioSequence),
    count(splat(f), a, b),
    false
)

@noinline function depwarn_lengths()
    return Base.depwarn(
        "Calling `mismatches` with sequences of differing lengths is deprecated,
        and will throw an exception in a future release of BioSequences.",
        :mismatches
    )
end

function mismatches_inner(a::BioSequence, b::BioSequence)
    length(a) == length(b) || depwarn_lengths()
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
# In this case, the result will always be zero.
function mismatches(a::BioSequence{A}, b::BioSequence{B}) where {A, B}
    return known_disjoint(A(), B()) ? min(length(a), length(b)) : mismatches_inner(a, b)
end

function matches(a::BioSequence, b::BioSequence)
    return min(length(a), length(b)) - mismatches(a, b)
end

# For identical alphabets, XOR only tests whether each pair of codes differs.
# The meaning of the individual bit patterns does not matter.
function mismatches_inner(a::SeqOrView{A}, b::SeqOrView{A}) where {A}
    length(a) == length(b) || depwarn_lengths()
    # Alphabets with a single symbol may use zero bits
    iszero(bits_per_symbol(A())) && return 0
    # TODO: Remove these lines when differing lengths throw
    prefix = Base.OneTo(min(length(a), length(b)))
    wa, wb = SymbolWords(region(a, prefix)), SymbolWords(region(b, prefix))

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

## Deprecate weird two-arg methods
for (sym, op, joiner) in [
        (:n_ambiguous, :isambiguous, :|),
        (:n_gaps, :isgap, :|),
        (:n_certain, :iscertain, :&),
    ]
    for (A, B) in [
            (:BioSequence, :BioSequence),
            (:FourBit, :FourBit),
            (:FourBit, :TwoBit),
            (:TwoBit, :FourBit),
            (:TwoBit, :TwoBit),
        ]
        @eval(
            @deprecate(
                $(sym)(a::$(A), b::$(B)),
                count(((i, j),) -> $(joiner)($(op)(i), $(op)(j)), zip(a, b)),
            )
        )
    end
    for T in [:BioSequence, TwoBit, FourBit, :(SeqOrView{<:AminoAcidAlphabet})]
        @eval(@deprecate($(sym)(a::$(T)), count($(op), a)))
    end
end
