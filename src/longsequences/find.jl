###
### Bit-parallel search
###
###
### Counting and finding symbols in packed sequences, one word at a time.
###
### This file is a part of BioJulia.
### License is MIT: https://github.com/BioJulia/BioSequences.jl/blob/master/LICENSE.md

"The word where only the lowest bit in each symbol is set."
@inline low_bits(::BitsPerSymbol{N}) where {N} = div(typemax(UInt64), typemax(UInt64) >>> (64 - N))

"Set the lowest bit of each symbol in `x` with a nonzero code, and zero all other bits."
@inline function nonzero_symbols(B::BitsPerSymbol{N}, x::UInt64) where {N}
    # Collect all bits of the symbol in its lowest bit
    shift = N >>> 1
    while !iszero(shift)
        x |= x >>> (shift & 63)
        shift >>>= 1
    end
    return x & low_bits(B)
end

"""
    match_bits(f, A::Alphabet, x::UInt64) -> UInt64

Set the lowest bit of each symbol in the packed word `x` for which the predicate `f` is true,
and zero all other bits. Whether one symbol matches does not depend on the other symbols,
which may be invalid.

Counting and finding symbols only differ in how they use these bits, so this is the only
function to implement to support a new predicate in [`count_matches`](@ref),
[`find_first_match`](@ref) and [`find_last_match`](@ref).
"""
function match_bits end

@inline function match_bits(f::ComposedFunction{typeof(!)}, A::Alphabet, x::UInt64)
    return ~match_bits(f.inner, A, x) & low_bits(BitsPerSymbol(A))
end

"Predicate for the symbols with a specific code. `pattern` is that code repeated to fill a word."
struct HasCode <: Function
    pattern::UInt64
end

HasCode(B::BitsPerSymbol, code::UInt) = HasCode(UInt64(code) * low_bits(B))

@inline function match_bits(f::HasCode, A::Alphabet, x::UInt64)
    B = BitsPerSymbol(A)
    return ~nonzero_symbols(B, x ⊻ f.pattern) & low_bits(B)
end

# C and G are the two codes with different bits
@inline function match_bits(::typeof(isGC), A::TwoBitNucleotideAlphabet, x::UInt64)
    return (x ⊻ (x >>> 1)) & low_bits(BitsPerSymbol(A))
end

# Bits are A, C, G, T from the lowest. Needs C or G, but neither A nor T.
@inline function match_bits(::typeof(isGC), A::FourBitNucleotideAlphabet, x::UInt64)
    return ((x >>> 1) | (x >>> 2)) & ~(x | (x >>> 3)) & low_bits(BitsPerSymbol(A))
end

# enumerate_nibbles gives the number of set bits in each symbol, from 0 to 4
@inline function match_bits(::typeof(isambiguous), A::FourBitNucleotideAlphabet, x::UInt64)
    n = enumerate_nibbles(x)
    return ((n >>> 1) | (n >>> 2)) & low_bits(BitsPerSymbol(A))
end

@inline function match_bits(::typeof(iscertain), A::FourBitNucleotideAlphabet, x::UInt64)
    n = enumerate_nibbles(x)
    return n & ~((n >>> 1) | (n >>> 2)) & low_bits(BitsPerSymbol(A))
end

# Set the lowest bit of each byte which is at least `n`, where 0 < n <= 0x80.
# The top bit is handled separately, so the addition never carries into the next byte.
@inline function bytes_at_least(x::UInt64, n::UInt8)
    low = low_bits(BitsPerSymbol{8}())
    return ((((x & (0x7f * low)) + (0x80 - n) * low) | x) >>> 7) & low
end

# The codes are ordered: First the certain amino acids, then the ambiguous ones, then
# AA_Term, which is certain, and finally AA_Gap.
@inline function match_bits(::typeof(isambiguous), ::AminoAcidAlphabet, x::UInt64)
    return bytes_at_least(x, 0x16) & ~bytes_at_least(x, 0x1a)
end

@inline function match_bits(::typeof(iscertain), ::AminoAcidAlphabet, x::UInt64)
    uncertain = bytes_at_least(x, 0x16) & ~bytes_at_least(x, 0x1a) | bytes_at_least(x, 0x1b)
    return uncertain ⊻ low_bits(BitsPerSymbol{8}())
end

"Count the symbols in `seq` where `f` is true, using [`match_bits`](@ref)."
function count_matches(f::F, seq::SeqOrView) where {F}
    A = Alphabet(seq)
    w = StoredWords(seq)
    n = n_words(w)
    iszero(n) && return 0
    first_bits = match_bits(f, A, word(w, 1)) & first_mask(w)
    isone(n) && return count_ones(first_bits & last_mask(w))
    res = count_ones(first_bits) + count_ones(match_bits(f, A, word(w, n)) & last_mask(w))
    for i in 2:(n - 1)
        res += count_ones(match_bits(f, A, word(w, i)))
    end
    return res
end

# Find functions check this many words per branch, so the checks can vectorize
const FIND_UNROLL = 8

"Find the first symbol in `seq` where `f` is true, using [`match_bits`](@ref)."
function find_first_match(f::F, seq::SeqOrView)::Union{Nothing, Int} where {F}
    A = Alphabet(seq)
    w = StoredWords(seq)
    n = n_words(w)
    iszero(n) && return nothing
    bits = match_bits(f, A, word(w, 1)) & first_mask(w)
    i = 1
    if n > 1 && iszero(bits)
        i = 2
        while i + FIND_UNROLL <= n
            any_bits = zero(UInt64)
            for j in i:(i + FIND_UNROLL - 1)
                any_bits |= match_bits(f, A, word(w, j))
            end
            iszero(any_bits) || break
            i += FIND_UNROLL
        end
        bits = match_bits(f, A, word(w, i))
        while iszero(bits) && i < n
            i += 1
            bits = match_bits(f, A, word(w, i))
        end
    end
    i == n && (bits &= last_mask(w))
    return iszero(bits) ? nothing : symbol_index(w, i, trailing_zeros(bits))
end

"Find the last symbol in `seq` where `f` is true, using [`match_bits`](@ref)."
function find_last_match(f::F, seq::SeqOrView)::Union{Nothing, Int} where {F}
    A = Alphabet(seq)
    w = StoredWords(seq)
    i = n_words(w)
    iszero(i) && return nothing
    bits = match_bits(f, A, word(w, i)) & last_mask(w)
    if i > 1 && iszero(bits)
        i -= 1
        while i > FIND_UNROLL
            any_bits = zero(UInt64)
            for j in (i - FIND_UNROLL + 1):i
                any_bits |= match_bits(f, A, word(w, j))
            end
            iszero(any_bits) || break
            i -= FIND_UNROLL
        end
        bits = match_bits(f, A, word(w, i))
        while iszero(bits) && i > 1
            i -= 1
            bits = match_bits(f, A, word(w, i))
        end
    end
    isone(i) && (bits &= first_mask(w))
    return iszero(bits) ? nothing : symbol_index(w, i, 63 - leading_zeros(bits))
end

@inline function find_next_match(f, seq::SeqOrView, from::Int)
    res = find_first_match(f, @inbounds view(seq, from:lastindex(seq)))
    return isnothing(res) ? nothing : res + from - 1
end

@inline find_prev_match(f, seq::SeqOrView, from::Int) = find_last_match(f, region(seq, Base.OneTo(from)))

### Methods for the supported predicates

# We only dispatch on known alphabets, because new alphabets may implement == in surprising ways
const KnownSeq = SeqOrView{<:KNOWN_ALPHABETS}
const IsEqualTo = Base.Fix2{<:Union{typeof(==), typeof(isequal)}}
const IsUnequalTo = Union{Base.Fix2{typeof(!=)}, ComposedFunction{typeof(!), <:Base.Fix2{typeof(isequal)}}}

compared_symbol(f::Base.Fix2) = f.x
compared_symbol(f::ComposedFunction) = f.inner.x

# A symbol which is not in the alphabet is unequal to all symbols in the sequence
function _findnext(f::IsEqualTo, seq::KnownSeq, i::Int)
    code = tryencode(Alphabet(seq), compared_symbol(f))
    return isnothing(code) ? nothing : find_next_match(HasCode(BitsPerSymbol(seq), code), seq, i)
end

function _findprev(f::IsEqualTo, seq::KnownSeq, i::Int)
    code = tryencode(Alphabet(seq), compared_symbol(f))
    return isnothing(code) ? nothing : find_prev_match(HasCode(BitsPerSymbol(seq), code), seq, i)
end

function _findnext(f::IsUnequalTo, seq::KnownSeq, i::Int)
    code = tryencode(Alphabet(seq), compared_symbol(f))
    return isnothing(code) ? i : find_next_match(!HasCode(BitsPerSymbol(seq), code), seq, i)
end

function _findprev(f::IsUnequalTo, seq::KnownSeq, i::Int)
    code = tryencode(Alphabet(seq), compared_symbol(f))
    return isnothing(code) ? i : find_prev_match(!HasCode(BitsPerSymbol(seq), code), seq, i)
end

# For two-bit sequences, the answer to these is known in advance
const AmbiguousSeq = SeqOrView{<:Union{FourBitNucleotideAlphabet, AminoAcidAlphabet}}
const AmbiguityPredicate = Union{
    typeof(isambiguous), typeof(!isambiguous), typeof(iscertain), typeof(!iscertain),
}

_findnext(f::AmbiguityPredicate, seq::AmbiguousSeq, i::Int) = find_next_match(f, seq, i)
_findprev(f::AmbiguityPredicate, seq::AmbiguousSeq, i::Int) = find_prev_match(f, seq, i)

const StandardNucSeq = SeqOrView{<:StandardNucleotideAlphabet}
const GCPredicate = Union{typeof(isGC), typeof(!isGC)}

_findnext(f::GCPredicate, seq::StandardNucSeq, i::Int) = find_next_match(f, seq, i)
_findprev(f::GCPredicate, seq::StandardNucSeq, i::Int) = find_prev_match(f, seq, i)
