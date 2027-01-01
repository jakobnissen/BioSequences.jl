"""
    SymbolWords(seq::SeqOrView)

Private random-access reader of the encoded symbols of `seq`, as if its first symbol
was stored in the lowest bits of the first word. Hence, equal sequences with the same
encoding give the same words, no matter their bit offsets.

* `word(w, i)` computes the `i`th full word, for `i in 1:n_words(w)`. It is not bounds checked.
* `tail_word(w)` contains the symbols after the last full word in its lowest
  `n_tail_bits(w)` bits, of which there are 0 to 63. All other bits are zero. Zero may also
  be the code of a symbol, so when searching for symbols, ignore matches in the unused bits.

This is deliberately not iterable, since iteration would silently skip the tail.

Use [`StoredWords`](@ref) instead to read the words as they are stored, without
realigning them.
"""
struct SymbolWords{T <: Union{Nothing, UInt8}}
    data::RefVector{UInt64}
    # Bit offset of the first symbol, or nothing if it is statically known to be zero
    shift::T
    n_bits::Int
end

SymbolWords(seq::LongSequence) = SymbolWords(seq.data, nothing, length(seq) * bits_per_symbol(seq))
SymbolWords(seq::OffsetSeq) = SymbolWords(seq.data, offset(seq) % UInt8, length(seq) * bits_per_symbol(seq))

n_words(w::SymbolWords) = w.n_bits >>> 6
n_tail_bits(w::SymbolWords) = w.n_bits & 63

@inline word(w::SymbolWords{Nothing}, i::Int) = @inbounds w.data[i]

@inline function word(w::SymbolWords{UInt8}, i::Int)
    shift = w.shift & 0x3f
    low = @inbounds(w.data[i]) >>> shift
    # If the shift is zero, the next word may not exist. Then, read the same word again,
    # and shift all its bits out. Avoid branches, such that loops can vectorize.
    high = @inbounds w.data[i + !iszero(shift)]
    return low | ((high << 1) << (0x3f - shift))
end

@inline function tail_word(w::SymbolWords)
    bits = n_tail_bits(w)
    iszero(bits) && return zero(UInt64)
    i = n_words(w) + 1
    shift = something(w.shift, 0x00) & 0x3f
    x = @inbounds(w.data[i]) >>> shift
    if shift + bits > 64
        x |= @inbounds(w.data[i + 1]) << (0x40 - shift)
    end
    return x & bitmask(bits)
end

# Read nucleotides in pairs of 4-bit encoded words, i.e. 32 nucleotides per pair, such that
# 2-bit and 4-bit sequences can be processed together. Only the built-in 2-bit alphabets
# need expansion. For other alphabets, this simply gives the words in pairs.
n_word_pairs(::Alphabet, w::SymbolWords) = n_words(w) >>> 1
n_word_pairs(::TwoBitNucleotideAlphabet, w::SymbolWords) = n_words(w)

@inline word_pair(::Alphabet, w::SymbolWords, i::Int) = (word(w, 2i - 1), word(w, 2i))
@inline word_pair(::TwoBitNucleotideAlphabet, w::SymbolWords, i::Int) = expand_word(word(w, i))

@inline expand_word(x::UInt64) = (two_to_four_bits(x % UInt32), two_to_four_bits((x >>> 32) % UInt32))

# The symbols after the last full pair, padded with zeros. May be empty.
@inline function tail_word_pair(::Alphabet, w::SymbolWords)
    tail = tail_word(w)
    return isodd(n_words(w)) ? (word(w, n_words(w)), tail) : (tail, zero(UInt64))
end

@inline function tail_word_pair(::TwoBitNucleotideAlphabet, w::SymbolWords)
    # Mask after expansion because zero padding expands to A.
    a, b = expand_word(tail_word(w))
    bits = 2 * n_tail_bits(w)
    return a & bitmask(bits), b & bitmask(max(bits - 64, 0))
end

"""
    StoredWords(seq::SeqOrView)

Private random-access reader of the words of `seq` exactly as they are stored.

* `word(w, i)` loads the `i`th word, for `i in 1:n_words(w)`. It is not bounds checked.
* The first and last words can contain bits that are not part of `seq`, and have arbitrary
  values. `first_mask(w)` and `last_mask(w)` have ones only at the bits that may be used.
  If there is only one word, both masks apply to it.
* `symbol_index(w, i, bit)` is the index in `seq` of the symbol containing the given
  zero-based bit of word `i`.

Since zero may be the code of a symbol, apply the masks to the result of searching a word,
and not to the word itself.

Use [`SymbolWords`](@ref) instead if the words must not depend on the bit offset.
"""
struct StoredWords{N, T <: Union{Nothing, UInt8}}
    data::RefVector{UInt64}
    # Bit offset of the first symbol, or nothing if it is statically known to be zero
    shift::T
    # Number of bits from the start of the first word to the end of the last symbol,
    # or zero if there are no symbols.
    stop::Int
end

function StoredWords(seq::SeqOrView)
    shift = seq isa LongSequence ? nothing : offset(seq) % UInt8
    stop = isempty(seq) ? 0 : offset(seq) + length(seq) * bits_per_symbol(seq)
    return StoredWords{bits_per_symbol(seq), typeof(shift)}(seq.data, shift, stop)
end

n_words(w::StoredWords) = (w.stop + 63) >>> 6
@inline word(w::StoredWords, i::Int) = @inbounds w.data[i]

@inline first_mask(w::StoredWords) = typemax(UInt64) << (something(w.shift, 0x00) & 0x3f)
@inline last_mask(w::StoredWords) = typemax(UInt64) >>> (-w.stop & 63)

@inline function symbol_index(w::StoredWords{N}, i::Int, bit::Int) where {N}
    return (64 * (i - 1) + bit - Int(something(w.shift, 0x00))) >>> trailing_zeros(N) + 1
end
