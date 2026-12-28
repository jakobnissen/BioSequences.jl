# Word-oriented adaptation of rapidhash (https://github.com/Nicoshev/rapidhash).
# Use the same constants and three independent accumulators as Julia's hash_bytes.
const RAPID_SECRET = (
    0x2d358dccaa6c78a5,
    0x8bb84b93962eacc9,
    0x4b33a62ed433d4a3,
    0xaaaaaaaaaaaaaaaa,
)

@inline function rapid_mix(a::UInt64, b::UInt64)
    product = widemul(a, b)
    return (product % UInt64) ⊻ UInt64(product >> 64)
end

function Base.hash(seq::SeqOrView, seed::UInt)
    alphabet = Alphabet(seq)
    it, (word, bits) = iter_chunks(seq)
    state = first_state(it)
    pairs = alphabet isa TwoBitNucleotideAlphabet ? length(it) : length(it) ÷ 2
    k1, k2, k3, k4 = RAPID_SECRET
    h = UInt64(seed) ⊻ rapid_mix(UInt64(seed) ⊻ k3, k2)
    if pairs >= 3
        h2 = h3 = h
        while pairs >= 3
            a, b, state = next_word_pair(alphabet, it, state)
            h = rapid_mix(a ⊻ k1, b ⊻ h)
            a, b, state = next_word_pair(alphabet, it, state)
            h2 = rapid_mix(a ⊻ k2, b ⊻ h2)
            a, b, state = next_word_pair(alphabet, it, state)
            h3 = rapid_mix(a ⊻ k3, b ⊻ h3)
            pairs -= 3
        end
        h ⊻= h2 ⊻ h3
    end
    for _ in 1:pairs
        a, b, state = next_word_pair(alphabet, it, state)
        h = rapid_mix(a ⊻ k3, b ⊻ h)
    end

    # Finalize with a zero-padded pair and the symbol count, including when
    # the sequence ends on a pair boundary.
    a, b = last_word_pair(alphabet, it, state, word, bits)
    product = widemul(a ⊻ k2, b ⊻ h)
    return rapid_mix((product % UInt64) ⊻ k4, UInt64(product >> 64) ⊻ k2 ⊻ UInt64(length(seq))) % UInt
end
