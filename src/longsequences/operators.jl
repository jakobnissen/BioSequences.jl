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
    ita, taila = iter_chunks(a)
    itb, tailb = iter_chunks(b)
    sa, sb = first_state(ita), first_state(itb)
    for _ in 1:(length(a) ÷ 32)
        a1, a2, sa = next_word_pair(A(), ita, sa)
        b1, b2, sb = next_word_pair(B(), itb, sb)
        (a1 == b1) & (a2 == b2) || return false
    end
    return last_word_pair(A(), ita, sa, taila...) == last_word_pair(B(), itb, sb, tailb...)
end

Base.:(==)(a::SeqOrView{A}, b::SeqOrView{A}) where {A <: Alphabet} = equal_chunks(a, b)

function equal_chunks(seq1::SeqOrView, seq2::SeqOrView)
    length(seq1) == length(seq2) || return false

    # If they share the same data
    isempty(seq1) && return true
    if seq1.data === seq2.data && firstbitindex(seq1) == firstbitindex(seq2)
        return true
    end

    # Check all filled UInts
    (it, (ch1, ch2, rm)) = iter_chunks(seq1, seq2)
    chunks = length(it)
    state = first_state(it)
    unroll = 8
    while chunks ≥ unroll
        same = true
        for _ in 1:unroll
            ((i, j), state) = iter_inbounds(it, state)
            same &= i == j
        end
        same || return false
        chunks -= unroll
    end
    itval = iterate(it, state)
    while itval !== nothing
        ((i, j), state) = itval
        i == j || return false
        itval = iterate(it, state)
    end

    # Check last coding UInt (or compare two zeros, if none)
    mask = UInt64(1) << (rm & 63) - 1
    return (ch1 & mask) == (ch2 & mask)
end

function Base.:(==)(seq1::LongSequence{A}, seq2::LongSequence{A}) where {A <: Alphabet}
    length(seq1) == length(seq2) || return false
    isempty(seq1) && return true
    (data1, data2) = (seq1.data, seq2.data)

    # Check all filled UInts
    nextind = nextposition(lastbitindex(seq1))
    last_chunk_index = index(nextind) % Int - 1
    i = 1
    unroll = 8
    while i + unroll - 2 < last_chunk_index
        same = true
        @inbounds for j in 0:(unroll - 1)
            same &= data1[i + j] == data2[i + j]
        end
        same || return false
        i += unroll
    end
    @inbounds for i in i:last_chunk_index
        data1[i] == data2[i] || return false
    end
    # Check last coding UInt, if any
    @inbounds if !iszero(offset(nextind))
        mask = UInt64(1) << (offset(nextind) & 63) - 1
        i = index(nextind)
        (data1[i] & mask) == (data2[i] & mask) || return false
    end
    return true
end

## Search
# We only dispatch on known alphabets, because new alphabets may implement == in surprising ways
function _findnext(
        cmp::Base.Fix2{<:Union{typeof(==), typeof(isequal)}},
        seq::SeqOrView{<:KNOWN_ALPHABETS},
        i::Int,
    )
    enc = tryencode(Alphabet(seq), cmp.x)
    enc === nothing && return nothing
    u_enc = enc * encoding_expansion(BitsPerSymbol(seq))
    f = x -> set_zero_encoding(BitsPerSymbol(seq), x ⊻ u_enc)
    return _findnext_nonzero(f, seq, i)
end

function _findnext(
        cmp::Union{<:Base.Fix2{typeof(!=)}, ComposedFunction{typeof(!), <:Base.Fix2{typeof(isequal)}}},
        seq::SeqOrView{<:KNOWN_ALPHABETS},
        i::Int,
    )
    x = cmp isa Base.Fix2 ? cmp.x : cmp.inner.x
    enc = tryencode(Alphabet(seq), x)
    enc === nothing && return i
    u_enc = enc * encoding_expansion(BitsPerSymbol(seq))
    f = x -> x ⊻ u_enc
    return _findnext_nonzero(f, seq, i)
end

@inline function _findnext_nonzero(
        f,
        seq::SeqOrView{<:KNOWN_ALPHABETS},
        i::Int,
    )
    vw = @inbounds view(seq, i:lastindex(seq))
    res = _findfirst_nonzero(f, vw)
    return res === nothing ? nothing : res + i - 1
end


# Find first index of seq, where f is a function that takes an encodung UInt64
# and will zero out every coding element we are not looking for.
function _findfirst_nonzero(f::Function, seq::SeqOrView{<:KNOWN_ALPHABETS})
    data = seq.data
    ((head, head_bits), (body_i, body_stop), (tail, tail_bits)) = parts(seq)
    bps = bits_per_symbol(Alphabet(seq))

    # Use f to zero out all coding bits in head, and then mask to make sure all
    # noncoding bits are zero. Then, the chunk will be all zero if the element
    # we are not looking for is here.
    mask = (UInt(1) << (head_bits & 63)) - 1
    tz = trailing_zeros(f(head) & mask)
    tz < 64 && return div(tz % UInt, bps) % Int + 1
    # i is the current position. We just checked the head.
    i = div(head_bits % UInt, bps) % Int + 1

    # Now, process 8*64 bits at a time to improve SIMD, simply
    # skipping them if they are all zero.
    unroll = 8
    while body_i + unroll - 2 < body_stop
        u = zero(UInt64)
        for j in 0:(unroll - 1)
            u |= f(@inbounds(data[body_i + j]))
        end
        iszero(u) || break
        i += symbols_per_data_element(seq) * unroll
        body_i += unroll
    end

    # Check the remaining full chunks
    while body_i ≤ body_stop
        u = f(@inbounds(data[body_i]))
        if !iszero(u)
            tz = trailing_zeros(u)
            return i + div(tz % UInt, bps) % Int
        end
        body_i += 1
        i += symbols_per_data_element(seq)
    end

    # This is similar to the head
    mask = (UInt(1) << (tail_bits & 63)) - 1
    tz = trailing_zeros(f(tail) & mask)
    tz < 64 && return div(tz % UInt, bps) % Int + i
    return nothing
end

function _findprev(
        cmp::Base.Fix2{<:Union{typeof(==), typeof(isequal)}},
        seq::SeqOrView{<:KNOWN_ALPHABETS},
        i::Int,
    )
    enc = tryencode(Alphabet(seq), cmp.x)
    enc === nothing && return nothing
    u_enc = enc * encoding_expansion(BitsPerSymbol(seq))
    f = x -> set_zero_encoding(BitsPerSymbol(seq), x ⊻ u_enc)
    return _findprev_nonzero(f, seq, i)
end

function _findprev(
        cmp::Union{<:Base.Fix2{typeof(!=)}, ComposedFunction{typeof(!), <:Base.Fix2{typeof(isequal)}}},
        seq::SeqOrView{<:KNOWN_ALPHABETS},
        i::Int,
    )
    x = cmp isa Base.Fix2 ? cmp.x : cmp.inner.x
    enc = tryencode(Alphabet(seq), x)
    enc === nothing && return i
    u_enc = enc * encoding_expansion(BitsPerSymbol(seq))
    f = x -> x ⊻ u_enc
    return _findprev_nonzero(f, seq, i)
end

function _findprev_nonzero(
        f,
        seq::SeqOrView{<:KNOWN_ALPHABETS},
        i::Int,
    )
    vw = @inbounds view(seq, 1:i)
    return _findlast_nonzero(f, vw)
end

# See comments in the findfirst version of this function
function _findlast_nonzero(f::Function, seq::SeqOrView{<:KNOWN_ALPHABETS})
    data = seq.data
    ((head, head_bits), (body_stop, body_i), (tail, tail_bits)) = parts(seq)
    i = lastindex(seq)
    bps = bits_per_symbol(Alphabet(seq))
    # This part is slightly different, because the coding bits are shifted to the right,
    # but we need to count the leading bits.
    # So, we set all the unused bits to zero, then count leading zeros, and then
    # subtract the unused bits from the leading zero count
    mask = (UInt(1) << (tail_bits & 63)) - 1
    lz = leading_zeros(f(tail) & mask)
    if lz < 64
        zero_symbols = div((lz - (64 - tail_bits)) % UInt, bps) % Int
        return i - zero_symbols
    end
    i -= div(tail_bits % UInt, bps) % Int
    unroll = 8
    # Cast to signed to prevent overflow
    (body_i, body_stop) = (body_i % Int, body_stop % Int)
    while body_i - unroll + 2 > body_stop
        u = zero(UInt64)
        for j in 0:(unroll - 1)
            u |= f(@inbounds(data[body_i - j]))
        end
        iszero(u) || break
        i -= symbols_per_data_element(seq) * unroll
        body_i -= unroll
    end
    while body_i ≥ body_stop
        u = f(@inbounds(data[body_i]))
        if !iszero(u)
            lz = leading_zeros(u)
            leading_symbols = (div(lz % UInt, bps) % Int)
            return i - leading_symbols
        end
        body_i -= 1
        i -= symbols_per_data_element(seq)
    end
    mask = (UInt(1) << (head_bits & 63)) - 1
    lz = leading_zeros(f(head) & mask)
    if lz < 64
        zero_symbols = div((lz - (64 - head_bits)) % UInt, bps) % Int
        return i - zero_symbols
    end
    return nothing
end

encoding_expansion(::BitsPerSymbol{8}) = 0x0101010101010101
encoding_expansion(::BitsPerSymbol{4}) = 0x1111111111111111
encoding_expansion(::BitsPerSymbol{2}) = 0x5555555555555555

# For every 8-bit chunk, if the chunk is all zeros, set the lowest bit in the chunk,
# else, zero the chunk.
# E.g. 0x_0a_b0_0c_00_fe_00_ff_4e -> 0x_00_00_00_01_00_01_00_00
function set_zero_encoding(B::BitsPerSymbol{8}, enc::UInt64)
    enc = ~enc
    enc &= enc >> 4
    enc &= enc >> 2
    enc &= enc >> 1
    return enc & encoding_expansion(B)
end

function set_zero_encoding(B::BitsPerSymbol{4}, enc::UInt64)
    enc = ~enc
    enc &= enc >> 2
    enc &= enc >> 1
    return enc & encoding_expansion(B)
end

function set_zero_encoding(B::BitsPerSymbol{2}, enc::UInt64)
    enc = ~enc
    enc &= enc >> 1
    return enc & encoding_expansion(B)
end
