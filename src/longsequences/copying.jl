@inline normalize_resizable_seq(x::ResizableSeq{A}) where A =
    new_longsubseq(A, x.data, x.len_offset)

shares_storage(dst::SeqOrView, src::SeqOrView) = parent(dst.data) === parent(src.data)

# A fixed destination can defer overlap handling to the packed copy loop.
# A resize or splice may move the input before that loop runs.
needs_snapshot(::FixedSeq, ::SeqOrView) = false
snapshot_source(x::LongSubSeq) = view(copy(x), :)

function try_copy_encoded!(scheme::Copyable, dst::FixedSeq, src::FixedSeq)
    N = length(dst)
    if shares_storage(dst, src)
        # Each RefVector extends to the end of the same allocation. Their
        # length difference gives the distance between starting words.
        # Include the offsets within those words to get a distance in symbols.
        delta = (length(src.data) - length(dst.data)) * symbols_per_data_element(dst) +
            div(offset(dst) - offset(src), bits_per_symbol(dst))
        if 0 < delta < N
            return try_copy_encoded!(scheme, dst, copy(src))
        end
    end

    id = firstbitindex(dst)
    is = firstbitindex(src)
    rest = N * bits_per_symbol(dst)
    dstdata = dst.data
    srcdata = src.data

    # For a fresh, aligned destination, realign full words in one pass.
    # Leave partial words to the masked loop so adjacent symbols survive.
    if iszero(offset(id)) && rest >= 64 && parent(dstdata) !== parent(srcdata)
        words, rest = divrem(rest, 64)
        d, s = Int(index(id)), Int(index(is))
        shift = offset(is)
        if iszero(shift)
            copyto!(dstdata, d, srcdata, s, words)
        else
            @inbounds @simd for i in 0:words-1
                dstdata[d+i] = (srcdata[s+i] >> shift) | (srcdata[s+i+1] << ((64 - shift) & 63))
            end
        end
        id += 64words
        is += 64words
    end

    @inbounds while rest > 0
        # move `k` bits from `src` to `dst`
        x = dstdata[index(id)]
        y = srcdata[index(is)]
        if offset(id) < offset(is)
            y >>= (offset(is) - offset(id)) & 63
            k = min(64 - offset(is), rest)
        else
            y <<= (offset(id) - offset(is)) & 63
            k = min(64 - offset(id), rest)
        end
        m = bitmask(k) << offset(id)
        dstdata[index(id)] = y & m | x & ~m

        id += k
        is += k
        rest -= k
    end

    return nothing
end

# Pack the codes of src[i:i+n-1] in a word. Also return the index of the first
# element that cannot be encoded, or nothing.
@inline function encode_chunk(scheme, A, src, i, n)
    word = zero(UInt64)
    for k in 0:n-1
        code = tryrecode_at(scheme, A, src, i + k)
        isnothing(code) && return word, i + k
        word |= UInt64(code) << (k * bits_per_symbol(A))
    end
    return word, nothing
end

# Check once per word instead of once per byte so the loop can vectorize.
@inline function encode_chunk(::AsciiEncode, A, src, i, n)
    word = zero(UInt64)
    invalid = 0x00
    @inbounds for k in 0:n-1
        code, failed = ascii_code(A, src[i+k])
        invalid |= failed
        word |= UInt64(code) << (k * bits_per_symbol(A))
    end
    return word, iszero(invalid) ? nothing : first_invalid_byte(A, src, i)
end

# Only call this if there is an invalid byte at or after index i.
@noinline function first_invalid_byte(A, src, i)
    while iszero(last(ascii_code(A, src[i])))
        i += 1
    end
    return i
end

@inline function write_partial!(dst, j, word, shift, bits)
    mask = bitmask(bits) << shift
    @inbounds dst.data[j] = (dst.data[j] & ~mask) | ((word << shift) & mask)
end

function try_copy_encoded!(
    scheme::RecodingScheme, dst::FixedSeq, src::Union{AbstractVector, BioSequence}
)::Union{Nothing, Int}
    b = bits_per_symbol(dst)
    n = length(dst)
    i = firstindex(src)
    j = 1
    if !iszero(offset(dst)) && n > 0
        head = min(n, div(64 - offset(dst), b))
        word, bad = encode_chunk(scheme, Alphabet(dst), src, i, head)
        isnothing(bad) || return bad
        write_partial!(dst, j, word, offset(dst), head*b)
        i += head
        j += 1
        n -= head
    end
    return write_remainder!(scheme, dst, j, src, i, n)
end

# Write src[i:i+n-1] to dst, starting at the first bit of word j.
function write_remainder!(scheme, dst, j, src, i, n)
    width = symbols_per_data_element(dst)
    words, tail = divrem(n, width)
    for _ in 1:words
        word, bad = encode_chunk(scheme, Alphabet(dst), src, i, width)
        isnothing(bad) || return bad
        @inbounds dst.data[j] = word
        i += width
        j += 1
    end
    if tail > 0
        word, bad = encode_chunk(scheme, Alphabet(dst), src, i, tail)
        isnothing(bad) || return bad
        write_partial!(dst, j, word, 0, tail*bits_per_symbol(dst))
    end
    return nothing
end

function write_remainder!(scheme::Union{TwoToFour, FourToTwo}, dst, j, src::FixedSeq, i, n)
    iszero(n) && return nothing
    rest = i == 1 ? src : view(src, i:length(src))
    if scheme isa FourToTwo && count(iscertain, rest) != n
        return findfirst(!iscertain, rest)::Int + i - 1
    end
    write_chunks!(scheme, dst, j, rest)
    return nothing
end

function write_chunks!(::TwoToFour, dst, j, src)
    it, (word, bits) = iter_chunks(src)
    A = Alphabet(src)
    state = first_state(it)
    @inbounds for _ in 1:length(it)
        a, b, state = next_word_pair(A, it, state)
        dst.data[j] = a
        dst.data[j+1] = b
        j += 2
    end
    a, b = last_word_pair(A, it, state, word, bits)
    if bits >= 32
        @inbounds dst.data[j] = a
        j += 1
        a = b
        bits -= 32
    end
    iszero(bits) || write_partial!(dst, j, a, 0, 2bits)
    return nothing
end

@inline compress_pair(a, b) = UInt64(four_to_two_bits(a)) | (UInt64(four_to_two_bits(b)) << 32)

function write_chunks!(::FourToTwo, dst, j, src)
    it, (word, bits) = iter_chunks(src)
    A = Alphabet(src)
    state = first_state(it)
    @inbounds for _ in 1:div(length(it), 2)
        a, b, state = next_word_pair(A, it, state)
        dst.data[j] = compress_pair(a, b)
        j += 1
    end
    a, b = last_word_pair(A, it, state, word, bits)
    tail = div(bits, 2) + 32 * isodd(length(it))
    iszero(tail) || write_partial!(dst, j, compress_pair(a, b), 0, tail)
    return nothing
end
