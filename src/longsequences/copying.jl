@inline normalize_resizable_seq(x::ResizableSeq{A}) where {A} =
    new_longsubseq(A, x.data, x.len_offset)

# The half-open range of bits that x occupies in its Memory.
@inline function bitspan(x::SeqOrView)
    start = 64 * (Base.memoryindex(memoryref(x.data)) - 1) + offset(x)
    return start, start + length(x) * bits_per_symbol(x)
end

# This is exact, because the storage of packed sequences is private. No two of them
# can refer to the same address through different Memory objects.
# Views can only change the alphabet to one with the same encoding, so all overlapping
# sequences also have the same packing. Hence, only the Copyable scheme can have
# overlapping packed arguments. The same goes for translation.
@inline function overlaps(a::SeqOrView, b::SeqOrView)
    parent(a.data) === parent(b.data) || return false
    a_start, a_stop = bitspan(a)
    b_start, b_stop = bitspan(b)
    return max(a_start, b_start) < min(a_stop, b_stop)
end

snapshot_source(x::LongSubSeq) = view(copy(x), :)

function try_copy_encoded!(::Copyable, dst::FixedSeq, src::FixedSeq)
    N = length(dst)
    overlapping = overlaps(dst, src)
    if overlapping && first(bitspan(dst)) > first(bitspan(src))
        copy_backwards!(dst, src)
        return nothing
    end

    id = firstbitindex(dst)
    is = firstbitindex(src)
    rest = N * bits_per_symbol(dst)
    dstdata = dst.data
    srcdata = src.data

    # For an aligned destination, realign full words in one pass.
    # Leave partial words to the masked loop so adjacent symbols survive.
    if iszero(offset(id)) && rest >= 64 && !overlapping
        words, rest = divrem(rest, 64)
        d, s = Int(index(id)), Int(index(is))
        shift = offset(is)
        if iszero(shift)
            copyto!(dstdata, d, srcdata, s, words)
        else
            @inbounds @simd for i in 0:(words - 1)
                dstdata[d + i] = (srcdata[s + i] >> shift) | (srcdata[s + i + 1] << ((64 - shift) & 63))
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

# Copy from the end, so symbols in src are read before dst overwrites them when dst
# begins after src in the same Memory.
# This is used to handle aliasing.
function copy_backwards!(dst::FixedSeq, src::FixedSeq)
    rest = (length(dst) * bits_per_symbol(dst)) % UInt
    # Position of the last bit yet to be copied
    id = firstbitindex(dst) + (rest - 1)
    is = firstbitindex(src) + (rest - 1)
    dstdata = dst.data
    srcdata = src.data
    @inbounds while rest > 0
        # Move the top `k` remaining bits, bounded by the start of either word.
        k = min(offset(id) + 1, offset(is) + 1, rest)
        dshift = (offset(id) + 1 - k) & 63
        sshift = (offset(is) + 1 - k) & 63
        m = bitmask(k) << dshift
        x = dstdata[index(id)]
        y = (srcdata[index(is)] >> sshift) << dshift
        dstdata[index(id)] = (y & m) | (x & ~m)
        id -= k
        is -= k
        rest -= k
    end
    return nothing
end

# Pack the codes of src[i:i+n-1] in a word. Also return the index of the first
# element that cannot be encoded, or nothing.
@inline function encode_chunk(scheme, A, src, i, n)
    word = zero(UInt64)
    for k in 0:(n - 1)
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
    @inbounds for k in 0:(n - 1)
        code, failed = ascii_code(A, src[i + k])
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
    return @inbounds dst.data[j] = (dst.data[j] & ~mask) | ((word << shift) & mask)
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
        write_partial!(dst, j, word, offset(dst), head * b)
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
        write_partial!(dst, j, word, 0, tail * bits_per_symbol(dst))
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
        dst.data[j + 1] = b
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
