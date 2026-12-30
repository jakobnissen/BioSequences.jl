# Number of words to allocate when growing to hold `words` words. This is the
# growth scheme of Vector in Base: Fast for small sizes, then by 1/8.
function overallocation(words::Int)
    exp2 = 8 * sizeof(words) - leading_zeros(words)
    return words + 3 * (1 << div(7 * exp2, 8)) + div(words, 8)
end

# Move to a new allocation, leaving room for `front` new symbols at the start.
# When growing at the end, put all spare words there. When growing at the front,
# split them between both ends. Otherwise, alternating between the ends would
# reallocate every time, since each allocation would lack room at the other end.
# The old Memory stays alive as long as any outstanding view references it.
function reallocate!(seq::ResizableSeq{A}, len::Int, front::Int, force::Bool) where {A}
    words = seq_data_len(A, len)
    mem = Memory{UInt64}(undef, force ? words : overallocation(words))
    front_spare = iszero(front) ? 0 : div(length(mem) - words, 2)
    data = iszero(front_spare) ? RefVector(mem) : RefVector(memoryref(mem, front_spare + 1))
    tmp = new_resizableseq(A, data, pack_length(len, 0))
    n = min(length(seq), len)
    copyto!(view(tmp, (front + 1):(front + n)), view(seq, 1:n))
    seq.data = tmp.data
    seq.len_offset = tmp.len_offset
    return seq
end

"""
    resize!(seq::ResizableSeq, len, force=false)

Change the length of `seq`, retaining capacity unless `force` is true.
Initialize newly added positions before reading them.
"""
function Base.resize!(seq::ResizableSeq, len::Integer, force::Bool = false)
    packed = pack_length(len, offset(seq))
    capacity = length(seq.data) * symbols_per_data_element(seq)
    if force || len > capacity - div(offset(seq), bits_per_symbol(seq))
        return reallocate!(seq, Int(len), 0, force)
    end
    seq.len_offset = packed
    return seq
end

function grow_front!(seq::ResizableSeq, n::Int)
    len = length(seq) + n
    len <= LENGTH_MASK || throw(ArgumentError("sequence too long"))
    mem = parent(seq.data)
    bps = bits_per_symbol(seq)
    words, symbols = fldmod(div(offset(seq), bps) - n, symbols_per_data_element(seq))
    off = symbols * bps
    start = first(only(parentindices(seq.data))) + words
    start < 1 && return reallocate!(seq, len, n, false)
    packed = pack_length(len, off)
    seq.data = RefVector(memoryref(mem, start))
    seq.len_offset = packed
    return seq
end

function Base.pushfirst!(seq::ResizableSeq, x)
    code = encode(Alphabet(seq), convert(eltype(seq), x))
    grow_front!(seq, 1)
    encoded_setindex!(seq, code, 1)
    return seq
end

function Base.popfirst!(seq::ResizableSeq)
    isempty(seq) && throw(ArgumentError("sequence must be non-empty"))
    x = first(seq)
    rest = view(seq, 2:length(seq))
    seq.data = rest.data
    seq.len_offset = rest.len_offset
    return x
end

"""
    prepend!(seq::ResizableSeq, other)

Add the sequence `other` to the beginning of `seq`.
Modifies and returns `seq`.

!!! warning
    The result is unspecified if `other` aliases `seq`.
    If it might, pass `copy(other)` instead.

# Examples
```jldoctest
julia> prepend!(ResizableSeq(dna"ACG"), dna"TT")
5nt DNA Sequence:
TTACG
```
"""
function Base.prepend!(seq::ResizableSeq, other)
    # If other is seq itself, input keeps referring to the old content.
    scheme, input = prepare_source(Alphabet(seq), other)
    n = length(input)
    iszero(n) && return seq
    grow_front!(seq, n)
    copy_encoded!(scheme, view(seq, 1:n), input)
    return seq
end

# Reject operations that would otherwise move symbols before trying to resize.
Base.deleteat!(seq::FixedSeq, i::Integer) = deleteat!(seq, i:i)
function Base.deleteat!(seq::FixedSeq, i::UnitRange{<:Integer})
    throw(ArgumentError("deleteat! requires a resizable sequence"))
end

function Base.filter!(f, seq::FixedSeq)
    throw(ArgumentError("filter! requires a resizable sequence"))
end

function Base.filter(f, seq::FixedSeq{A}) where {A}
    tmp = filter!(f, ResizableSeq(seq))
    return new_longsequence(A, tmp.data, length(tmp))
end

"""
    reverse!(seq::LongSequence)

Reverse a biological sequence `seq` in place.
"""
Base.reverse!(seq::LongSequence{<:Alphabet}) = _reverse!(seq, BitsPerSymbol(seq))

"""
    reverse(seq::LongSequence)

Create reversed copy of a biological sequence.
"""
Base.reverse(seq::LongSequence{<:Alphabet}) = _reverse(seq, BitsPerSymbol(seq))

# Fast path for non-inplace reversion
@inline function _reverse(seq::LongSequence{A}, B::BT) where {
        A <: Alphabet,
        BT <: Union{BitsPerSymbol{2}, BitsPerSymbol{4}, BitsPerSymbol{8}},
    }
    cp = LongSequence{A}(undef, unsigned(length(seq)))
    reverse_data_copy!(identity, cp.data, seq.data, seq_data_len(seq) % UInt, B)
    return zero_offset!(cp)
end

_reverse(seq::LongSequence{<:Alphabet}, ::BitsPerSymbol) = reverse!(copy(seq))

# Generic fallback
function _reverse!(seq::LongSequence{<:Alphabet}, ::BitsPerSymbol)
    i, j = 1, lastindex(seq)
    @inbounds while i < j
        seq[i], seq[j] = seq[j], seq[i]
        i += 1
        j -= 1
    end
    return seq
end

@inline function _reverse!(seq::LongSequence{<:Alphabet}, B::BT) where {
        BT <: Union{BitsPerSymbol{2}, BitsPerSymbol{4}, BitsPerSymbol{8}},
    }
    # We need to account for the fact that the seq may not use all its stored data
    reverse_data!(identity, seq.data, seq_data_len(seq) % UInt, B)
    return zero_offset!(seq)
end


# Reversion of chunk bits may have left-shifted data in chunks, this function right shifts
# all chunks by up to 63 bits.
# This is written so it SIMD parallelizes - careful with changes
@inline function zero_offset!(seq::LongSequence{A}) where {A <: Alphabet}
    offs = (64 - offset(bitindex(seq, length(seq)) + bits_per_symbol(A()))) % UInt
    return zero_offset!(seq, offs)
end

@inline function zero_offset!(seq::LongSequence{A}, offs::UInt) where {A <: Alphabet}
    isempty(seq) && return seq
    iszero(offs) && return seq
    rshift = offs
    lshift = 64 - rshift
    len = seq_data_len(seq)
    @inbounds if !iszero(lshift)
        this = seq.data[1]
        for i in 1:(len - 1)
            next = seq.data[i + 1]
            seq.data[i] = (this >>> (unsigned(rshift) & 63)) | (next << (unsigned(lshift) & 63))
            this = next
        end
        seq.data[len] >>>= (unsigned(rshift) & 63)
    end
    return seq
end

# Reverse chunks in data vector and each symbol within a chunk. Chunks may have nonzero
# offset after use, so use zero_offset!
@inline function reverse_data!(pred, data::RefVector{UInt64}, len::UInt, B::BT) where {
        BT <: Union{BitsPerSymbol{2}, BitsPerSymbol{4}, BitsPerSymbol{8}},
    }
    @inbounds @simd ivdep for i in 1:(len >>> 1)
        data[i], data[len - i + 1] = pred(reversebits(data[len - i + 1], B)), pred(reversebits(data[i], B))
    end
    return @inbounds if isodd(len)
        data[len >>> 1 + 1] = pred(reversebits(data[len >>> 1 + 1], B))
    end
end

@inline function reverse_data_copy!(
        pred, dst::RefVector{UInt64}, src::RefVector{UInt64}, len::UInt,
        B::BT
    ) where {BT <: Union{BitsPerSymbol{2}, BitsPerSymbol{4}, BitsPerSymbol{8}}}
    return @inbounds @simd for i in eachindex(dst)
        dst[i] = pred(reversebits(src[len - i + 1], B))
    end
end

"""
    complement!(seq)

Complement the biological sequence `seq` in place.
"""
function complement!(seq::LongSequence{A}) where {A <: StandardNucleotideAlphabet}
    seqdata = seq.data
    @inbounds for i in 1:seq_data_len(seq)
        seqdata[i] = complement_bitpar(seqdata[i], Alphabet(seq))
    end
    return seq
end

function complement!(s::OffsetSeq{A}) where {A <: StandardNucleotideAlphabet}
    bps = bits_per_symbol(A())
    bi = firstbitindex(s)
    i = 1
    stop = lastbitindex(s) + bps
    @inbounds while (!iszero(offset(bi)) & (bi < stop))
        s[i] = complement(s[i])
        bi += bps
        i += 1
    end
    @inbounds for j in index(bi):(index(stop) - 1)
        s.data[j] = complement_bitpar(s.data[j], Alphabet(s))
        bi += 64
        i += symbols_per_data_element(s)
    end
    @inbounds while bi < stop
        s[i] = complement(s[i])
        bi += bps
        i += 1
    end
    return s
end

function reverse_complement!(seq::LongSequence{<:StandardNucleotideAlphabet})
    pred = x -> complement_bitpar(x, Alphabet(seq))
    reverse_data!(pred, seq.data, seq_data_len(seq) % UInt, BitsPerSymbol(seq))
    return zero_offset!(seq)
end

function reverse_complement(seq::LongSequence{<:StandardNucleotideAlphabet})
    cp = typeof(seq)(undef, unsigned(length(seq)))
    pred = x -> complement_bitpar(x, Alphabet(seq))
    reverse_data_copy!(pred, cp.data, seq.data, seq_data_len(seq) % UInt, BitsPerSymbol(seq))
    return zero_offset!(cp)
end
