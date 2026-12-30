"""
    LongSubSeq(seq, range)

A fixed-length view sharing the storage of a sequence. Changes through the
view affect the original sequence and vice versa. Unless otherwise stated,
the result of a mutating function is unspecified if its source arguments
alias the destination. Resizing a `ResizableSeq` can leave the view pointing
to the previous allocation.

```jldoctest
julia> view(dna"TAGA", 2:3)
2nt DNA Sequence:
AG
```
"""
struct LongSubSeq{A <: Alphabet} <: BioSequence{A}
    data::RefVector{UInt64}
    len_offset::UInt64

    global function new_longsubseq(::Type{A}, data::RefVector{UInt64}, packed::UInt64) where {A}
        return new{A}(data, packed)
    end
end

const OwnedSeq{A} = Union{LongSequence{A}, ResizableSeq{A}}
const OffsetSeq{A} = Union{LongSubSeq{A}, ResizableSeq{A}}
const FixedSeq{A} = Union{LongSequence{A}, LongSubSeq{A}}
const SeqOrView{A} = Union{LongSequence{A}, OffsetSeq{A}}

const LENGTH_MASK = (UInt64(1) << 58) - 1
@inline function pack_length(len::Integer, off::Integer)
    0 <= len <= LENGTH_MASK || throw(ArgumentError("invalid sequence length: $len"))
    return (UInt64(off) << 58) | UInt64(len)
end

Base.length(x::LongSequence) = x.len
Base.length(x::OffsetSeq) = Int(x.len_offset & LENGTH_MASK)
offset(::LongSequence) = 0
offset(x::OffsetSeq) = Int(x.len_offset >> 58)
encoded_data_eltype(::Type{<:SeqOrView}) = UInt
symbols_per_data_element(x::SeqOrView) = div(64, bits_per_symbol(x))

Base.similar(::LongSubSeq{A}, n::Integer) where {A} = LongSequence{A}(undef, n)
Base.empty(::LongSubSeq{A}) where {A} = LongSequence{A}()
Base.copy(x::SeqOrView) = copyto!(similar(x), x)

Base.@propagate_inbounds function LongSubSeq{A}(seq::SeqOrView{B}, part::AbstractUnitRange{<:Integer}) where {A, B}
    if !(recoding_scheme(A(), B()) isa Copyable)
        throw(ArgumentError("incompatible view alphabet"))
    end
    @boundscheck checkbounds(seq, part)
    isempty(part) && return new_longsubseq(A, seq.data, zero(UInt64))
    start = bitindex(seq, first(part))
    data = RefVector(memoryref(memoryref(seq.data), Int(index(start))))
    return new_longsubseq(A, data, pack_length(length(part), offset(start)))
end

LongSubSeq{A}(seq::SeqOrView) where {A} = LongSubSeq{A}(seq, 1:length(seq))
LongSubSeq(seq::SeqOrView{A}) where {A} = LongSubSeq{A}(seq)
Base.@propagate_inbounds LongSubSeq(seq::SeqOrView{A}, r::AbstractUnitRange) where {A} = LongSubSeq{A}(seq, r)
LongSubSeq(seq::SeqOrView, ::Colon) = LongSubSeq(seq)
Base.@propagate_inbounds Base.view(seq::SeqOrView, r::Union{Colon, AbstractUnitRange}) = LongSubSeq(seq, r)
owning_type(::LongSubSeq{A}) where {A} = LongSequence{A}

@inline region(x::SeqOrView, r) = view(x, r)

# OneTo identifies a prefix at dispatch time. It shares the storage and the
# known zero bit offset of the original LongSequence.
@inline function region(x::LongSequence{A}, r::Base.OneTo{Int}) where {A}
    checkbounds(x, r)
    return new_longsequence(A, x.data, length(r))
end
