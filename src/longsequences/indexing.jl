###
### LongSequence specific specializations of src/biosequence/indexing.jl
###
### This file is a part of BioJulia.
### License is MIT: https://github.com/BioJulia/BioSequences.jl/blob/master/LICENSE.md

# Basic get/setindex methods
@inline function bitindex(x::SeqOrView, i::Integer)
    N = BitsPerSymbol(Alphabet(typeof(x)))
    return bitindex(N, UInt64, i) + offset(x)
end

@inline function extract_encoded_element(x::SeqOrView, i::Integer)
    bi = bitindex(x, i % UInt)
    return extract_encoded_element(bi, x.data) % UInt
end

# More efficient due to copyto!
function Base.getindex(seq::SeqOrView, part::AbstractUnitRange{<:Integer})
    @boundscheck checkbounds(seq, part)
    newseq = owning_type(seq)(undef, length(part))
    return copyto!(newseq, view(seq, part))
end

# More efficient due to copyto!
function Base.setindex!(
        seq::SeqOrView,
        other::SeqOrView,
        locs::AbstractUnitRange{<:Integer}
    )
    @boundscheck checkbounds(seq, locs)
    @boundscheck if length(other) != length(locs)
        throw(DimensionMismatch("Attempt to assign $(length(other)) values to $(length(locs)) destinations"))
    end
    copyto!(view(seq, locs), other)
    return seq
end

@inline function encoded_setindex!(
        seq::SeqOrView{A},
        bin::Unsigned,
        i::Integer
    ) where {A <: Alphabet}
    return encoded_setindex!(seq, bin, bitindex(seq, i))
end

@inline function encoded_setindex!(s::SeqOrView, v::Unsigned, i::BitIndex)
    vi, off = i
    data = s.data
    bits = @inbounds data[vi]
    v_ = v % UInt64
    @inbounds data[vi] = (v_ << off) | (bits & ~(bitmask(i) << off))
    return s
end
