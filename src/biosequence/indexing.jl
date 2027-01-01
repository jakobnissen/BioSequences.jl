###
### Indexing
###
###
### Indexing methods for mutable biological sequences.
###
### This file is a part of BioJulia.
### License is MIT: https://github.com/BioJulia/BioSequences.jl/blob/master/LICENSE.md

@inline function Base.iterate(seq::BioSequence, i::Int = firstindex(seq))
    return (i % UInt) - 1 < (lastindex(seq) % UInt) ? (@inbounds seq[i], i + 1) : nothing
end

lastbitindex(x::BioSequence) = bitindex(x, lastindex(x))
firstbitindex(x::BioSequence) = bitindex(x, firstindex(x))

## Bounds checking
function Base.checkbounds(x::BioSequence, i::Integer)
    return firstindex(x) ≤ i ≤ lastindex(x) || throw(BoundsError(x, i))
end

function Base.checkbounds(x::BioSequence, locs::AbstractVector{Bool})
    return length(x) == length(locs) || throw(BoundsError(x, lastindex(locs)))
end

@inline function Base.checkbounds(seq::BioSequence, locs::AbstractVector)
    for i in locs
        checkbounds(seq, i)
    end
    return true
end

@inline function Base.checkbounds(seq::BioSequence, range::AbstractUnitRange{<:Integer})
    return if !isempty(range) && (first(range) < 1 || last(range) > length(seq))
        throw(BoundsError(seq, range))
    end
end

## Getindex
Base.@propagate_inbounds function Base.getindex(x::BioSequence, i::Integer)
    @boundscheck checkbounds(x, i)
    data = extract_encoded_element(x, i)
    return decode(Alphabet(x), data)
end

Base.@propagate_inbounds function Base.getindex(x::BioSequence, bools::AbstractVector{Bool})
    @boundscheck checkbounds(x, bools)
    return copy_selected(x, bools)
end

# The caller must check that x and bools have the same length.
function copy_selected(x::BioSequence, bools::AbstractVector{Bool})
    Base.require_one_based_indexing(bools)
    res = owning_type(x)(undef, count(bools))
    ind = 0
    @inbounds for i in eachindex(bools)
        if bools[i]
            ind += 1
            res[ind] = x[i]
        end
    end
    return res
end

Base.@propagate_inbounds function Base.getindex(x::BioSequence, i::AbstractVector{<:Integer})
    @boundscheck checkbounds(x, i)
    res = owning_type(x)(undef, length(i))
    offset = firstindex(i) - 1
    @inbounds for ind in eachindex(res)
        res[ind] = x[i[ind + offset]]
    end
    return res
end

# Forward to range indexing, so that x[:] and x[1:end] return the same type.
Base.getindex(x::BioSequence, ::Colon) = x[Base.OneTo(length(x))]

## Setindex
Base.@propagate_inbounds function Base.setindex!(x::BioSequence, v, i::Integer)
    @boundscheck checkbounds(x, i)
    vT = convert(eltype(typeof(x)), v)
    data = encode(Alphabet(x), vT)
    return encoded_setindex!(x, data, i)
end

"""
    setindex!(seq::BioSequence, x, locs)

Set the symbols of `seq` at the indices `locs` to the elements of `x`. This is
the function called by `seq[locs] = x`. `locs` can be a range or vector of
indices, a vector of `Bool`, or `:`. Throw a `DimensionMismatch` if the length
of `x` differs from the number of indices.

!!! warning
    The result is unspecified if `x` aliases `seq`.
    If it might, pass `copy(x)` instead.

# Examples
```jldoctest
julia> seq = dna"ACGTTG";

julia> seq[2:3] = dna"TT";

julia> seq
6nt DNA Sequence:
ATTTTG
```
"""
Base.@propagate_inbounds function Base.setindex!(seq::BioSequence, x, locs::AbstractVector{<:Integer})
    @boundscheck checkbounds(seq, locs)
    @boundscheck if length(x) != length(locs)
        throw(DimensionMismatch("Attempt to assign $(length(x)) values to $(length(locs)) destinations"))
    end
    x = unalias(seq, x)
    for (i, xi) in zip(locs, x)
        @boundscheck checkbounds(seq, i)
        seq[i] = xi
    end
    return seq
end

Base.@propagate_inbounds function Base.setindex!(seq::BioSequence, x, locs::AbstractVector{Bool})
    Base.require_one_based_indexing(locs)
    @boundscheck checkbounds(seq, locs)
    n = count(locs)
    @boundscheck if length(x) != n
        throw(DimensionMismatch("Attempt to assign $(length(x)) values to $n destinations"))
    end
    x = unalias(seq, x)
    j = firstindex(x)
    @inbounds for i in eachindex(locs)
        if locs[i]
            seq[i] = x[j]
            j = nextind(x, j)
        end
    end
    return seq
end

function Base.setindex!(seq::BioSequence, x, ::Colon)
    return setindex!(seq, x, 1:lastindex(seq))
end
