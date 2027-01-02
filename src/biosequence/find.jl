###
### Finders
###
###
### Finding positions meeting predicates in biological sequence types.
###
### This file is a part of BioJulia.
### License is MIT: https://github.com/BioJulia/BioSequences.jl/blob/master/LICENSE.md

Base.findfirst(f::Function, seq::BioSequence) = findnext(f, seq, firstindex(seq))
Base.findlast(f::Function, seq::BioSequence) = findprev(f, seq, lastindex(seq))

function Base.findnext(f::Function, seq::BioSequence, start::Integer)
    start = Int(start)::Int
    start > lastindex(seq) && return nothing
    @boundscheck (start < 1 && throw(BoundsError(seq, start)))
    return @inline _findnext(f, seq, start)
end

function Base.findprev(f::Function, seq::BioSequence, start::Integer)
    start = Int(start)::Int
    start < 1 && return nothing
    @boundscheck (start > lastindex(seq) && throw(BoundsError(seq, start)))
    return @inline _findprev(f, seq, start)
end

function _findnext(f::Function, seq::BioSequence, start::Int)
    @inbounds for i in start:lastindex(seq)
        if f(seq[i])
            return i
        end
    end
    return nothing
end

function _findprev(f::Function, seq::BioSequence, start::Int)
    @inbounds for i in start:-1:firstindex(seq)
        if f(seq[i])
            return i
        end
    end
    return nothing
end

# For two-bit alphabet
# N.B: The isgap and isambiguous have identical definitions but are separate methods to avoid
# ambiguity errors.
_findnext(::typeof(isambiguous), ::TwoBitSeq, ::Int) = nothing
_findprev(::typeof(isambiguous), ::TwoBitSeq, ::Int) = nothing
_findnext(::typeof(isgap), ::TwoBitSeq, ::Int) = nothing
_findprev(::typeof(isgap), ::TwoBitSeq, ::Int) = nothing

_findnext(::typeof(iscertain), ::TwoBitSeq, from::Int) = from
_findprev(::typeof(iscertain), ::TwoBitSeq, from::Int) = from
_findnext(::typeof(!isambiguous), ::TwoBitSeq, from::Int) = from
_findprev(::typeof(!isambiguous), ::TwoBitSeq, from::Int) = from
_findnext(::typeof(!isgap), ::TwoBitSeq, from::Int) = from
_findprev(::typeof(!isgap), ::TwoBitSeq, from::Int) = from

# Finding specific symbols
Base.findnext(x::DNA, seq::BioSequence{<:DNAAlphabet}, start::Integer) = findnext(isequal(x), seq, start)
Base.findnext(x::RNA, seq::BioSequence{<:RNAAlphabet}, start::Integer) = findnext(isequal(x), seq, start)
Base.findnext(x::AminoAcid, seq::BioSequence{AminoAcidAlphabet}, start::Integer) = findnext(isequal(x), seq, start)

Base.findprev(x::DNA, seq::BioSequence{<:DNAAlphabet}, start::Integer) = findprev(isequal(x), seq, start)
Base.findprev(x::RNA, seq::BioSequence{<:RNAAlphabet}, start::Integer) = findprev(isequal(x), seq, start)
Base.findprev(x::AminoAcid, seq::BioSequence{AminoAcidAlphabet}, start::Integer) = findprev(isequal(x), seq, start)

Base.findfirst(x::DNA, seq::BioSequence{<:DNAAlphabet}) = findfirst(isequal(x), seq)
Base.findfirst(x::RNA, seq::BioSequence{<:RNAAlphabet}) = findfirst(isequal(x), seq)
Base.findfirst(x::AminoAcid, seq::BioSequence{AminoAcidAlphabet}) = findfirst(isequal(x), seq)

Base.findlast(x::DNA, seq::BioSequence{<:DNAAlphabet}) = findlast(isequal(x), seq)
Base.findlast(x::RNA, seq::BioSequence{<:RNAAlphabet}) = findlast(isequal(x), seq)
Base.findlast(x::AminoAcid, seq::BioSequence{AminoAcidAlphabet}) = findlast(isequal(x), seq)

# Finding gaps
_findnext(::typeof(isgap), seq::BioSequence, i::Int) = _findnext(==(gap(eltype(seq))), seq, i)
_findprev(::typeof(isgap), seq::BioSequence, i::Int) = _findprev(==(gap(eltype(seq))), seq, i)

function _findnext(::ComposedFunction{typeof(!), typeof(isgap)}, seq::BioSequence, i::Int)
    return _findnext(!=(gap(eltype(seq))), seq, i)
end

function _findprev(::ComposedFunction{typeof(!), typeof(isgap)}, seq::BioSequence, i::Int)
    return _findprev(!=(gap(eltype(seq))), seq, i)
end

# Finding runs of the same symbol
struct Homopolymers{S <: BioSequence}
    seq::S
    min_len::Int

    global function new_homopolymers(seq::S, min_len::Int) where {S <: BioSequence}
        return new{S}(seq, min_len)
    end
end

"""
    homopolymers(seq::BioSequence, min_len::Integer)

Get a lazy iterator of the `UnitRange{Int}` index ranges of all runs of at least
`min_len` identical symbols in `seq`, in order.
Each range emitted is maximal in length.
This implies all emitted ranges are nonempty and disjoint.
Throw an `ArgumentError` if `min_len` is less than 1.

Symbols are compared with `==`, so `dna"AANA"` has one run of length 2.
Gaps and ambiguous symbols work as any other symbol.

To check if all symbols in `seq` are identical, use `allequal(seq)`.

# Examples
```jldoctest
julia> seq = dna"TAAAACGGGTNNN";

julia> collect(homopolymers(seq, 3))
3-element Vector{UnitRange{Int64}}:
 2:5
 7:9
 11:13

julia> [run for run in homopolymers(seq, 3) if iscertain(seq[first(run)])]
2-element Vector{UnitRange{Int64}}:
 2:5
 7:9

julia> isempty(homopolymers(seq, 5))
true
```
"""
function homopolymers(seq::BioSequence, min_len::Integer)
    min_len < 1 && throw(ArgumentError("min_len must be at least 1, got $min_len"))
    return new_homopolymers(seq, Int(min_len)::Int)
end

Base.eltype(::Type{<:Homopolymers}) = UnitRange{Int}
Base.IteratorSize(::Type{<:Homopolymers}) = Base.SizeUnknown()

# The state is the index of the first symbol after the previous run
function Base.iterate(x::Homopolymers, start::Int = 1)
    seq = x.seq
    len = length(seq)
    while start <= len - x.min_len + 1
        symbol = @inbounds seq[start]
        stop = start
        while stop < len && @inbounds(seq[stop + 1]) == symbol
            stop += 1
        end
        stop - start + 1 >= x.min_len && return (start:stop, stop + 1)
        start = stop + 1
    end
    return nothing
end
