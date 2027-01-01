# Private fallback for sequences whose interface only provides scalar access.
# Index 1 refers to source[start]. Writes go through to the source, which
# must keep its length for the lifetime of this region.
struct SequenceRegion{A, S <: BioSequence{A}} <: BioSequence{A}
    source::S
    start::Int
    len::Int
end
Base.length(x::SequenceRegion) = x.len
owning_type(::Type{SequenceRegion{A, S}}) where {A, S} = owning_type(S)
Base.similar(x::SequenceRegion, n::Integer) = similar(x.source, n)
Base.setindex!(x::SequenceRegion, v, i::Integer) = setindex!(x.source, v, x.start + (i - 1))
encoded_data_eltype(::Type{SequenceRegion{A, S}}) where {A, S} = encoded_data_eltype(S)
extract_encoded_element(x::SequenceRegion, i::Integer) = extract_encoded_element(x.source, x.start + (i - 1))
encoded_setindex!(x::SequenceRegion, code, i::Integer) = encoded_setindex!(x.source, code, x.start + (i - 1))

function region(x::BioSequence, r)
    checkbounds(x, r)
    return SequenceRegion(x, Int(first(r)), length(r))
end
region(x::AbstractVector, r) = view(x, r)
region(x::AbstractString, r) = SubString(x, r)

function checked_region(x, start, n)
    iszero(n) && return region(x, firstindex(x):(firstindex(x) - 1))
    firstindex(x) <= start <= lastindex(x) && n - 1 <= lastindex(x) - Int(start) ||
        throw(BoundsError(x, (start, n)))
    return region(x, Int(start):(Int(start) + (Int(n) - 1)))
end

function check_string_start(s, start, n)
    1 <= start <= ncodeunits(s) && n - 1 <= ncodeunits(s) - Int(start) ||
        throw(BoundsError(s, (start, n)))
    return isvalid(s, Int(start)) || throw(Base.StringIndexError(s, start))
end

function checked_region(s::AbstractString, start, n)
    iszero(n) && return SubString(s, 1, 0)
    check_string_start(s, start, n)
    stop = nextind(s, Int(start), Int(n) - 1)
    stop <= lastindex(s) || throw(BoundsError(s, (start, n)))
    return SubString(s, Int(start), stop)
end

storage_owner(x::SequenceRegion) = storage_owner(x.source)
owner_span(x::SequenceRegion) = owner_span(x.source)[x.start:(x.start + x.len - 1)]
function snapshot_source(x::SequenceRegion)
    return SequenceRegion(copy(x), 1, x.len)
end
