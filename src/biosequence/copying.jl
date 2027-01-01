"""
    normalize_resizable_seq(x)

Return a `LongSubSeq` for a `ResizableSeq` and pass all other inputs through
unchanged. This optimization lets packed copy kernels reuse their existing
`LongSubSeq` specializations for `ResizableSeq` inputs and destinations.

The view shares storage and captures the current length and bit offset.
Normalize the destination after resizing it.
"""
@inline normalize_resizable_seq(x) = x

# These inputs support indexed reads and bounded regions. Other iterables
# with a known length use the streaming constructor.
const RecodingSource = Union{BioSequence, AbstractVector, AbstractString}

# Overlap handling
# ----------------
# Mutating functions should not return garbage when a source overlaps the symbols
# they write. This is a best-effort safety measure, and only documented for copyto!
# between packed sequences:
# * Overlap between packed sequences is detected exactly, see longsequences/copying.jl.
# * Other sources are assumed not to overlap unless they are known to. We cannot see
#   through types that wrap a sequence, and do not copy just in case.
#
# The try_copy_encoded! kernels handle overlap between their arguments. Callers must
# only protect a source from what they write or remove before calling the kernel.

# The sequence that x reads from, and the indices it covers there.
storage_owner(x) = x
owner_span(x) = 1:length(x)

"""
    overlaps(a, b)::Bool

Whether `a` and `b` are known to refer to any of the same symbols in memory.
"""
function overlaps(a, b)
    return storage_owner(a) === storage_owner(b) && !isdisjoint(owner_span(a), owner_span(b))
end

# The snapshot has the same type as the input, so unalias is inferrable.
snapshot_source(src) = copy(src)
unalias(written, src) = overlaps(written, src) ? snapshot_source(src) : src
unalias(written, src::EncodedSource) = with_data(src, unalias(written, src.data))

# Fix the range of a source, so that it keeps referring to the same symbols if it is
# the sequence being resized. Resizing does not overwrite existing symbols.
pin_source(x) = x
pin_source(x::BioSequence) = region(x, 1:length(x))
pin_source(x::EncodedSource) = with_data(x, pin_source(x.data))

"""
    copy!(dst::BioSequence, src)

Replace the contents of `dst`. If the lengths differ, call `resize!` on
`dst`, or throw a `DimensionMismatch` if `dst` is not resizable.
Encoding errors can leave a partial result.

!!! warning
    The result is unspecified if `src` aliases `dst`.
    If it might, pass `copy(src)` instead.
"""
function Base.copy!(dst::BioSequence, src::RecodingSource)
    dst === src && return dst
    input = EncodedSource(Alphabet(dst), src)
    fit_length!(dst, length(input))
    copy_encoded!(normalize_resizable_seq(dst), input)
    return dst
end

"""
    copyto!(dst::BioSequence, src)

Copy into the prefix of `dst`, leaving any suffix unchanged.
Encoding errors can leave a partial result.

!!! warning
    The result is unspecified if `src` aliases `dst`, unless both are a
    `LongSequence`, `LongSubSeq` or `ResizableSeq`. These types guarantee
    correct behaviour even when `src` and `dst` alias.
"""
function Base.copyto!(dst::BioSequence, src::RecodingSource)
    dst === src && return dst
    dst_region = normalize_resizable_seq(dst)
    input = EncodedSource(Alphabet(dst), src)
    copy_encoded!(region(dst_region, Base.OneTo(length(input))), input)
    return dst
end

"""
    copyto!(dst::BioSequence, doff, src, soff, n)

Copy `n` symbols from `src` at `soff` into `dst` at `doff`. For strings,
`soff` is a string index and `n` counts characters.

!!! warning
    The result is unspecified if `src` aliases `dst`, unless both are a
    `LongSequence`, `LongSubSeq` or `ResizableSeq`. These types guarantee
    correct behaviour even when `src` and `dst` alias.

# Examples
```jldoctest
julia> seq = dna"ACGTTG";

julia> copyto!(seq, 2, seq, 1, 4)
6nt DNA Sequence:
AACGTG
```
"""
function Base.copyto!(dst::BioSequence, doff::Integer, src::RecodingSource, soff::Integer, n::Integer)
    n < 0 && throw(ArgumentError("negative copy length"))
    target = checked_region(dst, doff, n)
    input = EncodedSource(Alphabet(dst), src, soff, n)
    bad = try_copy_encoded!(target, input)
    if !isnothing(bad)
        # EncodedSource counts bytes for ASCII encoding. With multibyte
        # characters the string may contain fewer than n characters.
        src isa AbstractString && checked_region(src, soff, n)
        throw_encode_error(input, bad)
    end
    return dst
end
