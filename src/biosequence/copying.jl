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

# Select the scheme before changing the source representation. The returned
# pair travels together to copy_encoded!. length(input) is the number of
# destination symbols on success. Only AsciiEncode consumes UTF-8 bytes.
function prepare_source(A, src)
    src isa AbstractVector{UInt8} && throw(ArgumentError("wrap bytes in StringView(bytes)"))
    scheme = RecodingScheme(A, typeof(src))
    return scheme, scheme isa AsciiEncode ? codeunits(src) : normalize_resizable_seq(src)
end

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

# Fix the range of a source, so that it keeps referring to the same symbols if it is
# the sequence being resized. Resizing does not overwrite existing symbols.
pin_source(x) = x
pin_source(x::BioSequence) = region(x, 1:length(x))

"""
    copy!(dst::BioSequence, src)

Replace the contents of `dst`. If the lengths differ, call `resize!` on
`dst`, or throw a `DimensionMismatch` if `dst` has a fixed length.
Encoding errors can leave a partial result.

!!! warning
    The result is unspecified if `src` aliases `dst`.
    If it might, pass `copy(src)` instead.
"""
function Base.copy!(dst::BioSequence, src::RecodingSource)
    dst === src && return dst
    scheme, input = prepare_source(Alphabet(dst), src)
    fit_length!(dst, length(input))
    copy_encoded!(scheme, normalize_resizable_seq(dst), input)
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
    scheme, input = prepare_source(Alphabet(dst), src)
    copy_encoded!(scheme, region(dst_region, Base.OneTo(length(input))), input)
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
    A = Alphabet(dst)
    scheme, input = prepare_region(A, src, soff, n)
    bad = try_copy_encoded!(scheme, target, input)
    if !isnothing(bad)
        # prepare_region counts bytes for ASCII encoding. With multibyte
        # characters the string may contain fewer than n characters.
        src isa AbstractString && checked_region(src, soff, n)
        throw_encode_error(A, input, bad, Int(soff) - 1)
    end
    return dst
end

# Like prepare_source for n symbols starting at src[start]. Index 1 of the
# returned input is index start of src.
function prepare_region(A, src, start, n)
    if RecodingScheme(A, typeof(src)) isa AsciiEncode
        bytes = codeunits(src)
        iszero(n) && return AsciiEncode(), view(bytes, 1:0)
        check_string_start(src, start, n)
        # Every successfully encoded byte is one complete character.
        return AsciiEncode(), view(bytes, Int(start):(Int(start) + (Int(n) - 1)))
    end
    return prepare_source(A, checked_region(src, start, n))
end
