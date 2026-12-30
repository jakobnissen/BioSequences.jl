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

# TODO: Revisit alias detection and when we need to copy the source.
# Both regions start at local index 1. In a copy from 1:3 to 2:4 of the same
# sequence, the first write would overwrite the second symbol to be read.
# Follow our own wrappers to the original sequence. The generic interface
# cannot detect distinct sequences that share storage internally.
storage_owner(x) = x
shares_storage(dst, src) = storage_owner(dst) === storage_owner(src)

# Preserve the input across writes or a resize. For a generic shared parent
# take a snapshot even if the two ranges happen to be disjoint.
# The snapshot has the same type as the input, so protect_source is inferrable.
needs_snapshot(dst, src) = shares_storage(dst, src)
snapshot_source(src) = copy(src)
protect_source(dst, src) = needs_snapshot(dst, src) ? snapshot_source(src) : src

"""
    copy!(dst::BioSequence, src)

Replace the contents of `dst`. If the lengths differ, call `resize!` on
`dst`, or throw a `DimensionMismatch` if `dst` has a fixed length.
Encoding errors can leave a partial result.
"""
function Base.copy!(dst::BioSequence, src::RecodingSource)
    dst === src && return dst
    scheme, input = prepare_source(Alphabet(dst), protect_source(dst, src))
    fit_length!(dst, length(input))
    copy_encoded!(scheme, normalize_resizable_seq(dst), input)
    return dst
end

"""
    copyto!(dst::BioSequence, src)

Copy into the prefix of `dst`, leaving any suffix unchanged.
Encoding errors can leave a partial result.
"""
function Base.copyto!(dst::BioSequence, src::RecodingSource)
    dst === src && return dst
    dst_region = normalize_resizable_seq(dst)
    scheme, input = prepare_source(Alphabet(dst), protect_source(dst_region, src))
    copy_encoded!(scheme, region(dst_region, Base.OneTo(length(input))), input)
    return dst
end

"""
    copyto!(dst::BioSequence, doff, src, soff, n)

Copy `n` symbols from `src` at `soff` into `dst` at `doff`. For strings,
`soff` is a string index and `n` counts characters.
"""
function Base.copyto!(dst::BioSequence, doff::Integer, src::RecodingSource, soff::Integer, n::Integer)
    n < 0 && throw(ArgumentError("negative copy length"))
    target = checked_region(dst, doff, n)
    A = Alphabet(dst)
    scheme, input = prepare_region(A, src, soff, n)
    bad = try_copy_encoded!(scheme, target, protect_source(target, input))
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
        return AsciiEncode(), view(bytes, Int(start):Int(start)+(Int(n)-1))
    end
    return prepare_source(A, checked_region(src, start, n))
end
