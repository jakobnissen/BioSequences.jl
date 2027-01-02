# Recoding turns the elements of a source into codes of a destination alphabet.
# All construction and copying from sequences, vectors and strings uses it:
# 1. EncodedSource picks a RecodingScheme from the destination alphabet and source
#    type, and unwraps the source to what the scheme reads.
# 2. try_copy_encoded! writes the codes. Packed sequences have fast methods in
#    longsequences/copying.jl. All others use the scalar loop in this file.
# 3. The caller throws an EncodeError if an element could not be encoded.
#
# Schemes describe individual codes. Only storage-specific kernels can assume
# that two sequences with compatible codes also have compatible packing.
abstract type RecodingScheme end

# The alphabets assign the same codes, so each code transfers unchanged.
struct Copyable <: RecodingScheme end

# Expand a two-bit nucleotide code to a four-bit mask with that bit set.
struct TwoToFour <: RecodingScheme end

# A four-bit mask must have exactly one set bit. Its position is the
# two-bit nucleotide code. Gaps and ambiguous bases cannot be represented.
struct FourToTwo <: RecodingScheme end

# Encode UTF-8 code units directly. The destination accepts only ASCII,
# so each successfully encoded byte corresponds to one symbol.
struct AsciiEncode <: RecodingScheme end

# Convert each source element to the destination symbol type, then encode it.
struct GenericRecoding <: RecodingScheme end

# Whether codeunits of this string type are UTF-8 bytes. If so, strings can be
# read as bytes, which skips the slow decoding to Char. Defaults to false since
# the code units of an arbitrary AbstractString may have any encoding.
has_utf8_codeunits(::Type) = false
has_utf8_codeunits(::Type{String}) = true
has_utf8_codeunits(::Type{<:StringView}) = true
has_utf8_codeunits(::Type{SubString{S}}) where {S} = has_utf8_codeunits(S)

# The scheme between two alphabets, regardless of the sequence types. It also
# decides which alphabets a LongSubSeq can reinterpret its parent as.
function recoding_scheme(dst::Alphabet, src::Alphabet)
    dst === src && return Copyable()
    if dst isa StandardNucleotideAlphabet && src isa StandardNucleotideAlphabet
        bits_per_symbol(dst) == bits_per_symbol(src) && return Copyable()
        return dst isa TwoBitNucleotideAlphabet ? FourToTwo() : TwoToFour()
    end
    return GenericRecoding()
end

# The entry point for choosing how to read a source. This depends only on types,
# so the compiler can resolve it and remove the untaken branches.
function RecodingScheme(dst::Alphabet, ::Type{S}) where {S}
    if S <: BioSequence
        return recoding_scheme(dst, Alphabet(S))
    elseif S <: AbstractString && has_utf8_codeunits(S) && codetype(dst) isa AsciiAlphabet
        return AsciiEncode()
    end
    return GenericRecoding()
end

"""
    EncodedSource(A::Alphabet, src)
    EncodedSource(A::Alphabet, src, start::Integer, n::Integer)

Private reader of the elements of `src` as codes of the destination alphabet `A`.
The second method reads only the `n` elements beginning at index `start`, and checks bounds.
For strings, `start` is a string index.

* `length(x)` is the number of codes, if all elements can be encoded.
* `trycode(x, i)` is the code of the element at index `i`, or `nothing` if it cannot be
  encoded. It is not bounds checked. The indices are those of `x.data`, so begin at
  `firstindex(x)`, and advance with `nextind(x, i)`. Only the indices of strings read with
  `GenericRecoding` are not consecutive.
* `source_index(x, i)` is the index in `src` of the same element.

The `RecodingScheme` `R` and the type `S` of the unwrapped source are type parameters, so
kernels can dispatch on them to read many elements at once from `x.data`. They must agree
with `trycode`.

The source is not copied. If `src` is a `ResizableSeq`, resizing it later does not change
which symbols are read. Use `pin_source` to get the same for other sequences.
"""
struct EncodedSource{R <: RecodingScheme, A <: Alphabet, S}
    data::S
    # Add this to an index of data to get the index in the source the user passed
    index_offset::Int

    global function new_encodedsource(::R, ::A, data::S, index_offset::Int) where {R <: RecodingScheme, A <: Alphabet, S}
        return new{R, A, S}(data, index_offset)
    end
end

EncodedSource(A::Alphabet, src) = encoded_source(A, src, 0)

function EncodedSource(A::Alphabet, src, start::Integer, n::Integer)
    if RecodingScheme(A, typeof(src)) isa AsciiEncode
        bytes = codeunits(src)
        iszero(n) && return new_encodedsource(AsciiEncode(), A, view(bytes, 1:0), 0)
        check_string_start(src, start, n)
        # Every successfully encoded byte is one complete character.
        stop = Int(start) + (Int(n) - 1)
        return new_encodedsource(AsciiEncode(), A, view(bytes, Int(start):stop), Int(start) - 1)
    end
    data = checked_region(src, start, n)
    return encoded_source(A, data, iszero(n) ? 0 : Int(start) - 1)
end

function encoded_source(A::Alphabet, src, index_offset::Int)
    src isa AbstractVector{UInt8} && throw(ArgumentError("wrap bytes in StringView(bytes)"))
    scheme = RecodingScheme(A, typeof(src))
    data = scheme isa AsciiEncode ? codeunits(src) : normalize_resizable_seq(src)
    return new_encodedsource(scheme, A, data, index_offset)
end

# Replace the data with an object of the same content and indices.
function with_data(x::EncodedSource{R, A}, data) where {R, A}
    return new_encodedsource(R(), A(), data, x.index_offset)
end

Alphabet(::EncodedSource{R, A}) where {R, A} = A()
Base.length(x::EncodedSource) = length(x.data)
Base.firstindex(x::EncodedSource) = firstindex(x.data)
Base.nextind(x::EncodedSource, i::Int) = nextind(x.data, i)
source_index(x::EncodedSource, i::Int) = i + x.index_offset

# Encode anything convertible to a symbol of A. This is the slow path that works
# for all sources, including iterators that EncodedSource cannot index.
@inline tryrecode_symbol(A, x) = tryencode(A, convert(eltype(typeof(A)), x))

# Converting an invalid Char to a symbol throws, so avoid it when possible.
@inline function tryrecode_symbol(A, x::Char)
    if codetype(A) isa AsciiAlphabet
        return isascii(x) ? tryencode_ascii(A, UInt8(x)) : nothing
    end
    return tryencode(A, convert(eltype(typeof(A)), x))
end

# Throwing version of tryrecode_symbol, like encode is to tryencode.
@inline function recode_symbol(A, x)
    code = tryrecode_symbol(A, x)
    return isnothing(code) ? throw(EncodeError(A, x)) : code
end

# These methods define each scheme. Any kernel can fall back to them.
@inline trycode(x::EncodedSource{GenericRecoding}, i) = tryrecode_symbol(Alphabet(x), @inbounds x.data[i])
@inline trycode(x::EncodedSource{Copyable}, i) = extract_encoded_element(x.data, i)
@inline trycode(x::EncodedSource{TwoToFour}, i) = one(UInt) << extract_encoded_element(x.data, i)
@inline trycode(x::EncodedSource{AsciiEncode}, i) = tryencode_ascii(Alphabet(x), @inbounds x.data[i])

@inline function trycode(x::EncodedSource{FourToTwo}, i)
    code = extract_encoded_element(x.data, i)
    return isone(count_ones(code)) ? UInt(trailing_zeros(code)) : nothing
end

# Kernels return the index in src of the first element that cannot be encoded,
# or nothing on success. The caller throws. Conversion to the symbol type can
# still throw directly, for elements other than symbols and, in ASCII alphabets, Chars.
# Both regions are bounded and equally long. Kernels must handle overlap between
# them, as if src was read before the first write.
function try_copy_encoded!(dst::BioSequence{A}, src::EncodedSource{<:Any, A})::Union{Nothing, Int} where {A}
    src = unalias(dst, src)
    i = firstindex(src)
    for j in eachindex(dst)
        code = trycode(src, i)
        isnothing(code) && return i
        encoded_setindex!(dst, code, j)
        i = nextind(src, i)
    end
    return nothing
end

# Report the failure of a kernel at index i of src.
@noinline function throw_encode_error(src::EncodedSource, i::Int)
    throw(EncodeError(Alphabet(src), src.data[i], source_index(src, i)))
end

# Throwing version of try_copy_encoded!, like encode is to tryencode.
function copy_encoded!(dst::BioSequence, src::EncodedSource)
    bad = try_copy_encoded!(dst, src)
    isnothing(bad) || throw_encode_error(src, bad)
    return nothing
end
