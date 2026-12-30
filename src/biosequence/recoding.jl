# Recoding turns the elements of a source into codes of a destination alphabet.
# All construction and copying from sequences, vectors and strings uses it:
# 1. prepare_source (copying.jl) picks a RecodingScheme from the destination
#    alphabet and source type, and unwraps the source to what the scheme reads.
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
    if S <: BioSequence && encoded_data_eltype(S) === UInt
        return recoding_scheme(dst, Alphabet(S))
    elseif S <: AbstractString && has_utf8_codeunits(S) && codetype(dst) isa AsciiAlphabet
        return AsciiEncode()
    end
    return GenericRecoding()
end

# Encode anything convertible to a symbol of A. This is the slow path that works
# for all sources, including iterators that tryrecode_at cannot index.
@inline tryrecode_symbol(A, x) = tryencode(A, convert(eltype(typeof(A)), x))

# The definition of each scheme: the destination code of the single element
# src[i], or nothing if it cannot be encoded. Any kernel can fall back to this,
# and the kernels that process whole words must agree with it.
@inline tryrecode_at(::GenericRecoding, A, src, i) = tryrecode_symbol(A, @inbounds src[i])
@inline tryrecode_at(::Copyable, A, src, i) = extract_encoded_element(src, i)
@inline tryrecode_at(::TwoToFour, A, src, i) = one(UInt) << extract_encoded_element(src, i)
@inline tryrecode_at(::AsciiEncode, A, src, i) = tryencode_ascii(A, @inbounds src[i])

@inline function tryrecode_at(::FourToTwo, A, src, i)
    code = extract_encoded_element(src, i)
    return isone(count_ones(code)) ? UInt(trailing_zeros(code)) : nothing
end

# Kernels return the index in src of the first element that cannot be encoded,
# or nothing on success. The caller knows how src relates to the user's input,
# so it translates the index and throws. Conversion to the symbol type can
# still throw directly.
# Both regions are bounded and equally long. Kernels must handle overlap between
# them, as if src was read before the first write.
function try_copy_encoded!(scheme::RecodingScheme, dst::BioSequence, src)::Union{Nothing, Int}
    A = Alphabet(dst)
    src = unalias(dst, src)
    i = firstindex(src)
    for j in eachindex(dst)
        code = tryrecode_at(scheme, A, src, i)
        isnothing(code) && return i
        if encoded_data_eltype(typeof(dst)) === UInt
            encoded_setindex!(dst, code, j)
        else
            # A sequence with its own code representation may specialize
            # symbol assignment instead of accepting interoperable codes.
            dst[j] = scheme isa AsciiEncode ? Char(src[i]) : src[i]
        end
        i = nextind(src, i)
    end
    return nothing
end

# Report the failure of a kernel. The offset translates i to an index in the
# source the user passed, when the kernel only saw a region of it.
@noinline function throw_encode_error(A, src, i, index_offset)
    throw(EncodeError(A, src[i], i + index_offset))
end

# Throwing version of try_copy_encoded!, like encode is to tryencode. Use it when
# indices in input match those in the user's source.
function copy_encoded!(scheme, dst, input)
    bad = try_copy_encoded!(scheme, dst, input)
    isnothing(bad) || throw_encode_error(Alphabet(dst), input, bad, 0)
    return nothing
end
