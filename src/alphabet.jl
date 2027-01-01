###
### Alphabet
###
###
### Alphabets of biological symbols.
###
### This file is a part of BioJulia.
### License is MIT: https://github.com/BioJulia/BioSequences.jl/blob/master/LICENSE.md

"""
    Alphabet

`Alphabet` is the most important type trait for `BioSequence`. An `Alphabet`
represents a set of biological symbols encoded by a sequence, e.g. A, C, G,
and T for a DNA alphabet that requires only 2 bits to represent each symbol.

# Extended help
* Subtypes of `Alphabet` are singleton structs that may or may not be parameterized.
* Alphabets span a *finite* set of biological symbols.
* The alphabet controls the encoding from some internal "encoded data" to a `BioSymbol`
  of the alphabet's element type, as well as the decoding, the inverse process.
* The alphabet determines the scalar code. For valid symbols,
  `extract_encoded_element(s, i) == encode(Alphabet(s), s[i])`.
* An `Alphabet`'s `tryencode` method must not produce invalid data. Different symbols must
  have different codes, and all codes must be below `2^N`, where `N` is the number of
  bits per symbol.

### Required methods
Every subtype `A` of `Alphabet` must implement:
* `Base.eltype(::Type{A})::Type{S}` for some eltype `S`, which must be a `BioSymbol`.
* `symbols(::A)::Tuple{Vararg{S}}`. This gives tuples of all symbols in the set of `A`,
  which must not be empty.
* `tryencode(::A, ::S)::Union{Nothing, UInt}` encodes a symbol to its code,
  or returns `nothing` if the symbol is not in the alphabet.
* `decode(::A, ::UInt)::S` decodes a code to a symbol `S`. Uninitialized sequences can
  contain any code below `2^N`. For codes that do not belong to a symbol, `decode` may
  throw or return any value of type `S`, but the behaviour must not be undefined.
* Except for `eltype`, which must follow `Base` conventions, all functions operating
  on `Alphabet` should operate on instances of the alphabet, not the type.

If you want interoperation with existing subtypes of `BioSequence`, you must also implement:
* `BitsPerSymbol(::A)::BitsPerSymbol{N}`, where `N` must be zero
  or a power of two in [1, 2, 4, 8, 16, 32] (or 64 on 64-bit systems).

### Optional methods
* `BitsPerSymbol` for compatibility with existing `BioSequence`s
* `codetype(::A)`, returning `AsciiAlphabet()`, for faster reading and writing of strings.
  See [`BioSequences.AsciiAlphabet`](@ref).
"""
abstract type Alphabet end

"""
    bits_per_symbol(A::Alphabet) -> Int

The number of bits used to store each encoded symbol of the alphabet `A`.
Alphabets define this by implementing [`BitsPerSymbol`](@ref), not this function.

# Examples
```jldoctest
julia> BioSequences.bits_per_symbol(DNAAlphabet{2}())
2

julia> BioSequences.bits_per_symbol(AminoAcidAlphabet())
8
```
"""
bits_per_symbol(A::Alphabet) = bits_per_symbol(BitsPerSymbol(A))
Base.length(A::Alphabet) = length(symbols(A))

"""
    BitsPerSymbol{N}
A trait object specifying the number of bits it takes to encode a biosymbol in an `Alphabet`.
An alphabet `A` should implement `BitsPerSymbol(::A)`.
For compatibility with existing BioSequences, the number of bits should be a power of two
between 1 and 32, inclusive.
See also: [`Alphabet`](@ref)
"""
struct BitsPerSymbol{N} end
bits_per_symbol(::BitsPerSymbol{N}) where {N} = N

"""
    iscomplete(A::Alphabet) -> Bool

Return whether every code of [`bits_per_symbol(A)`](@ref bits_per_symbol) bits represents
a symbol in the alphabet `A`. If so, arbitrary bits can be decoded to valid symbols.

# Examples
```jldoctest
julia> BioSequences.iscomplete(DNAAlphabet{2}())
true

julia> BioSequences.iscomplete(AminoAcidAlphabet())
false
```
"""
iscomplete(A::Alphabet) = length(symbols(A)) == 1 << bits_per_symbol(A)

## Encoders & Decoders

"""
    encode(::Alphabet, s::BioSymbol)

Encode the `BioSymbol` `s` to an internal representation using an [`Alphabet`](@ref).
This encoding is checked to enforce valid data elements.
If `s` cannot be encoded to the given alphabet, throw an `EncodeError`.
Alphabets must implement [`tryencode`](@ref) instead of this function.
"""
@inline function encode(A::Alphabet, s::BioSymbol)
    y = @inline tryencode(A, s)
    return y === nothing ? throw(EncodeError(A, s)) : y
end

# Values of other types are never in the alphabet. For its own symbols, do not
# let a missing method look like an encoding failure.
function tryencode(A::Alphabet, s::Any)
    s isa eltype(typeof(A)) && throw(MethodError(tryencode, (A, s)))
    return nothing
end

"""
    tryencode(::Alphabet, x::S)
Try to encode a `BioSymbol` `x` to the internal representation of [`Alphabet`](@ref),
returning `nothing` if not successful. Every alphabet must implement this method
for its element type.

See also: [`encode`](@ref), [`decode`](@ref)
"""
function tryencode end

"""
    EncodeError

Exception thrown when a `BioSymbol` cannot be encoded to a given [`Alphabet`](@ref).

# Examples
```
julia> try
           BioSequences.encode(DNAAlphabet{2}(), DNA_N)
       catch err
           println(err isa BioSequences.EncodeError)
       end
true
```
"""
struct EncodeError{A <: Alphabet, T} <: Exception
    val::T
    index::Union{Nothing, Int}

    global function new_encodeerror(::A, val::T, index) where {A <: Alphabet, T}
        return new{A, T}(val, index)
    end
end

EncodeError(a::Alphabet, val, index = nothing) = new_encodeerror(a, val, index)

function Base.showerror(io::IO, err::EncodeError{A}) where {A}
    val = err.val
    char_repr = if val isa Integer && val < 0x80
        repr(val) * " (Char '" * Char(val) * "')"
    elseif val isa Union{AbstractString, AbstractChar}
        repr(val)
    elseif val isa BioSymbol && !isvalid(val)
        # Invalid symbols cannot be printed, only shown
        repr(val)
    else
        string(val)
    end
    print(io, "cannot encode " * char_repr * " in ", A)
    return isnothing(err.index) || print(io, " at index ", err.index)
end

"""
    decode(::Alphabet, x::UInt)

Decode the code `x` to a `BioSymbol` using an `Alphabet`. If `x` is not the code of
a symbol in the alphabet, this may throw or return an arbitrary symbol.
"""
function decode end

function Base.iterate(a::Alphabet, state = 1)
    state > length(a) && return nothing
    @inbounds sym = symbols(a)[state]
    return sym, state + 1
end

## Nucleic acid alphabets

"""
    NucleicAcidAlphabet{N}

Abstract type of alphabets of nucleic acids. Functions that only make sense for
nucleotides, such as [`complement`](@ref) and [`canonical`](@ref), require it.

Subtypes must have an `eltype` that is a subtype of `NucleicAcid`, and must contain the
complement of each of their symbols. Otherwise, e.g. `complement` may throw an `EncodeError`.

The meaning of `N` is up to the concrete subtype. Generic code must not use it to conclude
anything about the number of bits per symbol, the encoding, or whether the alphabet has
gaps or ambiguous symbols. Instead:

* To get the number of bits per symbol, use [`BioSequences.bits_per_symbol`](@ref).
* If you need a known encoding, or a known set of symbols, dispatch on
  [`BioSequences.TwoBitNucleotideAlphabet`](@ref),
  [`BioSequences.FourBitNucleotideAlphabet`](@ref) or
  [`BioSequences.StandardNucleotideAlphabet`](@ref).
"""
abstract type NucleicAcidAlphabet{N} <: Alphabet end

"""
DNA nucleotide alphabet.

`DNAAlphabet` has a parameter `N` which is a number that determines the
`BitsPerSymbol` trait. Currently supported values of `N` are 2 and 4.
"""
struct DNAAlphabet{N} <: NucleicAcidAlphabet{N} end
Base.eltype(::Type{<:DNAAlphabet}) = DNA

"""
RNA nucleotide alphabet.

`RNAAlphabet` has a parameter `N` which is a number that determines the
`BitsPerSymbol` trait. Currently supported values of `N` are 2 and 4.
"""
struct RNAAlphabet{N} <: NucleicAcidAlphabet{N} end
Base.eltype(::Type{<:RNAAlphabet}) = RNA

"""
    TwoBitNucleotideAlphabet

Union of `DNAAlphabet{2}` and `RNAAlphabet{2}`. They contain only the symbols A, C, G and T
or U, which are encoded as 0, 1, 2 and 3, respectively.

Unlike [`NucleicAcidAlphabet{2}`](@ref NucleicAcidAlphabet), this does not include custom
alphabets, which may have other symbols or another encoding.
"""
const TwoBitNucleotideAlphabet = Union{DNAAlphabet{2}, RNAAlphabet{2}}

"""
    FourBitNucleotideAlphabet

Union of `DNAAlphabet{4}` and `RNAAlphabet{4}`. They contain all nucleotides, including
gaps and ambiguous symbols. Each symbol is encoded as a mask of the unambiguous nucleotides
it is compatible with, where A, C, G and T or U are the bits 1, 2, 4 and 8, respectively.

Unlike [`NucleicAcidAlphabet{4}`](@ref NucleicAcidAlphabet), this does not include custom
alphabets, which may have other symbols or another encoding.
"""
const FourBitNucleotideAlphabet = Union{DNAAlphabet{4}, RNAAlphabet{4}}

"""
    StandardNucleotideAlphabet

Union of [`BioSequences.TwoBitNucleotideAlphabet`](@ref) and
[`BioSequences.FourBitNucleotideAlphabet`](@ref).
"""
const StandardNucleotideAlphabet = Union{TwoBitNucleotideAlphabet, FourBitNucleotideAlphabet}

symbols(::DNAAlphabet{2}) = (DNA_A, DNA_C, DNA_G, DNA_T)
symbols(::RNAAlphabet{2}) = (RNA_A, RNA_C, RNA_G, RNA_U)

function symbols(::DNAAlphabet{4})
    return (
        DNA_Gap, DNA_A, DNA_C, DNA_M, DNA_G, DNA_R, DNA_S, DNA_V,
        DNA_T, DNA_W, DNA_Y, DNA_H, DNA_K, DNA_D, DNA_B, DNA_N,
    )
end

function symbols(::RNAAlphabet{4})
    return (
        RNA_Gap, RNA_A, RNA_C, RNA_M, RNA_G, RNA_R, RNA_S, RNA_V,
        RNA_U, RNA_W, RNA_Y, RNA_H, RNA_K, RNA_D, RNA_B, RNA_N,
    )
end

BitsPerSymbol(::TwoBitNucleotideAlphabet) = BitsPerSymbol{2}()
BitsPerSymbol(::FourBitNucleotideAlphabet) = BitsPerSymbol{4}()


## Encoding and decoding DNA and RNA alphabet symbols
for A in (DNAAlphabet, RNAAlphabet)
    T = eltype(A)
    @eval begin

        # 2-bit encoding
        function tryencode(::$(A){2}, nt::$(T))
            u = reinterpret(UInt8, nt)
            isone(count_ones(u)) || return nothing
            return trailing_zeros(u) % UInt
        end

        @inline function decode(::$(A){2}, x::UInt)
            return reinterpret($(T), 0x01 << (x & 0x03))
        end

        @inline decode(::$(A){2}, x::Unsigned) = decode($(A){2}(), UInt(x))

        # 4-bit encoding
        function tryencode(::$(A){4}, nt::$(T))
            return convert(UInt, reinterpret(UInt8, nt))
        end

        @inline function decode(::$(A){4}, x::UInt)
            return reinterpret($(T), x % UInt8)
        end

        @inline decode(::$(A){4}, x::Unsigned) = decode($(A){4}(), UInt(x))
    end
end

### Promotion of nucletid acid alphabets

for alph in (DNAAlphabet, RNAAlphabet)
    @eval function Base.promote_rule(::Type{A}, ::Type{B}) where {A <: $alph, B <: $alph}
        # TODO: Resolve this use of bits_per_symbol.
        return $alph{max(bits_per_symbol(A()), bits_per_symbol(B()))}
    end
end

## Amino acid alphabet

"""
Amino acid alphabet.
"""
struct AminoAcidAlphabet <: Alphabet end
BitsPerSymbol(::AminoAcidAlphabet) = BitsPerSymbol{8}()
Base.eltype(::Type{AminoAcidAlphabet}) = AminoAcid

function symbols(::AminoAcidAlphabet)
    return (
        AA_A, AA_R, AA_N, AA_D, AA_C, AA_Q, AA_E, AA_G, AA_H,
        AA_I, AA_L, AA_K, AA_M, AA_F, AA_P, AA_S, AA_T, AA_W,
        AA_Y, AA_V, AA_O, AA_U, AA_B, AA_J, AA_Z, AA_X, AA_Term, AA_Gap,
    )
end

function tryencode(::AminoAcidAlphabet, aa::AminoAcid)
    reinterpret(UInt8, aa) > reinterpret(UInt8, AA_Gap) && return nothing
    return convert(UInt, reinterpret(UInt8, aa))
end

@inline function decode(::AminoAcidAlphabet, x::UInt)
    return reinterpret(AminoAcid, x % UInt8)
end

@inline function decode(::AminoAcidAlphabet, x::Unsigned)
    return decode(AminoAcidAlphabet(), UInt(x))
end

"""
    AlphabetCode

Abstract type of the traits returned by [`BioSequences.codetype`](@ref).
The subtypes are [`BioSequences.AsciiAlphabet`](@ref) and
[`BioSequences.UnicodeAlphabet`](@ref).
"""
abstract type AlphabetCode end

"""
    AsciiAlphabet

Trait for an alphabet that uses ASCII characters as its string representation.
Define `codetype(A) = AsciiAlphabet()` for a user-defined `Alphabet` `A` to gain speed.
Methods needed: `BioSymbols.stringbyte(::eltype(A))` and `tryencode_ascii(A, ::UInt8)`.

See also: [`BioSequences.codetype`](@ref), [`BioSequences.tryencode_ascii`](@ref)
"""
struct AsciiAlphabet <: AlphabetCode end

"""
    UnicodeAlphabet

Trait for an alphabet whose string representation may contain any Unicode character.
This is the default for user-defined alphabets, and needs no further methods.

See also: [`BioSequences.AsciiAlphabet`](@ref)
"""
struct UnicodeAlphabet <: AlphabetCode end

const KNOWN_ALPHABETS = Union{StandardNucleotideAlphabet, AminoAcidAlphabet}

"""
    codetype(::Alphabet)::AlphabetCode

Return the trait that determines how sequences of the alphabet are read from and
written to strings. Defaults to `UnicodeAlphabet()`. Alphabets whose symbols are all
represented by ASCII characters can return `AsciiAlphabet()` to gain speed.

See also: [`BioSequences.AsciiAlphabet`](@ref), [`BioSequences.UnicodeAlphabet`](@ref)
"""
function codetype end

codetype(::KNOWN_ALPHABETS) = AsciiAlphabet()
codetype(::Alphabet) = UnicodeAlphabet()

"""
    tryencode_ascii(::Alphabet, b::UInt8)::Union{Nothing, UInt}

Return the same code as ordinary encoding, or `nothing` for every invalid or non-ASCII byte.
For example, the input byte `UInt8('C')` is encoded to `0x01` and `0x02` for
2- and 4-bit DNA alphabets, respectively.
This method is only needed if the `Alphabet` is an `AsciiAlphabet`.

See also: [`BioSequences.AsciiAlphabet`](@ref)
"""
function tryencode_ascii end

# Batch encoders discard the entire word on failure, so an invalid code
# can be left in place until the word has been checked. The second value is
# nonzero for invalid bytes. ORing raw bits is faster than comparing each byte.
@inline function ascii_code(A, byte)
    code = tryencode_ascii(A, byte)
    return something(code, zero(UInt)), UInt8(isnothing(code))
end

for (anum, atype) in enumerate(
        (
            DNAAlphabet{4}, DNAAlphabet{2}, RNAAlphabet{4},
            RNAAlphabet{2}, AminoAcidAlphabet,
        )
    )
    tablename = Symbol("BYTE_TO_ALPHABET_CHAR" * string(anum))
    @eval begin
        alph = $(atype)()
        syms = symbols(alph)
        const $(tablename) = let
            bytes = fill(0x80, 256)
            for symbol in syms
                bytes[UInt8(Char(symbol)) + 1] = encode(alph, symbol)
                bytes[UInt8(lowercase(Char(symbol))) + 1] = encode(alph, symbol)
            end
            Tuple(bytes)
        end
        @inline function ascii_code(::$(atype), x::UInt8)
            code = @inbounds $(tablename)[x + 1]
            return UInt(code), code & 0x80
        end
        @inline function tryencode_ascii(A::$(atype), x::UInt8)
            code, invalid = ascii_code(A, x)
            return iszero(invalid) ? code : nothing
        end
    end
end

const GUESS_ALPHABET_LUT = let
    v = zeros(UInt8, 64)
    for (offset, A) in [
            (0, DNAAlphabet{2}()),
            (0, RNAAlphabet{2}()),
            (1, DNAAlphabet{4}()),
            (1, RNAAlphabet{4}()),
            (2, DNAAlphabet{4}()),
            (3, AminoAcidAlphabet()),
        ]
        for symbol in A
            for byte in (UInt8(uppercase(Char(symbol))), UInt8(lowercase(Char(symbol))))
                v[div(byte, 2) + 1] |= 0x01 << (4 * isodd(byte) + offset)
            end
        end
    end
    Tuple(v)
end

"""
    guess_alphabet(s::AbstractString) -> Union{Integer, Alphabet}

Pick an `Alphabet` that can encode input `s`. If no `Alphabet` can encode it, return the index of the first
character in the input that is not encodable in any alphabet.
This function only knows about the alphabets listed below. If multiple alphabets are possible,
pick the first from the order below (i.e. `DNAAlphabet{2}()` if possible, otherwise `RNAAlphabet{2}()`, etc.).
1. `DNAAlphabet{2}()`
2. `RNAAlphabet{2}()`
3. `DNAAlphabet{4}()`
4. `RNAAlphabet{4}()`
5. `AminoAcidAlphabet()`

!!! warning
    The functions `bioseq` and `guess_alphabet` are intended for use in interactive
    sessions, and are not suitable for use in packages or non-ephemeral work.
    They are type unstable, and their heuristics **are subject to change** in minor versions.

# Examples
```jldoctest
julia> guess_alphabet("AGGCA")
DNAAlphabet{2}()

julia> guess_alphabet("WKLQSTV")
AminoAcidAlphabet()

julia> guess_alphabet("QAWT+!")
5

julia> guess_alphabet("UAGCSKMU")
RNAAlphabet{4}()
```
"""
function guess_alphabet(s::AbstractString)
    return _guess_alphabet(has_utf8_codeunits(typeof(s)) ? codeunits(s) : s)
end

function _guess_alphabet(v)
    possibilities = 0x0f
    for (index, x) in pairs(v)
        x isa AbstractChar && !isascii(x) && return index
        byte = UInt8(x)
        lut_byte = @inbounds GUESS_ALPHABET_LUT[div(byte & 0x7f, 2) + 0x01]
        lut_value = (lut_byte >>> (4 * isodd(byte))) & 0x0f
        possibilities &= (lut_value * (byte < 0x80))
        iszero(possibilities) && return index
    end
    dna = !iszero(possibilities & 0b0100)
    @assert !iszero(possibilities) # We checked that in the loop above
    return if !iszero(possibilities & 0b0001)
        dna ? DNAAlphabet{2}() : RNAAlphabet{2}()
    elseif !iszero(possibilities & 0b0010)
        dna ? DNAAlphabet{4}() : RNAAlphabet{4}()
    else
        AminoAcidAlphabet()
    end
end
