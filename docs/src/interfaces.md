```@meta
CurrentModule = BioSequences
DocTestSetup = quote
    using BioSequences
end
```

# Custom BioSequence types

If you're developing your own bioinformatics package or method, you may find
that the reference implementations of concrete `LongSequence` types provided in
this package are not optimal for your purposes.

This page describes the interfaces for BioSequences' core types, for developers
and other packages implementing their own sequence types or extending
BioSequences functionality.

## Implementing custom Alphabets

Recall the required methods that define the [`Alphabet`](@ref) interface.

To create an example custom alphabet, we need to create a singleton type that
implements a few methods in order to conform to the interface as described in the
[`Alphabet`](@ref) documentation.

Let's do that for a restricted amino acid alphabet.

```jldoctest
julia> struct ReducedAAAlphabet <: Alphabet end

julia> Base.eltype(::Type{ReducedAAAlphabet}) = AminoAcid

julia> BioSequences.BitsPerSymbol(::ReducedAAAlphabet) = BioSequences.BitsPerSymbol{4}()

julia> function BioSequences.symbols(::ReducedAAAlphabet)
           (AA_L, AA_C, AA_A, AA_G, AA_S, AA_T, AA_P, AA_F,
            AA_W, AA_E, AA_D, AA_N, AA_Q, AA_K, AA_H, AA_M)
       end

julia> const (ENC_LUT, DEC_LUT) = let
           enc_lut = fill(0xff, length(alphabet(AminoAcid)))
           dec_lut = fill(AA_A, length(symbols(ReducedAAAlphabet())))
           for (i, aa) in enumerate(symbols(ReducedAAAlphabet()))
               enc_lut[reinterpret(UInt8, aa) + 0x01] = i - 1
               dec_lut[i] = aa
           end
           (Tuple(enc_lut), Tuple(dec_lut))
       end
((0x02, 0xff, 0x0b, 0x0a, 0x01, 0x0c, 0x09, 0x03, 0x0e, 0xff, 0x00, 0x0d, 0x0f, 0x07, 0x06, 0x04, 0x05, 0x08, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff), (AA_L, AA_C, AA_A, AA_G, AA_S, AA_T, AA_P, AA_F, AA_W, AA_E, AA_D, AA_N, AA_Q, AA_K, AA_H, AA_M))

julia> function BioSequences.tryencode(::ReducedAAAlphabet, aa::AminoAcid)
           i = reinterpret(UInt8, aa) + 0x01
           (i > length(ENC_LUT) || ENC_LUT[i] === 0xff) && return nothing
           return ENC_LUT[i] % UInt
       end

julia> function BioSequences.decode(::ReducedAAAlphabet, x::UInt)
           x ≥ length(DEC_LUT) && throw(DomainError(aa))
           @inbounds DEC_LUT[x + UInt(1)]
       end

julia> String(LongSequence{ReducedAAAlphabet}([AA_L, AA_C, AA_A]))
"LCA"
```

To opt into fast ASCII input and output, define `BioSequences.codetype(A)`
to return `BioSequences.AsciiAlphabet()`, implement `BioSymbols.stringbyte` for
your symbol type and implement `BioSequences.tryencode_ascii(A, byte::UInt8)`.
For all 256 bytes, return the ordinary `UInt` code for accepted ASCII
characters and `nothing` for invalid or non-ASCII bytes.

## Implementing custom BioSequences

The alphabet defines each scalar code. For every valid symbol,
`extract_encoded_element(s, i) == encode(Alphabet(s), s[i])`. Use `UInt` for
these codes, independently of storage word size, packing order or alignment.

The docstring of [`BioSequence`](@ref) lists the full interface, including the methods
needed by mutable sequences, resizable sequences and views.

To create an example custom sequence type, we need to create a singleton type that
implements a few methods in order to conform to the interface as described in the
[`BioSequence`](@ref) documentation.

Let's do that for a custom sequence type that is optimised to represent a small
sequence: a codon.

```jldoctest
julia> struct Codon <: BioSequence{RNAAlphabet{2}}
           x::UInt8
       end

julia> function Codon(iterable)
           length(iterable) == 3 || error("Must have length 3")
           x = zero(UInt)
           for (i, nt) in enumerate(iterable)
               x |= BioSequences.encode(Alphabet(Codon), convert(RNA, nt)) << (6-2i)
           end
           Codon(x % UInt8)
       end
Codon

julia> Base.length(::Codon) = 3

julia> BioSequences.encoded_data_eltype(::Type{Codon}) = UInt

julia> function BioSequences.extract_encoded_element(x::Codon, i::Int)
           ((x.x >>> (6-2i)) & 3) % UInt
       end

julia> Base.copy(seq::Codon) = seq # immutable

julia> String(Codon([RNA_C, RNA_U, RNA_A]))
"CUA"
```

Functions such as `reverse` return a sequence of the same type as their input.
Their default methods create a new mutable sequence and write to it, so they throw for
immutable types like `Codon`. Implement the functions you need directly:

```julia
Base.reverse(x::Codon) = Codon((x[3], x[2], x[1]))
```

Mutable types which implement `T(undef, n)` get these functions, and indexing with
ranges, without further work. Types that do not own their data, such as views, must
implement [`BioSequences.owning_type`](@ref) to choose the type of the result.

`similar` may return a different type, as long as it is mutable. It is not used by
the default methods, so implementing it does not change what they return.

## Equality, ordering and hashing

Custom `BioSequence` types opt in to comparison by defining `Base.:(==)` and
`Base.isless` for the types they support. By default, equality throws an
`ArgumentError` and ordering throws a `MethodError`. Julia uses `==` for
`isequal` by default.

The default `hash(seq, seed::UInt)` hashes each symbol in turn. If you define
equality across sequence types, ensure that equal sequences produce the same
hash for every seed. For example, a custom type that compares equal to a
`LongDNA{4}` can hash a conversion to `LongDNA{4}` with the supplied seed.

`LongSequence`, `LongSubSeq` and `ResizableSeq` compare by content and share
a word-based hash. They support comparisons within the same alphabet and
across all built-in 2-bit and 4-bit DNA and RNA alphabets. Sequences use
lexicographic order, with nucleotides ordered by their 4-bit codes. T and U
compare equal in sequences even though the individual symbols differ.

Avoid mixing incomparable sequences in a `Dict` or `Set`. A lookup may throw
when a hash collision triggers an equality check. Hash values can change
between Julia or package versions, including patch releases of BioSequences.
