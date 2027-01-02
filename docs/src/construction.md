```@meta
CurrentModule = BioSequences
DocTestSetup = quote
    using BioSequences
end
```

# Construction & conversion

Here we will showcase the various ways you can construct the sequence types in
BioSequences.

## Reading byte buffers

Julia 1.14 exports `StringView` from Base. Use `LongDNA{4}(StringView(bytes))`
or `copyto!(dst, StringView(bytes))` to read UTF-8 bytes without copying the
input buffer.
Character vectors and biological symbol vectors remain supported.

For `copyto!(dst, doff, s, soff, n)`, supply a valid string index for `soff`
and a character count for `n`. For example, `copyto!(dst, 1, "πAC", 3, 2)`
copies `AC`. Encoding errors report the index in the supplied source.
For character vectors and generic iterables, conversion to the symbol type
can fail before encoding. For example, `LongDNA{2}(['!'])` raises
`InexactError` when converting `'!'` to DNA. `'N'` is a valid
DNA symbol, so `LongDNA{2}(['N'])` reaches the encoder and raises `EncodeError`.
The ASCII string path encodes bytes directly and reports invalid bytes with
`EncodeError`. Either failure can leave the destination partially written.

## Constructing sequences

### From strings

Sequences can be constructed from strings using their constructors:

```jldoctest
julia> LongDNA{4}("TTANC")
5nt DNA Sequence:
TTANC

julia> LongSequence{DNAAlphabet{2}}("TTAGC")
5nt DNA Sequence:
TTAGC

julia> LongRNA{4}("UUANC")
5nt RNA Sequence:
UUANC

julia> LongSequence{RNAAlphabet{2}}("UUAGC")
5nt RNA Sequence:
UUAGC

```

Type aliases can also be used for brevity.

```jldoctest
julia> LongDNA{4}("TTANC")
5nt DNA Sequence:
TTANC

julia> LongDNA{2}("TTAGC")
5nt DNA Sequence:
TTAGC

julia> LongRNA{4}("UUANC")
5nt RNA Sequence:
UUANC

julia> LongRNA{2}("UUAGC")
5nt RNA Sequence:
UUAGC
```

### Constructing sequences from arrays of BioSymbols

Sequences can be constructed using vectors or arrays of a `BioSymbol` type:

```jldoctest
julia> LongDNA{4}([DNA_T, DNA_T, DNA_A, DNA_N, DNA_C])
5nt DNA Sequence:
TTANC

julia> LongSequence{DNAAlphabet{2}}([DNA_T, DNA_T, DNA_A, DNA_G, DNA_C])
5nt DNA Sequence:
TTAGC

```

### From iterators

`LongSequence` and `ResizableSeq` can consume a generator or other iterator
with a known length in one pass. For example, `LongDNA{4}(c for c in "ACGT")`
constructs the same sequence as `LongDNA{4}("ACGT")`.

If the iterator yields fewer or more elements than its reported length,
construction throws `DimensionMismatch`. To detect excess input, the
constructor reads one extra element without encoding it.

### Constructing sequences from other sequences

You can create sequences by concatenating other sequences together:

```jldoctest
julia> LongDNA{2}("ACGT") * LongDNA{2}("TGCA")
8nt DNA Sequence:
ACGTTGCA

julia> repeat(LongDNA{4}("TA"), 10)
20nt DNA Sequence:
TATATATATATATATATATA

julia> LongDNA{4}("TA") ^ 10
20nt DNA Sequence:
TATATATATATATATATATA

```

The result has the type of the first sequence, but uses 4 bits per symbol if any of the
sequences do:

```@docs
*(::BioSequences.BioSequence, ::BioSequences.BioSequence...)
```

DNA and RNA sequences cannot be concatenated with each other, since it is unclear which of
the two the result should be. Use [`as_dna`](@ref) or [`as_rna`](@ref) to choose.

Sequence views (`LongSubSeq`s) are special in that they do not own their own data,
and must be constructed from a `LongSequence`, a `ResizableSeq` or another `LongSubSeq`:

```jldoctest
julia> seq = LongDNA{4}("TACGGACATTA")
11nt DNA Sequence:
TACGGACATTA

julia> seqview = LongSubSeq(seq, 3:7)
5nt DNA Sequence:
CGGAC

julia> seqview2 = @view seq[1:3]
3nt DNA Sequence:
TAC

julia> typeof(seqview) == typeof(seqview2) && typeof(seqview) <: LongSubSeq
true

```


### From encoded data

If the symbols are already encoded, a sequence can be created directly from the
encoded words without copying them:

```@docs
BioSequences.from_raw_words
```

Use `to_raw_words` to get the encoded words of an existing `LongSequence`:

```@docs
BioSequences.to_raw_words
BioSequences.bits_per_symbol
```

## Conversion of sequence types

Call a `LongSequence` or `ResizableSeq` constructor to create an independent sequence.
The destination alphabet must be able to encode every symbol in the source.
BioSequences does not define implicit conversions between sequence types.

```jldoctest
julia> dna = dna"TTACGTAGACCG"
12nt DNA Sequence:
TTACGTAGACCG

julia> dna2 = LongDNA{2}(dna)
12nt DNA Sequence:
TTACGTAGACCG
```

DNA/RNA are special in that they can be converted to each other, despite containing distinct symbols.
When doing so, `DNA_T` is converted to `RNA_U` and vice versa.
```jldoctest
julia> LongRNA{2}(dna"TAGCTAGG")
8nt RNA Sequence:
UAGCUAGG
```

### Converting between DNA and RNA without copying

`as_dna` and `as_rna` convert between DNA and RNA in constant time. The result shares the
storage of the original sequence, so changes to one affect the other:

```@docs
as_dna
as_rna
```

## String literals

BioSequences provides several string literal macros for creating sequences.

!!! note
    When you use literals you may mix the case of characters.

### Long sequence literals

```jldoctest
julia> dna"TACGTANNATC"
11nt DNA Sequence:
TACGTANNATC

julia> rna"AUUUGNCCANU"
11nt RNA Sequence:
AUUUGNCCANU

julia> aa"ARNDCQEGHILKMFPSTWYVX"
21aa Amino Acid Sequence:
ARNDCQEGHILKMFPSTWYVX
```

Sequence literals create fixed-length sequences. By default, each occurrence
is allocated once and reused across calls. Use the `d` flag when you need
fresh storage for mutation.

```jldoctest
julia> f() = dna"CTT"d;

julia> s = f(); s[1] = DNA_A; String(f())
"CTT"
```

To grow a sequence, construct a `ResizableSeq` from the literal. This copies
the symbols, so the literal can safely be reused.

```jldoctest
julia> s = ResizableSeq(dna"CTT");

julia> push!(s, DNA_A)
4nt DNA Sequence:
CTTA
```

```@docs
@dna_str
@rna_str
@aa_str
```

## Loose parsing
As of version 3.2.0, BioSequences.jl provides the [`bioseq`](@ref) function, which can be used to build a `LongSequence`
from a string without knowing the correct `Alphabet`.

```jldoctest
julia> bioseq("ATGTGCTGA")
9nt DNA Sequence:
ATGTGCTGA
```

The function will prioritise 2-bit alphabets over 4-bit alphabets, and prefer
smaller alphabets (like `DNAAlphabet{4}`) over larger (like
`AminoAcidAlphabet`).
If the input cannot be encoded by any of the built-in alphabets, an error is thrown:

```jldoctest
julia> bioseq("0!(CC!;#&&%")
ERROR: cannot encode '0' in AminoAcidAlphabet
[...]
```

Note that this function is only intended to be used for interactive, ephemeral
work. The function is necessarily type unstable, and the precise returned
alphabet for a given input is a heuristic that is subject to change.

```@docs
bioseq
guess_alphabet
```

## Comparison to other sequence types
Following Base standards, BioSequences do not compare equal to other containers even if they have the same elements.
To compare a BioSequence with a vector of DNA, for example, compare the elements themselves:
```jldoctest
julia> seq = dna"GAGCTGA"; vec = collect(seq);

julia> seq == vec, isequal(seq, vec)
(false, false)

julia> length(seq) == length(vec) && all(i == j for (i, j) in zip(seq, vec))
true
```
