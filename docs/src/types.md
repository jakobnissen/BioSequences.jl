```@meta
CurrentModule = BioSequences
DocTestSetup = quote
    using BioSequences
end
```

# Abstract Types

BioSequences exports an abstract `BioSequence` type and several concrete sequence
types that inherit from it.

## The abstract BioSequence

BioSequences provides an abstract type called a `BioSequence{A<:Alphabet}`.
This abstract type, and the methods and traits it supports, allow for
many algorithms in BioSequences to be written as generically as possible,
thus reducing the amount of code to read and understand, whilst maintaining high
performance when such code is compiled for a concrete BioSequence subtype.
Additionally, it allows new types to be implemented that are fully compatible
with the rest of BioSequences, provided that key methods or traits are defined.

```@docs
BioSequence
```

An alias for `BioSequence` is also provided for your convenience:

```@docs
AASeq
```

The docstring of `BioSequence` lists the full interface. Let's have a closer look at
some of the methods that a subtype must implement. Check out the Julia Base library docs for `length`, `copy`, and `resize!`.

```@docs
BioSequences.owning_type
BioSequences.isresizable
extract_encoded_element
encoded_setindex!
```

A correctly defined subtype of `BioSequence` that satisfies the interface should
have the vast majority of methods described in the rest of this manual work out
of the box for that type. But they can always be overloaded if needed. Indeed,
the `LongSequence` type overloads some of the generic `BioSequence` methods, for
example transformation and counting operations where efficiency gains can be
made due to the specific internal representation of the type.


## The abstract Alphabet

Alphabets control how biological symbols are encoded and decoded.
They also confer many of the automatic traits and methods that any subtype
of `T<:BioSequence{A<:Alphabet}` will get.

```@docs
BioSequences.Alphabet
NucleicAcidAlphabet
BioSequences.tryencode
BioSequences.encode
BioSequences.decode
BioSequences.BitsPerSymbol
BioSequences.iscomplete
BioSequences.EncodeError
BioSequences.AlphabetCode
BioSequences.AsciiAlphabet
BioSequences.UnicodeAlphabet
BioSequences.codetype
BioSequences.tryencode_ascii
```

# Concrete types

## Implemented alphabets

```@docs
DNAAlphabet
RNAAlphabet
AminoAcidAlphabet
BioSequences.TwoBitNucleotideAlphabet
BioSequences.FourBitNucleotideAlphabet
BioSequences.StandardNucleotideAlphabet
```

## Owning sequences

Use `LongSequence` when the length is known. Use `ResizableSeq` when building
a sequence incrementally or removing symbols in place. Both types own their
storage and allow symbol assignment.

```@docs
LongSequence
ResizableSeq
```

## Sequence views

```@docs
LongSubSeq
```

Slicing and `copy` preserve the type of either owning sequence. For a view
they produce an independent `LongSequence`. Use `view`, `@view` or `@views`
to share storage, including when taking a view of another view.

### Aliasing arguments

!!! warning
    Unless otherwise stated, the result of a mutating function is unspecified if
    its source arguments alias the destination. If they might, `copy` the source first.

An exception is `copyto!` between any of `LongSequence`, `LongSubSeq` and
`ResizableSeq`. These types guarantee correct behaviour even when the source and
destination alias. This can be used to move symbols within a sequence:

```jldoctest
julia> seq = dna"ACGTTG";

julia> copyto!(seq, 2, seq, 1, 4)
6nt DNA Sequence:
AACGTG
```
