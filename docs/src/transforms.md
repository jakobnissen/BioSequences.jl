```@meta
CurrentModule = BioSequences
DocTestSetup = quote
    using BioSequences
end
```

# Indexing & modifying sequences

## Indexing

Most `BioSequence` concrete subtypes behave like other vector
or string types. They can be indexed using integers or ranges:

For example, with `LongSequence`s:

```jldoctest
julia> seq = dna"ACGTTTANAGTNNAGTACC"
19nt DNA Sequence:
ACGTTTANAGTNNAGTACC

julia> seq[5]
DNA_T

julia> seq[6:end]
14nt DNA Sequence:
TANAGTNNAGTACC

```

The biological symbol at a given locus in a biological sequence can be set using
`setindex!`:

```jldoctest
julia> seq = dna"ACGTTTANAGTNNAGTACC"
19nt DNA Sequence:
ACGTTTANAGTNNAGTACC

julia> seq[5] = DNA_A
DNA_A

```

!!! note
    Some types can be indexed using integers but not using ranges.

For all three built-in sequence types, indexing a sequence by range creates a copy of the
original sequence, similar to `Array` in Julia's `Base` library. If you find yourself
slowed down by the allocation of these subsequences, consider using a sequence view
instead.

## Modifying sequences

Use `ResizableSeq` for operations that change the length. It supports
efficient growth at either end with `push!`, `pushfirst!`, `append!` and
`prepend!`. Fixed-length sequences and views support symbol assignment
and transformations that preserve length, such as `reverse!`.

```@docs
push!(::BioSequences.BioSequence, ::Any)
pop!(::BioSequences.BioSequence)
pushfirst!(::BioSequences.BioSequence, ::Any)
popfirst!(::BioSequences.BioSequence)
insert!(::BioSequences.BioSequence, ::Integer, ::Any)
deleteat!(::BioSequences.BioSequence, ::Integer)
append!(::BioSequences.BioSequence, ::BioSequences.BioSequence)
prepend!(::BioSequences.ResizableSeq, ::Any)
setindex!(::BioSequences.BioSequence, ::Any, ::AbstractVector{<:Integer})
resize!(::BioSequences.ResizableSeq, ::Integer)
sizehint!(::BioSequences.ResizableSeq, ::Integer)
empty!(::BioSequences.BioSequence)
spliceinto!(::BioSequence, ::Integer, ::Any)
spliceinto!(::BioSequence, ::UnitRange, ::Any)
```

Here are some examples:

```jldoctest
julia> seq = ResizableSeq(dna"ACG")
3nt DNA Sequence:
ACG

julia> push!(seq, DNA_T)
4nt DNA Sequence:
ACGT

julia> append!(seq, dna"AT")
6nt DNA Sequence:
ACGTAT

julia> deleteat!(seq, 2)
5nt DNA Sequence:
AGTAT

julia> deleteat!(seq, 2:3)
3nt DNA Sequence:
AAT

```

### Additional transformations

In addition to these basic modifying functions, other sequence transformations
that are common in bioinformatics are also provided.

```@docs
reverse!(::BioSequences.LongSequence)
reverse(::BioSequences.LongSequence{<:NucleicAcidAlphabet})
complement!
complement
reverse_complement!
reverse_complement
ungap!
ungap
canonical!
canonical
```

Some examples:

```jldoctest
julia> seq = dna"ACGTAT"
6nt DNA Sequence:
ACGTAT

julia> reverse!(seq)
6nt DNA Sequence:
TATGCA

julia> complement!(seq)
6nt DNA Sequence:
ATACGT

julia> reverse_complement!(seq)
6nt DNA Sequence:
ACGTAT

```

Many of these methods also have a version that makes a copy of the input
sequence, so you get a modified copy, and don't alter the original sequence.
Such methods are named the same, but without the exclamation mark.
E.g. `reverse` instead of `reverse!`, and `ungap` instead of `ungap!`.

#### Translation

[`translate`](@ref) converts DNA or RNA to an amino acid sequence. It uses
the standard genetic code by default. To use a different code, look up
its NCBI ID in [`ncbi_trans_table`](@ref) or construct a [`GeneticCode`](@ref).

```jldoctest
julia> translate(dna"ATGTGA")
2aa Amino Acid Sequence:
M*

julia> translate(dna"ATGTGA"; code=ncbi_trans_table[2])
2aa Amino Acid Sequence:
MW
```

```@docs
translate
translate!
try_translate!
TranslationError
TranslationErrorKind
GeneticCode
BioSequences.standard_genetic_code
ncbi_trans_table
```

```jldoctest
julia> ncbi_trans_table
Translation Tables:
  1. The Standard Code
  2. The Vertebrate Mitochondrial Code
  3. The Yeast Mitochondrial Code
  4. The Mold, Protozoan, and Coelenterate Mitochondrial Code and the Mycoplasma/Spiroplasma Code
  5. The Invertebrate Mitochondrial Code
  6. The Ciliate, Dasycladacean and Hexamita Nuclear Code
  9. The Echinoderm and Flatworm Mitochondrial Code
 10. The Euplotid Nuclear Code
 11. The Bacterial, Archaeal and Plant Plastid Code
 12. The Alternative Yeast Nuclear Code
 13. The Ascidian Mitochondrial Code
 14. The Alternative Flatworm Mitochondrial Code
 15. Blepharisma Macronuclear Code
 16. Chlorophycean Mitochondrial Code
 21. Trematode Mitochondrial Code
 22. Scenedesmus obliquus Mitochondrial Code
 23. Thraustochytrium Mitochondrial Code
 24. Pterobranchia Mitochondrial Code
 25. Candidate Division SR1 and Gracilibacteria Code

```

<https://www.ncbi.nlm.nih.gov/Taxonomy/taxonomyhome.html/index.cgi?chapter=cgencodes>
