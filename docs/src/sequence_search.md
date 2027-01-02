```@meta
CurrentModule = BioSequences
DocTestFilters = [r"LongSequence\{DNAAlphabet\{4\}\}|LongDNA\{4\}"]
DocTestSetup = quote
    using BioSequences
end
```

# Searching for sequence motifs

There are many ways to search for particular motifs in biological sequences:

1. Exact searches, where you are looking for exact matches of a particular
   character or substring.
2. Approximate searches, where you are looking for sequences that are
   sufficiently similar to a given sequence or family of sequences.
3. Searches where you are looking for sequences that conform to some sort of
   pattern.

Like other Julia sequences such as `Vector`, you can search a `BioSequence` with
the `findfirst(predicate, collection)` method pattern.

All these kinds of searches are provided in BioSequences.jl, and they all
conform to the `findnext`, `findprev`, and `occursin` patterns established in
`Base` for `String` and collections like `Vector`.

The exception is searching using the specialised
regex provided in this package, which, as you shall see, conforms to the `match`
pattern established in `Base` for PCREs and `String`s.

## Symbol search

```jldoctest
julia> seq = dna"ACAGCGTAGCT";

julia> findfirst(DNA_A, seq)
1

julia> findlast(DNA_A, seq)
8

julia> findnext(DNA_A, seq, 2)
3

julia> findprev(DNA_A, seq, 7)
3

julia> findall(DNA_A, seq)
3-element Vector{Int64}:
 1
 3
 8
```

## Homopolymers

Use `homopolymers` to find runs of the same symbol:

```@docs
homopolymers
```

## Exact search

```@docs
ExactSearchQuery
```

## Allowing mismatches

```@docs
ApproximateSearchQuery
```

## Searching according to a pattern

### Regular expression search

Query patterns can be described in regular expressions. The syntax supports
a subset of Perl and PROSITE's notation.

Biological regexes can be constructed using the `BioRegex` constructor, for
example by doing `BioRegex{AminoAcid}("MV+")`. For BioRegex literals, it is
instead recommended to use the `@biore_str` macro:

The Perl-like syntax starts with `biore` (BIOlogical REgular expression)
and ends with a symbol option: `dna`, `rna`, or `aa`. For example, `biore"A+"dna`
is a regular expression for DNA sequences and `biore"A+"aa` is for amino acid
sequences. The symbol options can be abbreviated to their first character: `d`,
`r`, or `a`, respectively.

Here are examples of using the regular expression for `BioSequence`s:
```jldoctest
julia> match(biore"A+C*"dna, dna"AAAACC")
BioSequences.RE.RegexMatch{LongSequence{DNAAlphabet{4}}}(AAAACC, [1, 7])

julia> match(biore"A+C*"d, dna"AAAACC")
BioSequences.RE.RegexMatch{LongSequence{DNAAlphabet{4}}}(AAAACC, [1, 7])

julia> occursin(biore"A+C*"dna, dna"AAC")
true

julia> occursin(biore"A+C*"dna, dna"C")
false

```

`match` returns a `RegexMatch` if a match is found, and `nothing` otherwise.

The table below summarizes available syntax elements.

| Syntax | Description | Example |
|:------:|:------------|:--------|
| `\|` | alternation | `"A\|T"` matches `"A"` and `"T"` |
| `*` | zero or more repetitions | `"TA*"` matches `"T"`, `"TA"`, and `"TAA"` |
| `+` | one or more repetitions | `"TA+"` matches `"TA"` and `"TAA"` |
| `?` | zero or one repetition | `"TA?"` matches `"T"` and `"TA"` |
| `{n,}` | `n` or more repetitions | `"A{3,}"` matches `"AAA"` and `"AAAA"` |
| `{n,m}` | `n`–`m` repetitions | `"A{3,5}"` matches `"AAA"`, `"AAAA"`, and `"AAAAA"` |
| `^` | the start of the sequence | `"^TAN*"` matches `"TATGT"` |
| `$` | the end of the sequence | `"N*TA$"` matches `"GCTA"` |
| `(...)` | pattern grouping | `"(TA)+"` matches `"TA"` and `"TATA"` |
| `[...]` | one of the symbols | `"[ACG]+"` matches `"AGGC"` |

`eachmatch` and `findfirst` are also defined, just like the usual regex and string
methods found in `Base`.

```jldoctest
julia> collect(matched(x) for x in eachmatch(biore"TATA*?"d, dna"TATTATAATTA")) # overlap
4-element Vector{LongSequence{DNAAlphabet{4}}}:
 TAT  
 TAT
 TATA
 TATAA

julia> collect(matched(x) for x in eachmatch(biore"TATA*"d, dna"TATTATAATTA", false)) # no overlap
2-element Vector{LongSequence{DNAAlphabet{4}}}:
 TAT  
 TATAA

julia> findfirst(biore"TATA*"d, dna"TATTATAATTA")
1:3

julia> findfirst(biore"TATA*"d, dna"TATTATAATTA", 2)
4:8

```

Noteworthy differences from strings are:

* Ambiguous characters match any compatible characters (e.g. `biore"N"d` is equivalent to `biore"[ACGT]"d`).
* Whitespace is ignored (e.g. `biore"A C G"d` is equivalent to `biore"ACG"d`).

The PROSITE notation is described in [ScanProsite - user
manual](https://prosite.expasy.org/scanprosite/scanprosite_doc.html). The syntax
supports almost all notations including the extended syntax. The PROSITE
notation starts with the `prosite` prefix, and no symbol option is needed because it
always describes patterns of amino acid sequences:

```jldoctest
julia> match(prosite"[AC]-x-V-x(4)-{ED}", aa"CPVPQARG")
BioSequences.RE.RegexMatch{LongAA}(CPVPQARG, [1, 9])

julia> match(prosite"[AC]xVx(4){ED}", aa"CPVPQARG")
BioSequences.RE.RegexMatch{LongAA}(CPVPQARG, [1, 9])

```
