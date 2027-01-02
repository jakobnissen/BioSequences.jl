# Changelog
All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](http://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](http://semver.org/spec/v2.0.0.html).

## [4.0.0]
* Wrap byte vectors with `StringView` from Base for construction,
  copying and alphabet detection, for example `LongDNA{4}(StringView(bytes))`.
* Add the public function `BioSequences.from_raw_words`, which creates a `LongSequence` or
  `ResizableSeq` from packed `UInt64` words without copying, and
  `BioSequences.to_raw_words`, which gives the packed words of a `LongSequence`.
* `BioSequences.bits_per_symbol` and `BioSequences.iscomplete` are now public for alphabets.
* Remove the aliases `NucSeq` and `LongNuc`. `NucSeq{2}` also matched custom alphabets with
  ambiguous symbols or another encoding. Use `BioSequence{<:NucleicAcidAlphabet}` for any
  nucleotide sequence, or dispatch on one of the unions below.
* The unions `BioSequences.TwoBitNucleotideAlphabet`, `FourBitNucleotideAlphabet` and
  `StandardNucleotideAlphabet` of the built-in DNA and RNA alphabets are now public.
* The meaning of `N` in `NucleicAcidAlphabet{N}` is now up to the concrete subtype. Custom
  subtypes must implement `BioSequences.BitsPerSymbol`, which they no longer inherit.
* `count(iscertain, seq)` now includes `AA_Term`, in agreement with `iscertain(AA_Term)`
  and `findall(iscertain, seq)`.
* `gc_content(seq)` now calls `count(isGC, seq)`. Custom sequence types can implement this
  `count` method to make both functions faster.
* Remove constructors taking a source and a range. Pass a view instead, for example
  `LongDNA{2}(view(src, 5:9))` instead of `LongDNA{2}(src, 5:9)`.
* Custom alphabets must now implement `BioSequences.tryencode`, which returns
  `nothing` for symbols not in the alphabet, instead of `BioSequences.encode`.
* Custom ASCII alphabets now implement `BioSequences.tryencode_ascii` and
  return a `UInt` code or `nothing` for each byte.
* The interface for custom types is now public: `BioSequences.encode`, `tryencode`,
  `decode`, `BitsPerSymbol`, `EncodeError`,
  `extract_encoded_element` and `encoded_setindex!`.
* Remove `BioSequences.encoded_data_eltype`. Custom sequence types must now use `UInt` codes
  in `extract_encoded_element` and `encoded_setindex!`.
* `findall` with a search query and a range now works for custom sequence types that do
  not implement `view`.
* Document that uninitialized sequences may contain invalid symbols, and that custom
  sequence and alphabet types must not have undefined behaviour when given them.
* The API for ASCII alphabets is now public: `BioSequences.AsciiAlphabet`,
  `UnicodeAlphabet`, `AlphabetCode`, `codetype` and `tryencode_ascii`.
* `BioSequences.owning_type` is now public. Custom sequence types that do not own their
  data must implement it. Functions returning a new sequence, such as `reverse`, `*` and
  range indexing, create an `owning_type(x)` with the constructor `T(undef, n)`.
* `empty(T)` for a sequence type `T` now creates an empty `BioSequences.owning_type(T)`
  with the constructor taking `undef`. For example, `empty` of a view type returns a
  `LongSequence`.
* `x[:]` now forwards to indexing with a range instead of `copy`.
* Custom sequence types that can change length must now implement
  `BioSequences.isresizable(::Type{T}) = true` in addition to `resize!`. Functions that
  change the length of other sequences throw an `ArgumentError` before modifying them.
* Remove `BioSequences.has_interface`. The requirements for custom types are described
  in the docstrings of `Alphabet` and `BioSequence`.
* Custom `BioSequence` types must define `==` and `isless` to support comparison.
  Comparing incompatible alphabets now throws, even for empty sequences.
* Translation API has been upgrades:
    - Rename the translation keyword `allow_ambiguous_codons` to `allow_ambiguous_aa`.
    - Remove the `alternative_start` translation keyword.
    - `BioSequences.standard_genetic_code` is now public.
    - Remove global identifiers of nonstandard NCBI codes. Access nonstandard
      built-in codes by NCBI ID through the read-only dictionary `ncbi_trans_table`
    - Construct a `GeneticCode` from RNA triplet and amino acid pairs
    - Translation failures now throw `TranslationError`. Use `try_translate!` to
      receive the error and recover the successfully translated prefix.
* Remove the generic constructor for all `AbstractString` subtypes. Use
  `S(String(seq))` when a string type `S` has no constructor for sequences.
* Delete `Base.convert` methods of types which has identity, such as sequence types.
  Use constructors such as `LongDNA{4}(seq)` to explicitly create sequences.
* Inner constructors that were not supposed to be public are how hidden.
* `LongSequence` now has fixed length. Wrap existing sequences in
  `ResizableSeq(seq)` for length-changing operations, including `filter!`
  and `ungap!`. Use `pushfirst!`, `popfirst!` and `prepend!` for front edits.
* Remove `seqmatrix`. Use `stack(seqs)` instead of `seqmatrix(seqs, :seq)`, and
  `stack(seqs; dims=1)` instead of `seqmatrix(seqs, :site)`.
* Remove `majorityvote`. It has no direct replacement.
* Remove position frequency and weight matrices: `PFM`, `PWM`, `PWMSearchQuery`, `maxscore`
  and `scoreat`. They have no direct replacement in this package.
* Remove `SamplerUniform`. `randseq` and `rand!` now take any collection to draw uniformly
  from, for example `randseq(DNAAlphabet{2}(), dna"AT", 10)`.
* `rand` can now draw symbols from a sequence, for example `rand(dna"ACGT")`.
* Add the public function `BioSequences.default_sampler`. Custom alphabets can implement it
  to change what `randseq` and `rand!` draw from by default, for all sequence types, instead
  of adding a method to `rand!`.
* Remove the deprecated functions `n_ambiguous`, `n_gaps` and `n_certain`. Instead, use
  `count(isambiguous, seq)`, `count(isgap, seq)` and `count(iscertain, seq)`.
* Remove the deprecated method `count(f, ::BioSequence, ::BioSequence)`. Instead, use
  `count(splat(f), zip(a, b))`.
* `matches` and `mismatches` now throw a `DimensionMismatch` if the sequences have
  different lengths.
* `matches` and `mismatches` now treat DNA and RNA as interchangeable, in agreement with `==`.
  For example, `mismatches(dna"TAG", rna"UAG")` is now 0.
* `count(==(symbol), seq)` now returns 0 if `symbol` is not in the alphabet of `seq`, instead
  of throwing an `EncodeError`.
* Concatenating 2-bit and 4-bit nucleotide sequences with `*` now gives a 4-bit sequence, no
  matter their order. For example, `LongDNA{2}("A") * dna"N"` no longer throws.
* Concatenating DNA and RNA sequences with `*` now throws an `ArgumentError`, instead of
  using the type of the first sequence. Convert the sequences to the same kind first.
* Add `as_dna` and `as_rna`, which convert between DNA and RNA sequences in constant time,
  by sharing the storage of the original sequence.
* Characters which are not in the alphabet now always throw `EncodeError`. Previously, reading
  them from e.g. a `Vector{Char}`, or writing them with e.g. `seq[1] = '!'` or `push!`, could
  throw `InexactError`.
* `push!` and `insert!` no longer change the sequence if the symbol cannot be encoded.
* Remove `isrepetitive`. Instead, use the new function `homopolymers(seq, min_len)`, which
  iterates over the index ranges of all runs of at least `min_len` identical symbols.
  Replace `isrepetitive(seq, n)` with `!isempty(homopolymers(seq, n))`, and
  `isrepetitive(seq)` with `allequal(seq)`.
* Remove the `force` argument of `resize!`. Use the new `sizehint!(seq, length(seq))` to free
  unused memory. `sizehint!` can also reserve capacity at either end of a `ResizableSeq`.
* `show` and `repr` of a sequence now only truncate it if the `:limit` property of the `IO` is
  set, like in the REPL.
* Require Julia 1.14 or later.

## [3.5.0]
* Add `spliceinto!`. This function inserts a sequence into a biosequence,
  and optionally deletes part of the original sequence. The naming difference
  from `Base.splice!` reflects is slightly different API.
* Optimise various methods

## [3.4.0]
* Deprecate functions `n_ambiguous`, `n_gaps` and `n_certain`. Instead, use the
  equivalent methods `count(f, seq)` with the appropriate function `f`.
* Deprecate method `Base.count(::Function, ::BioSequence, ::BioSequence)`, and
  the other methods of `count` which are subtypes of this.
* Deprecate use of functions `matches` and `mismatches` where the input seqs
  have different lengths.
* Optimise `count(==(biosymbol), biosequence)` and `count(==(biosymbol),
  biosequence)`
* Optimise contruction of `LongSequence` nucleotide sequences from sequences
  with a different bit-number (e.g. two-bit seqs from four-bit seqs)

## [3.3.0]
* Add functions `bioseq` and `guess_alphabet` to easily construct a biosequence
  of an unknown alphabet from e.g. a string.
* Relax requirement of `decode`, such that it no longer needs to check for
  invalid data. Note that this change is not breaking, since it is not possible
  for correctly-implemented `Alphabet` and `BioSequence` to store invalid data.

## [3.2.0]
* Dropped support for Julia versions older than 1.10.0
* Added a 'Recipes' page to the documentation
* Add new genetic code: `blepharisma_macronuclear_genetic_code`
* Improve documentation of sequence count methods and sequence string literals
* Various performance improvements to counting, `ExactSearchQuery` and
  `ispalindromic`

## [3.1.6]
* The heuristics for translating sequences with ambiguous symbols is now improved.
  Now, `translate` does not rely on heuristics but uses an algorithm that always
  returns exactly the right amino acid in the face of ambiguous nucleotides.

## [3.1.5]
* Attempting to translate a nucleotide sequence with gap symbols now throws an error (#278, see #277)

## [3.1.4]
* Migrate from SnoopPrecompile to PrecompileTools (#273)

## [3.1.3]
* Improve error when mis-encoding `LongDNA` from byte-like inputs (#267)
* Remove references to internal `Random.GLOBAL_RNG` (#265)

## [3.1.2]
* Fix bug in converting `LongSubSeq` to `LongSequence` (#261)

## [3.1.1]
* Add `iterate` method for `Alphabets` (#233)
* Add SnoopPrecompile workload and dependency on SnoopPrecompile (#257)

## [3.1.0]
### Added
* Add `rand!([::AbstractRNG], ::LongSequence, [::Sampler])` methods

## [3.0.2]
### Added
* It is now possible to `join` BioSymbols into a BioSequence.
* Add `findall` methods to `BioSequence`

## [3.0.1]
Release has been yanked from General Registry

## [3.0]
### Removed
- Removed `unsafe_setindex!`. Instead, use normal setindex with `@inbounds`.
- Removed minhashing functionality - see package MinHash.jl
- Removed composition functionality - see package Kmers.jl
- Removed ReferenceSequence functionality
- Removed demultiplexer functionality
- Removed kmer functionality - this is moved to Kmers.jl
- Removed VoidAlphabet and CharAlphabet
- Removed ConditionIterator

### Added
- Added type `LongSubSeq`, a view into a `LongSequence`.
- Added method `translate!(::LongAminoAcidSeq, ::LongNucleotideSeq; kwargs...)`
- Added method `join(::Type{T<:BioSeuence}, it)` to join an iterable of biosequences
to a new instance of T.
- Added method `join!(s::BioSequence, it)`, an in-place version of `join`

### Changed
- `LongSequence` is no longer copy-on-write. For views, use `LongSubSeq`.
- Renamed `LongAminoAcidSeq` -> `LongAA`, `LongNucleotideSeq` -> `LongNuc`
  `LongRNASeq` -> `LongRNA` and `LongDNASeq` -> `LongDNA`
- The interface for `Alphabet` and `BioSequence` is now more clearly defined, documented, and tested.
- The constructor `LongSequence{A}(::Integer)` has been removed in favor of `LongSequence{A}(undef, ::Integer)`.
- Biological sequences can no longer be converted to/from strings and vectors.
- Updated the element and substring search API to conform to `Base.find*` patterns.

## [2.0.1]
### Changed
- Fixed syntax errors where functions were marked with `@inbounds` instead of
  `@inline`.
  
## [2.0]
### Added
- New subtypes of Random.Sampler, SamplerUniform and SamplerWeighted.
- Random `LongSequence`s can now be created with `randseq`,
  optionally using a sampler to specify element distribution.
- All random `LongSequence` generator methods take an optional AbstractRNG
  argument.
- Add methods to `randseq` to optimize random generation of `NucleicAcid` or
  `AminoAcid` `LongSequence`s.
- BioGenerics is now a dependency - replaces BioCore.
- A `SkipmerFactory` iterator that allows iteration over the Skipmers in a 
  nucleotide sequence. A Skipmer is a `Mer` (see changed below), that is
  generated using a certain cyclic nucleotide sampling pattern.
  See [this paper](https://www.biorxiv.org/content/early/2017/09/19/179960.full.pdf+html)
  for more details.
- A `BigMer` parametric primitive type has been added, that has the same
  functionality as `Mer` (see changed section), but uses 128 bits instead of 64.
- An abstract parametric type called `AbstractMer` has been added to unify `Mer`
  and `BigMer`.
- Generators of bit-parallel iteration code have been introduced to help
  developers write bitparallel implementations of some methods. Counting GC
  content, matches and mismatches have been migrated to use these generators.
- Added `occursin` methods for exact matching.

### Changed
- The abstract `Sequence` type is now called `BioSequence{A}`.
- The type previously called `BioSequence{A}` is now `LongSequence{A}`.
- `Kmers` are now a parametric primitive type: `Mer{A<:NucleicAcidAlphabet{2},K}`.
- `unsafe_setindex!` has been made systematic for all `setindex` methods as a 
  way of bypassing all bound checking and `orphan!` calls.
- Kmer string literals have been updated, they are now `mer""` string literals,
  and they have a flag to enforce the type of `Mer` e.g.: `mer"ATCG"dna`,
  `mer"AUCG"rna`
- No longer use an old version of Twiddle and deprecated functions.
- Using `Base.count` with certain functions and sequence combinations dispatches
  to highly optimized bit-parallel implementations, falling back to a default
  naive counting loop by default for all other predicate-sequence combinations.
- No more implicit conversion from strings to biological sequences. The `Base.convert`
  methods have been renamed to `Base.parse` methods.

### Removed
- The FASTQ module.
- The FASTA module.
- The TwoBit module.
- The ABIF module.
- BioCore is no longer a dependency.
- Automa is no longer a dependency.

## [1.1.0]
### Changed
- Automatic conversion of `LongDNASeq` to `LongRNASeq` when translating
  sequences.
- Add `alternative_start` keyword argument to translate().
- Add abstract type for kmer iterators.
- :racehorse: Faster kmer iteration.
- Fixed indexing in ABIF records.

## [1.0.0] - 2018-08-23
### Added
- Issue and PR templates.
- Code of Conduct and Contributing files.
- A changelog file.
- Support for julia v0.7 and v1.0.

### Removed
- :exclamation: Support for julia v0.6.

## [0.8.3] - 2018-02-28
### Changed
- Fix the `sequence` method so as the sequence type can be specified, allowing
  type-stable efficient code generation.

## [0.8.2] - 2018-02-19
### Changed
- A bug fix for `FASTA.Record` writing where the width parameter of a
  `FASTA.Writer` is less than or equal to zero.

## [0.8.1] - 2017-11-10
### Changed
- Update documentation generation.
- Fixes to type definition keywords.
- Bit-parallel GC counting.

## [0.8.0] - 2017-08-16
### Added
- Position weight matrix search functionality.
- A generalised composition method.
- `typemin` and `typemax` methods for `Kmer` types.

### Changed
- `MinHash` function now generalised to `Reader` types.
- Updates to doc tests.

## [0.7.0] - 2017-07-28
### Added
- Support for julia v0.6 only.

### Removed
- :exclamation: Dropped support for julia v0.5.

## [0.6.3] - 2017-07-06
### Changed
- Iterators.jl is not longer used as a dependency in favour of Itertools.jl.

## [0.6.1] - 2017-06-20
### Changed
- Bug-fix for site-counting algorithm.

## [0.6.0] - 2017-06-14
### Added
- :arrow_up: Compatibility with julia v0.6.
- The `ungap` and `ungap!` methods, that are shorthand for filtering gaps from
  biological sequences.

### Changed
- Bug fixes for Kmer iteration that were caused by gaps in 4-bit encoded sequences.

## [0.5.0] - 2017-06-07
### Added
- All files pertaining to the old Bio.Seq module.

[Unreleased]: https://github.com/BioJulia/BioSequences.jl/compare/v2.0.1...HEAD
[2.0.1]: https://github.com/BioJulia/BioSequences.jl/compare/v2.0.0...v2.0.1
[2.0.0]: https://github.com/BioJulia/BioSequences.jl/compare/v1.1.0...v2.0.0
[1.1.0]: https://github.com/BioJulia/BioSequences.jl/compare/v1.0.0...v1.1.0
[1.0.0]: https://github.com/BioJulia/BioSequences.jl/compare/v0.8.3...v1.0.0
[0.8.3]: https://github.com/BioJulia/BioSequences.jl/compare/v0.8.2...v0.8.3
[0.8.2]: https://github.com/BioJulia/BioSequences.jl/compare/v0.8.1...v0.8.2
[0.8.1]: https://github.com/BioJulia/BioSequences.jl/compare/v0.8.0...v0.8.1
[0.8.0]: https://github.com/BioJulia/BioSequences.jl/compare/v0.7.0...v0.8.0
[0.7.0]: https://github.com/BioJulia/BioSequences.jl/compare/v0.6.3...v0.7.0
[0.6.3]: https://github.com/BioJulia/BioSequences.jl/compare/v0.6.1...v0.6.3
[0.6.1]: https://github.com/BioJulia/BioSequences.jl/compare/v0.6.0...v0.6.1
[0.6.0]: https://github.com/BioJulia/BioSequences.jl/compare/v0.5.0...v0.6.0
[0.5.0]: https://github.com/BioJulia/BioSequences.jl/tree/v0.5.0
