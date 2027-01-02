```@meta
CurrentModule = BioSequences
DocTestSetup = quote
    using BioSequences
end
```
# Generating random sequences

## Long sequences

You can generate random long sequences using the functions below.
To draw from other symbols than the default ones, pass `randseq` a collection of symbols,
or a `SamplerWeighted`:

```@docs
randseq
randdnaseq
randrnaseq
randaaseq
SamplerWeighted
BioSequences.default_sampler
```

Biological sequences can also be used as collections in `rand`. For example, `rand(seq)`
draws a random symbol from `seq`, and `rand(seq, 10)` draws a vector of 10 symbols.
