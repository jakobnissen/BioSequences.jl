# Transformations
# ===============
#
# Methods that manipulate and change a biological sequence.
#
# This file is a part of BioJulia.
# License is MIT: https://github.com/BioJulia/BioSequences.jl/blob/master/LICENSE.md

"""
    empty!(seq::BioSequence)

Completely empty the biological sequence `seq`.
"""
function Base.empty!(seq::BioSequence)
    check_resizable(seq)
    return resize!(seq, 0)
end

"""
    push!(seq::BioSequence, x)

Append a biological symbol `x` to a biological sequence `seq`.
"""
function Base.push!(seq::BioSequence, x)
    check_resizable(seq)
    # Encode first, so that seq is not modified on failure
    code = recode_symbol(Alphabet(seq), x)
    resize!(seq, length(seq) + 1)
    encoded_setindex!(seq, code, length(seq))
    return seq
end

"""
    pop!(seq::BioSequence)

Remove the symbol from the end of a biological sequence `seq` and return it.
Returns a variable of `eltype(seq)`.
"""
function Base.pop!(seq::BioSequence)
    check_resizable(seq)
    if isempty(seq)
        throw(ArgumentError("sequence must be non-empty"))
    end
    @inbounds x = seq[end]
    deleteat!(seq, lastindex(seq))
    return x
end

"""
    insert!(seq::BioSequence, i, x)

Insert a biological symbol `x` into a biological sequence `seq` at the given
index `i`. Returns the mutated `seq`.

# Examples
```jldoctest
julia> seq = ResizableSeq(dna"ATGCA")
5nt DNA Sequence:
ATGCA

julia> insert!(seq, 3, 'A')
6nt DNA Sequence:
ATAGCA
```
"""
function Base.insert!(seq::BioSequence, i::Integer, x)
    check_resizable(seq)
    i == length(seq) + 1 && return push!(seq, x)
    checkbounds(seq, i)
    # Encode first, so that seq is not modified on failure
    code = recode_symbol(Alphabet(seq), x)
    resize!(seq, length(seq) + 1)
    copyto!(region(seq, (i + 1):length(seq)), region(seq, i:(length(seq) - 1)))
    encoded_setindex!(seq, code, i)
    return seq
end

"""
    spliceinto!(seq::BioSequence, i::Integer, x)

Insert the sequence `x` into a biological sequence `seq` at the given index `i`.
After splicing, the `seq`'s symbols at indices `i:i+length(x)-1` are equal to `x`,
and the symbols that were previously there are moved to the right.

!!! warning
    The result is unspecified if `x` aliases `seq`.
    If it might, pass `copy(x)` instead.

# Examples
```jldoctest
julia> seq = ResizableSeq(dna"TAGTGCA");

julia> spliceinto!(seq, 3, "CAGGA")
12nt DNA Sequence:
TACAGGAGTGCA
```
"""
function spliceinto!(seq::BioSequence, i::Integer, x)
    check_resizable(seq)
    oldlen = length(seq)
    i == oldlen + 1 && return append!(seq, x)
    @boundscheck checkbounds(seq, i)
    # Prepare x first, so an unsupported source is rejected before resizing.
    input = pin_source(EncodedSource(Alphabet(seq), x))
    n = length(input)
    resize!(seq, oldlen + n)
    tail = region(seq, (i + n):length(seq))
    input = unalias(tail, input)
    copyto!(tail, region(seq, i:oldlen))
    copy_encoded!(region(seq, i:(i + n - 1)), input)
    return seq
end

"""
    spliceinto!(seq::BioSequence, span::UnitRange, x)

Delete the symbols at indices `span` in `seq`, then copy `x` into the
first deleted position, and return `seq`.

This is equivalent to `deleteat!(seq, span); spliceinto!(seq, first(span), x)`,
but is more efficient.
`span` must be nonempty, or this function will throw an `ArgumentError`. To handle
potentially empty spans, check if the span is empty, and if so use `spliceinto!(seq, first(span), x)`.

!!! warning
    The result is unspecified if `x` aliases `seq`.
    If it might, pass `copy(x)` instead.

# Examples
```jldoctest
julia> seq = ResizableSeq(dna"TAGTGCA");

julia> spliceinto!(seq, 3:5, "CAGGA")
9nt DNA Sequence:
TACAGGACA
```
"""
function spliceinto!(seq::BioSequence, span::UnitRange, x)
    isempty(span) && throw(ArgumentError("span cannot be empty"))
    @boundscheck checkbounds(seq, span)
    oldlen = length(seq)
    input = pin_source(EncodedSource(Alphabet(seq), x))
    xlen = length(input)
    stop = first(span) + xlen - 1
    length(span) == xlen || check_resizable(seq)
    if length(span) < xlen
        resize!(seq, oldlen + xlen - length(span))
        tail = region(seq, (stop + 1):length(seq))
        input = unalias(tail, input)
        copyto!(tail, region(seq, (last(span) + 1):oldlen))
    elseif length(span) > xlen
        # This moves the tail and then removes the symbols at the end.
        input = unalias(region(seq, (stop + 1):oldlen), input)
        deleteat!(seq, (stop + 1):last(span))
    end
    copy_encoded!(region(seq, first(span):stop), input)
    return seq
end

"""
    deleteat!(seq::BioSequence, range::UnitRange{<:Integer})

Delete the specified `range` from a biological sequence `seq`.

Modifies the input sequence.
"""
function Base.deleteat!(seq::BioSequence, range::UnitRange{<:Integer})
    check_resizable(seq)
    checkbounds(seq, range)
    isempty(range) && return seq
    copyto!(region(seq, first(range):(length(seq) - length(range))), region(seq, (last(range) + 1):length(seq)))
    resize!(seq, length(seq) - length(range))
    return seq
end

"""
    deleteat!(seq::BioSequence, i::Integer)

Delete a biological symbol at a single position `i` in a biological sequence
`seq`.

Modifies the input sequence.
"""
function Base.deleteat!(seq::BioSequence, i::Integer)
    check_resizable(seq)
    checkbounds(seq, i)
    copyto!(region(seq, i:(length(seq) - 1)), region(seq, (i + 1):length(seq)))
    resize!(seq, length(seq) - 1)
    return seq
end

"""
    append!(seq, other)

Add a biological sequence `other` onto the end of biological sequence `seq`.
Modifies and returns `seq`.

!!! warning
    The result is unspecified if `other` aliases `seq`.
    If it might, pass `copy(other)` instead.
"""
function Base.append!(seq::BioSequence, other)
    check_resizable(seq)
    start = length(seq) + 1
    input = pin_source(EncodedSource(Alphabet(seq), other))
    resize!(seq, length(seq) + length(input))
    copy_encoded!(region(seq, start:length(seq)), input)
    return seq
end

"""
    popfirst!(seq)

Remove the symbol from the beginning of a biological sequence `seq` and return
it. Returns a variable of `eltype(seq)`.
"""
function Base.popfirst!(seq::BioSequence)
    check_resizable(seq)
    if isempty(seq)
        throw(ArgumentError("sequence must be non-empty"))
    end
    @inbounds x = seq[1]
    deleteat!(seq, 1)
    return x
end

"""
    pushfirst!(seq, x)

Insert a biological symbol `x` at the beginning of a biological sequence `seq`.
"""
function Base.pushfirst!(seq::BioSequence, x)
    check_resizable(seq)
    resize!(seq, length(seq) + 1)
    copyto!(region(seq, 2:length(seq)), region(seq, 1:(length(seq) - 1)))
    @inbounds seq[firstindex(seq)] = x
    return seq
end

# Do not use filter!, since the sequence may not be resizable.
Base.filter(f, seq::BioSequence) = copy_selected(seq, Bool[f(x) for x in seq])

function Base.filter!(f, seq::BioSequence)
    check_resizable(seq)
    ind = 0
    @inbounds for i in eachindex(seq)
        if f(seq[i])
            ind += 1
        else
            break
        end
    end
    @inbounds for i in (ind + 1):lastindex(seq)
        v = seq[i]
        if f(v)
            ind += 1
            seq[ind] = v
        end
    end
    return resize!(seq, ind)
end

Base.map(f, seq::BioSequence) = map!(f, copy(seq))

function Base.map!(f, seq::BioSequence)
    @inbounds for i in eachindex(seq)
        seq[i] = f(seq[i])
    end
    return seq
end

"""
    reverse(seq::BioSequence)

Create reversed copy of a biological sequence.
"""
Base.reverse(seq::BioSequence) = reverse!(copy(seq))

function Base.reverse!(s::BioSequence)
    i, j = 1, lastindex(s)
    @inbounds while i < j
        s[i], s[j] = s[j], s[i]
        i, j = i + 1, j - 1
    end
    return s
end

"""
    complement(seq)

Create a complement sequence of `seq`.
"""
function BioSymbols.complement(seq::NucleotideSeq)
    return complement!(copy(seq))
end

complement!(seq::NucleotideSeq) = map!(complement, seq)

"""
    reverse_complement!(seq)

Create a reverse-complement sequence of `seq` in place.
"""
function reverse_complement!(seq::NucleotideSeq)
    return complement!(reverse!(seq))
end

"""
    reverse_complement(seq)

Create a reverse-complement sequence of `seq`.
"""
function reverse_complement(seq::NucleotideSeq)
    return complement!(reverse(seq))
end

"""
    canonical!(seq::NucleotideSeq)

Transform the `seq` into its canonical form if it is not already canonical.
Modify the input sequence in place.

For any sequence, there is a reverse complement, which is the same sequence, but
on the complementary strand of DNA:

```
------->
ATCGATCG
CGATCGAT
<-------
```

!!! note
    Using the [`reverse_complement`](@ref) of a DNA sequence will give this
    reverse complement.

Of the two sequences, the *canonical* one is the lesser of the two, i.e.
`canonical_seq < other_seq`.

Using this function on `seq` will ensure it is the canonical version.
"""
function canonical!(seq::NucleotideSeq)
    if !iscanonical(seq)
        reverse_complement!(seq)
    end
    return seq
end

"""
    canonical(seq::NucleotideSeq)

Create the canonical sequence of `seq`.

"""
canonical(seq::NucleotideSeq) = iscanonical(seq) ? copy(seq) : reverse_complement(seq)

"Create a copy of a sequence with gap characters removed."
ungap(seq::BioSequence) = filter(!isgap, seq)

"Remove gap characters from an input sequence."
ungap!(seq::BioSequence) = filter!(!isgap, seq)

###
### Shuffle
###

function Random.shuffle!(seq::BioSequence)
    # Fisher-Yates shuffle
    @inbounds for i in 1:(lastindex(seq) - 1)
        j = rand(i:lastindex(seq))
        seq[i], seq[j] = seq[j], seq[i]
    end
    return seq
end

function Random.shuffle(seq::BioSequence)
    return shuffle!(copy(seq))
end
