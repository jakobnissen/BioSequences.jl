###
### String Decorators
###
###
### String literals for LongSequences
###
### This file is a part of BioJulia.
### License is MIT: https://github.com/BioJulia/BioSequences.jl/blob/master/LICENSE.md

remove_newlines(s) = replace(s, r"\r|\n" => "")

"""
    @dna_str(seq, flag="s") -> LongDNA{4}

Create a `LongDNA{4}` sequence at parse time from string `seq`.
If `flag` is `"s"` ('static', the default), the sequence is created at parse time,
and inserted directly into the returned expression.
A static sequence ought not to be mutated.
Alternatively, if `flag` is `"d"` (dynamic), a new sequence is parsed and created
whenever the code where the macro is placed is run.

See also: [`@aa_str`](@ref), [`@rna_str`](@ref)

# Examples
A static literal shares storage across calls. A dynamic literal gives each
call independent storage.
```jldoctest
julia> f() = dna"TAG";

julia> f()[1] = DNA_A; String(f())
"AAG"

julia> g() = dna"TAG"d;

julia> g()[1] = DNA_A; String(g())
"TAG"
```
"""
macro dna_str(seq, flag)
    if flag == "s"
        return LongDNA{4}(remove_newlines(seq))
    elseif flag == "d"
        return quote
            LongDNA{4}($(remove_newlines(seq)))
        end
    end
    error("Invalid DNA flag: '$(flag)'")
end

macro dna_str(seq)
    return LongDNA{4}(remove_newlines(seq))
end

"""
The `LongRNA{4}` equivalent to `@dna_str`

See also: [`@dna_str`](@ref), [`@aa_str`](@ref)

# Examples
```jldoctest
julia> rna"UCGUGAUGC"
9nt RNA Sequence:
UCGUGAUGC
```
"""
macro rna_str(seq, flag)
    if flag == "s"
        return LongRNA{4}(remove_newlines(seq))
    elseif flag == "d"
        return quote
            LongRNA{4}($(remove_newlines(seq)))
        end
    end
    error("Invalid RNA flag: '$(flag)'")
end

macro rna_str(seq)
    return LongRNA{4}(remove_newlines(seq))
end


"""
The `AminoAcidAlphabet` equivalent to `@dna_str`

See also: [`@dna_str`](@ref), [`@rna_str`](@ref)

# Examples
```jldoctest
julia> aa"PKLEQC"
6aa Amino Acid Sequence:
PKLEQC
```
"""
macro aa_str(seq, flag)
    if flag == "s"
        return LongAA(remove_newlines(seq))
    elseif flag == "d"
        return quote
            LongAA($(remove_newlines(seq)))
        end
    end
    error("Invalid Amino Acid flag: '$(flag)'")
end

macro aa_str(seq)
    return LongAA(remove_newlines(seq))
end
