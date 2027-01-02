# Use bit 7 in a valid code to catch assumptions about ASCII lookup tables.
struct HighBitDNA <: Alphabet end
Base.eltype(::Type{HighBitDNA}) = DNA
BioSequences.BitsPerSymbol(::HighBitDNA) = BioSequences.BitsPerSymbol{8}()
BioSequences.symbols(::HighBitDNA) = (DNA_A, DNA_C)
BioSequences.codetype(::HighBitDNA) = BioSequences.AsciiAlphabet()
BioSequences.tryencode(::HighBitDNA, x::DNA) = x == DNA_A ? UInt(128) : x == DNA_C ? UInt(129) : nothing
BioSequences.decode(::HighBitDNA, x::UInt) = x == 128 ? DNA_A : DNA_C
BioSequences.tryencode_ascii(::HighBitDNA, b::UInt8) = b == 0x41 ? UInt(128) : b == 0x43 ? UInt(129) : nothing

# Stores codes as another type than UInt
struct ByteSeq <: BioSequence{DNAAlphabet{2}}
    codes::Vector{UInt8}
end
Base.length(x::ByteSeq) = length(x.codes)
BioSequences.extract_encoded_element(x::ByteSeq, i::Integer) = UInt(x.codes[i])
BioSequences.encoded_setindex!(x::ByteSeq, code::UInt, i::Integer) = x.codes[i] = code

@testset "Recoding schemes" begin
    B = BioSequences
    a = DNAAlphabet{2}()
    @test @inferred(B.RecodingScheme(a, SimpleSeq)) === B.Copyable()
    @test @inferred(B.RecodingScheme(a, LongRNA{4})) === B.FourToTwo()
    @test @inferred(B.RecodingScheme(DNAAlphabet{4}(), LongRNA{2})) === B.TwoToFour()
    @test @inferred(B.RecodingScheme(a, LongSequence{SparseDNA{2}})) === B.GenericRecoding()
    @test @inferred(B.RecodingScheme(SparseDNA{2}(), LongSequence{SparseDNA{2}})) === B.Copyable()
    @test @inferred(B.RecodingScheme(a, Test.GenericString)) === B.GenericRecoding()
    @test @inferred(B.RecodingScheme(a, ByteSeq)) === B.Copyable()
    bytes = ByteSeq(zeros(UInt8, 4))
    @test copy!(bytes, dna"ACGT") === bytes
    @test_throws DimensionMismatch copy!(bytes, dna"AC")
    @test_throws DimensionMismatch join!(bytes, (dna"A", dna"C"))
    @test String(bytes) == "ACGT"
    @test join!(bytes, (dna"AC", dna"GT")) === bytes
    @test copyto!(bytes, dna"ACGT") === bytes
    @test LongDNA{2}(bytes) == dna"ACGT"
    @test copyto!(bytes, 2, dna"AA", 1, 2) === bytes
    @test String(bytes) == "AAAT"
    high = LongSequence{HighBitDNA}("AC"^10)
    @test String(high) == "AC"^10
    @test_throws EncodeError copyto!(high, "AAAAAG")
    sv = StringView(b"ACGT")
    for s in ("ACGT", sv, SubString(sv, 1:4), SubString("ACGT", 1:4))
        @test @inferred(B.RecodingScheme(a, typeof(s))) === B.AsciiEncode()
        @test LongDNA{2}(s) == dna"ACGT"
    end
    for A in (
            a, DNAAlphabet{4}(), RNAAlphabet{2}(), RNAAlphabet{4}(),
            AminoAcidAlphabet(), ReducedAAAlphabet(), HighBitDNA(),
        )
        codes = Dict(UInt8(Char(x)) => B.encode(A, x) for x in symbols(A))
        for byte in 0x00:0xff
            key = byte >= 0x80 || A isa Union{ReducedAAAlphabet, HighBitDNA} ? byte : UInt8(uppercase(Char(byte)))
            expected = byte < 0x80 ? get(codes, key, nothing) : nothing
            @test B.tryencode_ascii(A, byte) === expected
        end
    end
end

@testset "Encoded sources" begin
    B = BioSequences
    A = DNAAlphabet{2}()
    function read_codes(x)
        result = Union{Nothing, UInt}[]
        i = firstindex(x)
        for _ in 1:length(x)
            push!(result, B.trycode(x, i))
            i = nextind(x, i)
        end
        return result
    end
    txt = "CANGT"
    codes = [0x01, 0x00, nothing, 0x02, 0x03]
    for (src, R) in (
            (txt, B.AsciiEncode), (SubString("A" * txt, 2), B.AsciiEncode),
            (StringView(collect(codeunits(txt))), B.AsciiEncode),
            (Test.GenericString(txt), B.GenericRecoding), (collect(txt), B.GenericRecoding),
            (LongDNA{4}(txt), B.FourToTwo), (view(LongDNA{4}("A" * txt), 2:6), B.FourToTwo),
            (ResizableSeq(LongDNA{4}(txt)), B.FourToTwo),
        )
        x = @inferred B.EncodedSource(A, src)
        @test x isa B.EncodedSource{R, DNAAlphabet{2}}
        @test Alphabet(x) === A
        @test length(x) == 5
        @test read_codes(x) == codes
        @test B.source_index(x, 3) == 3

        x = @inferred B.EncodedSource(A, src, 2, 3)
        @test x isa B.EncodedSource{R, DNAAlphabet{2}}
        @test length(x) == 3
        @test read_codes(x) == codes[2:4]
        @test B.source_index(x, 2) == 3
        @test isempty(read_codes(B.EncodedSource(A, src, typemin(Int), 0)))
        @test_throws BoundsError B.EncodedSource(A, src, 4, 3)
        @test_throws BoundsError B.EncodedSource(A, src, 0, 1)
    end
    for (dst, src) in ((DNAAlphabet{4}(), rna"CAGU"), (DNAAlphabet{4}(), LongRNA{2}("CAGU")), (A, SimpleSeq("CAGU")))
        x = B.EncodedSource(dst, src)
        @test read_codes(x) == [B.encode(dst, s) for s in (DNA_C, DNA_A, DNA_G, DNA_T)]
    end
    # Indices of strings with multibyte characters are not consecutive
    x = B.EncodedSource(AminoAcidAlphabet(), Test.GenericString("πAC"), 3, 2)
    @test read_codes(x) == [B.encode(AminoAcidAlphabet(), s) for s in (AA_A, AA_C)]
    @test B.source_index(x, 1) == 3
    @test_throws ArgumentError B.EncodedSource(A, b"AC")
    # Later resizing does not change what is read
    r = ResizableSeq(dna"ACGT")
    x = B.EncodedSource(A, r)
    resize!(r, 2)
    @test read_codes(x) == 0:3
end

@testset "Symbol conversion and encoding errors" begin
    D = LongDNA{2}
    # '!' and 'é' are not DNA. 'N' is DNA but cannot be encoded in two bits.
    for c in ('!', 'é', 'N')
        for src in (['A', c], Any['A', c], "A$c", Test.GenericString("A$c"))
            @test_throws EncodeError D(src)
            # "é" is two bytes, and strings are read as bytes
            @test_throws EncodeError copyto!(D("AAA"), src)
        end
        @test_throws EncodeError D((i for i in "A$c"))
        err = try
            D(['A', c])
        catch e
            e
        end
        @test err.val === c
        @test err.index == 2
    end
    @test_throws EncodeError LongAA(['!'])
    @test_throws EncodeError LongRNA{4}(['T'])
end

@testset "Chars are encoded like their symbols" begin
    B = BioSequences
    for A in (DNAAlphabet{2}(), DNAAlphabet{4}(), RNAAlphabet{2}(), RNAAlphabet{4}(), AminoAcidAlphabet())
        T = eltype(typeof(A))
        for c in Iterators.flatten(('\0':'\u17f', ['\U10ffff', reinterpret(Char, 0xff000000)]))
            symbol = try
                convert(T, c)
            catch
                nothing
            end
            expected = isnothing(symbol) ? nothing : B.tryencode(A, symbol)
            @test B.tryrecode_symbol(A, c) === expected
        end
    end
end

@testset "Failing to write a single symbol" begin
    for x in ('!', 'é', 'N', DNA_N, RNA_N)
        seq = ResizableSeq(LongDNA{2}("TAG"))
        @test_throws EncodeError seq[1] = x
        @test_throws EncodeError seq[1:2] = [x, x]
        @test_throws EncodeError seq[[true, false, false]] = [x]
        @test_throws EncodeError push!(seq, x)
        @test_throws EncodeError pushfirst!(seq, x)
        @test_throws EncodeError insert!(seq, 2, x)
        @test_throws EncodeError insert!(seq, 4, x)
        @test seq == dna"TAG"
    end
    seq = ResizableSeq(LongDNA{2}("TAG"))
    seq[1] = 'c'
    push!(seq, 'A')
    pushfirst!(seq, RNA_U)
    insert!(seq, 2, 'G')
    @test seq == dna"TGCAGA"
end

@testset "Recoding boundaries" begin
    D = LongDNA{2}
    for bytes in (UInt8[], b"AC")
        @test_throws ArgumentError D(bytes)
        @test_throws ArgumentError D(view(bytes, 1:0))
        @test_throws ArgumentError copy!(D(), bytes)
        @test_throws ArgumentError copyto!(D(), 1, bytes, 1, 0)
    end
    for s in ("πAC?", Test.GenericString("πAC?"), StringView(collect(codeunits("πAC?"))))
        d = D("TTTT")
        @test copyto!(d, 2, s, 3, 2) === d
        @test String(d) == "TACT"
        @test D(view(s, 3:4)) == dna"AC"
        @test_throws BoundsError copyto!(d, 1, s, 4, 3)
    end
    @test_throws Base.StringIndexError copyto!(D("TT"), 1, "πA", 2, 1)
    @test_throws EncodeError D("A\xffC")
    @test_throws EncodeError copyto!(D("TT"), 1, "πA", 1, 2)
    @test_throws DimensionMismatch copy!(D(), "A")
    @test_throws ArgumentError copyto!(D(), 1, D(), 1, -1)
    @test_throws BoundsError copyto!(D("A"), typemax(Int), "A", 1, 2)
    @test_throws BoundsError copyto!(D("A"), 1, D("A"), 1, typemax(Int))
    @test D((c for c in "ACGT")) == dna"ACGT"
    for i in (1, 33, 70)
        err = try
            copyto!(D("T"^71), 2, "π" * "A"^(i - 1) * "?" * "A"^(70 - i), 3, 70)
        catch e
            e
        end
        @test err isa EncodeError && err.index == i + 2 && err.val == UInt8('?')
        @test_throws EncodeError copyto!(D("T"^71), 2, LongDNA{4}("A"^(i - 1) * "-"), 1, i)
    end
    x = SimpleSeq("ACGU")
    @test copyto!(x, 2, x, 1, 3) === x
    @test String(x) == "AACG"
    @test copyto!(x, 2, D("GTA"), 2, 2) === x
    @test String(x) == "AUAG"
    @test D(x) == dna"ATAG"
    for op in (append!, prepend!)
        r = ResizableSeq(D("ACGT"))
        @test op(r, r) === r
        @test String(r) == "ACGTACGT"
    end
    r = ResizableSeq(D("ACGT"))
    spliceinto!(r, 2, view(r, 2:4))
    @test String(r) == "ACGTCGT"
    join!(r, (view(r, 5:7), r))
    @test String(r) == "CGTACGTCGT"
end

@testset "Encoding error positions" begin
    caught(f) = try
        f()
    catch e
        e
    end
    D = LongDNA{2}
    # Cover the first partial word, full words and the last partial word.
    for i in (1, 5, 33, 64, 70)
        s = "A"^(i - 1) * "N" * "A"^(70 - i) * "N"
        for src in (
                s, SubString(s, 1), Test.GenericString(s), collect(s), LongDNA{4}(s),
                view(LongDNA{4}("A" * s), 2:72), ResizableSeq(LongDNA{4}(s)),
            )
            val = src isa Union{String, SubString{String}} ? UInt8('N') : first(src[i:i])
            for f in (
                    () -> D(src), () -> copy!(D("T"^71), src), () -> copyto!(D("T"^80), src),
                    () -> copyto!(view(D("T"^80), 4:80), src), () -> append!(ResizableSeq(D("ACG")), src),
                )
                err = caught(f)
                @test err isa EncodeError && err.index == i && err.val == val
            end
            i > 2 || continue
            err = caught(() -> copyto!(D("T"^80), 4, src, 3, 69))
            @test err isa EncodeError && err.index == i && err.val == val
        end
    end
    err = caught(() -> D(c for c in "ACNA"))
    @test err isa EncodeError && err.index == 3 && err.val == 'N'
    # Destinations without packed storage
    err = caught(() -> copyto!(SimpleSeq("ACGU"), 2, "GAUNC", 2, 3))
    @test err isa EncodeError && err.index == 4
    err = caught(() -> copy!(ByteSeq(zeros(UInt8, 3)), dna"ANC"))
    @test err isa EncodeError && err.index == 2
end

@testset "Mutating with unsupported sources" begin
    ops = (append!, prepend!, (r, x) -> spliceinto!(r, 2, x), (r, x) -> spliceinto!(r, 2:3, x))
    for op in ops
        err = try
            op(ResizableSeq(dna"ACGT"), "Aπ")
        catch e
            e
        end
        @test err isa EncodeError && err.index == 2
        r = ResizableSeq(dna"ACGT")
        @test_throws ArgumentError op(r, b"ACG")
        @test r == dna"ACGT"
    end
end

@testset "Source snapshots" begin
    B = BioSequences
    r = ResizableSeq(dna"ACGT")
    s = SimpleSeq("ACGU")
    for (dst, src) in ((r, r), (r, view(r, 2:3)), (s, s), (s, B.region(s, 2:3)))
        snapshot = @inferred B.unalias(dst, src)
        @test snapshot !== src
        @test typeof(snapshot) === typeof(src)
        @test collect(snapshot) == collect(src)
    end
end

@testset "Packed region copies" begin
    for (S, T) in (
            (LongDNA{2}, LongRNA{4}), (LongRNA{4}, LongDNA{2}),
            (LongDNA{4}, LongRNA{4}), (LongRNA{2}, LongDNA{2}), (LongAA, LongAA),
        )
        pattern = S == LongAA ? "QMPFD" : eltype(S) == DNA ? "ACGTT" : "ACGUU"
        src = S(pattern^24)
        expected = [convert(eltype(T), x) for x in src]
        dst = T("C"^120)
        original = collect(dst)
        for i in 1:BioSequences.symbols_per_data_element(src),
                j in 1:BioSequences.symbols_per_data_element(dst),
                n in (0, 1, 7, 8, 9, 15, 16, 17, 31, 32, 33, 65)
            parent = copy(dst)
            ref = copy(original)
            ref[j:(j + n - 1)] = expected[i:(i + n - 1)]
            target = view(view(parent, :), j:(j + n - 1))
            @test copyto!(target, view(src, i:(i + n - 1))) === target
            @test collect(parent) == ref
        end
    end
    for (i, j) in ((1, 37), (37, 1))
        x = LongDNA{2}("ACGTT"^25)
        expected = collect(x)
        expected[j:(j + 69)] = expected[i:(i + 69)]
        copyto!(x, j, x, i, 70)
        @test collect(x) == expected
    end
    @test LongDNA{2}(view(LongRNA{4}("N" * "U"^33 * "-"), 2:34)) == LongDNA{2}("T"^33)
end

@testset "Copy destination lengths" begin
    for dst in (LongDNA{4}("ACGT"), view(LongDNA{4}("AACGT"), 2:5), SimpleSeq("ACGU"))
        prefix = @inferred BioSequences.region(dst, Base.OneTo(2))
        @test length(prefix) == 2
        @test typeof(prefix) === typeof(@inferred BioSequences.region(dst, Base.OneTo(4)))
        @test_throws BoundsError copyto!(dst, "CCCCC")
        @test @inferred(copyto!(dst, "CC")) === dst
        @test String(dst) == (dst isa SimpleSeq ? "CCGU" : "CCGT")
    end
    r = ResizableSeq(LongDNA{4}("ACGT"))
    @test @inferred(copy!(r, view(r, 2:4))) === r
    @test String(r) == "CGT"
    dst = view(LongDNA{4}("ACGT"), 2:3)
    @test copy!(dst, "TT") === dst
    @test_throws DimensionMismatch copy!(dst, "A")
    @test String(dst) == "TT"
end

mutable struct SinglePass{T}
    values::Vector{T}
    advertised::Int
    calls::Int
end
SinglePass(values, n = length(values)) = SinglePass(values, n, 0)
Base.length(it::SinglePass) = it.advertised
function Base.iterate(it::SinglePass)
    iszero(it.calls) || error("iterator restarted")
    return iterate(it, (i = 1,))
end
function Base.iterate(it::SinglePass, state)
    it.calls += 1
    state.i > length(it.values) && return nothing
    return it.values[state.i], (i = state.i + 1,)
end

struct NothingState end
Base.length(::NothingState) = 1
Base.iterate(::NothingState) = (DNA_C, nothing)
Base.iterate(::NothingState, ::Nothing) = nothing

@testset "Single-pass construction" begin
    for T in (LongDNA{2}, LongDNA{4}, LongAA, ResizableSeq{DNAAlphabet{4}}),
            n in (0, 1, 7, 8, 9, 15, 16, 17, 31, 32, 33, 63, 64, 65)
        txt = first("ACGT"^17, n)
        xs = collect(T(txt))
        it = SinglePass(xs)
        @test String(@inferred T(it)) == txt
        @test it.calls == n + 1
        @test String(T(x for x in xs)) == txt
        @test String(T(c for c in txt)) == txt
        @test_throws DimensionMismatch T(SinglePass(xs, n + 1))
        @test_throws DimensionMismatch T(SinglePass([xs; first(T("A"))], n))
    end

    D = LongDNA{2}
    @test @inferred(D(NothingState())) == dna"C"
    @test D(SinglePass(Any[DNA_A, 'C', DNA_G, 'T'])) == dna"ACGT"
    for n in 31:32
        @test_throws EncodeError D(c for c in ("A"^n * "N"))
    end
    # Stop on encoding failure. An excess element is read but never encoded.
    invalid = SinglePass(['N', 'A'])
    @test_throws EncodeError D(invalid)
    @test invalid.calls == 1
    excess = SinglePass(['C', 'N', 'A'], 1)
    @test_throws DimensionMismatch D(excess)
    @test excess.calls == 2
end
