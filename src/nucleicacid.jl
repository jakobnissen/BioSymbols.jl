# Nucleic Acid
# ============
#
# DNA and RNA types.
#
# This file is a part of the BioJulia ecosystem.
# License is MIT: https://github.com/BioJulia/NucleicAcids.jl/blob/master/LICENSE.md

# NucleicAcid Encoding
# -------------------
#
# Unambiguous nucleotides are represented in one-hot encoding as follows:
#
#   | NucleicAcid | Bits |
#   | ----------- | ---- |
#   |     A       | 0001 |
#   |     C       | 0010 |
#   |     G       | 0100 |
#   |    T/U      | 1000 |
#
# Ambiguous nucleotides are bitwise OR of these four nucleotides. For example, R
# , A or G, is represented as 0101 (= A: 0001 | G: 0100). The gap symbol is
# always 0000.  The meaningful four bits are stored in the least significant
# bits of a byte.

"""
    abstract type NucleicAcid

The supertype of nucleic acids.

See also: [`DNA`](@ref), [`RNA`](@ref)
"""
abstract type NucleicAcid <: BioSymbol end

"""
    primitive type DNA <: NucleicAcid

An 8-bit `BioSymbol` representing a deoxyribonucleic acid nucleotide.
The bitpatterns are guaranteed stable across minor released of `BioSymbol`s.
The 16 possible values are:

| Symbol | Bitpattern | Constant  | Meaning                    |
| :----- | :--------- | :-------- | :------------------------- |
| `'-'`  | `0000`     | `DNA_Gap` | Gap (none of the below)    |
| `'A'`  | `0001`     | `DNA_A`   | A; Adenine                 |
| `'C'`  | `0010`     | `DNA_C`   | C; Cytosine                |
| `'G'`  | `0100`     | `DNA_G`   | G; Guanine                 |
| `'T'`  | `1000`     | `DNA_T`   | T; Thymine                 |
| `'M'`  | `0011`     | `DNA_M`   | A or C                     |
| `'R'`  | `0101`     | `DNA_R`   | A or G                     |
| `'W'`  | `1001`     | `DNA_W`   | A or T                     |
| `'S'`  | `0110`     | `DNA_S`   | C or G                     |
| `'Y'`  | `1010`     | `DNA_Y`   | C or T                     |
| `'K'`  | `1100`     | `DNA_K`   | G or T                     |
| `'V'`  | `0111`     | `DNA_V`   | A or C or G; not T         |
| `'H'`  | `1011`     | `DNA_H`   | A or C or T; not G         |
| `'D'`  | `1101`     | `DNA_D`   | A or G or T; not C         |
| `'B'`  | `1110`     | `DNA_B`   | C or G or T; not A         |
| `'N'`  | `1111`     | `DNA_N`   | A or C or G or T           |

# Examples
```jldoctest
julia> reinterpret(UInt8, DNA_S) == 0b0110
true

julia> Char(DNA_V) == 'V'
true

julia> isambiguous(DNA_G)
false

julia> complement(DNA_B)
DNA_V
```

See also: [`RNA`](@ref)
"""
primitive type DNA <: NucleicAcid 8 end

"""
    primitive type RNA <: NucleicAcid

An 8-bit `BioSymbol` representing a ribonucleic acid nucleotide.

`RNA` has equivalent values as `DNA`, using the same bitpatterns.
Its constants uses the `RNA` prefix, e.g. `RNA_W`.
It uses `RNA_U` (char `'U'`) (uracil) instead of `DNA_T` (thymine).

# Examples
```jldoctest
julia> reinterpret(UInt8, RNA_U) === reinterpret(UInt8, DNA_T)
true

julia> reinterpret(UInt8, RNA_S) === reinterpret(UInt8, DNA_S)
true
```
See also: [`DNA`](@ref)
"""
primitive type RNA <: NucleicAcid 8 end

const (DNA_TO_BYTE, BYTE_TO_DNA) = let
    dna_to_byte = fill(0x80, 16)
    byte_to_dna = fill(0x80, 256)

    for (char, doc, bits) in [
            ('-', "DNA Gap", 0b0000),
            ('A', "DNA Adenine", 0b0001),
            ('C', "DNA Cytosine", 0b0010),
            ('G', "DNA Guanine", 0b0100),
            ('T', "DNA Thymine", 0b1000),
            ('M', "DNA Adenine or Cytosine", 0b0011),
            ('R', "DNA Adenine or Guanine", 0b0101),
            ('W', "DNA Adenine or Thymine", 0b1001),
            ('S', "DNA Cytosine or Guanine", 0b0110),
            ('Y', "DNA Cytosine or Thymine", 0b1010),
            ('K', "DNA Guanine or Thymine", 0b1100),
            ('V', "DNA Adenine, Cytosine or Guanine", 0b0111),
            ('H', "DNA Adenine, Cytosine or Thymine", 0b1011),
            ('D', "DNA Adenine, Guanine or Thymine", 0b1101),
            ('B', "DNA Cytosine, Guanine or Thymine", 0b1110),
            ('N', "DNA Adenine, Cytosine, Guanine or Thymine", 0b1111),
        ]

        var = Symbol("DNA_", char != '-' ? char : "Gap")

        @eval begin
            @doc $(doc) const $(var) = reinterpret(DNA, $(bits))
        end

        byte_to_dna[Int(char + 1)] = bits
        byte_to_dna[Int(lowercase(char)) + 1] = bits
        dna_to_byte[bits + 1] = UInt8(char)
    end
    (Tuple(dna_to_byte), Tuple(byte_to_dna))
end

const (RNA_TO_BYTE, BYTE_TO_RNA) = let
    rna_to_byte = fill(0x80, 16)
    byte_to_rna = fill(0x80, 256)

    for (char, doc, dna) in [
            ('-', "RNA Gap", DNA_Gap),
            ('A', "RNA Adenine", DNA_A),
            ('C', "RNA Cytosine", DNA_C),
            ('G', "RNA Guanine", DNA_G),
            ('U', "RNA Uracil", DNA_T),
            ('M', "RNA Adenine or Cytosine", DNA_M),
            ('R', "RNA Adenine or Guanine", DNA_R),
            ('W', "RNA Adenine or Uracil", DNA_W),
            ('S', "RNA Cytosine or Guanine", DNA_S),
            ('Y', "RNA Cytosine or Uracil", DNA_Y),
            ('K', "RNA Guanine or Uracil", DNA_K),
            ('V', "RNA Adenine, Cytosine or Guanine", DNA_V),
            ('H', "RNA Adenine, Cytosine or Uracil", DNA_H),
            ('D', "RNA Adenine, Guanine or Uracil", DNA_D),
            ('B', "RNA Cytosine, Guanine or Uracil", DNA_B),
            ('N', "RNA Adenine, Cytosine, Guanine or Uracil", DNA_N),
        ]

        var = Symbol("RNA_", char != '-' ? char : "Gap")
        bits = reinterpret(UInt8, dna)

        @eval begin
            @doc $(doc) const $(var) = reinterpret(RNA, $(bits))
        end

        byte_to_rna[(Int(char) + 1)] = reinterpret(UInt8, bits)
        byte_to_rna[(Int(lowercase(char)) + 1)] = bits
        rna_to_byte[bits + 1] = UInt8(char)
    end
    (Tuple(rna_to_byte), Tuple(byte_to_rna))
end

Base.convert(::Type{DNA}, nt::RNA) = reinterpret(DNA, nt)
DNA(nt::RNA) = convert(DNA, nt)
Base.convert(::Type{RNA}, nt::DNA) = reinterpret(RNA, nt)
RNA(nt::DNA) = convert(RNA, nt)

stringbyte(x::DNA) = DNA_TO_BYTE[reinterpret(UInt8, x) + 1]
stringbyte(x::RNA) = RNA_TO_BYTE[reinterpret(UInt8, x) + 1]

# Conversion from/to characters
# -----------------------------

function Base.tryparse(::Type{DNA}, c::Char)
    u = reinterpret(UInt32, c)
    u > 0xff && return nothing
    encoding = @inbounds BYTE_TO_DNA[(u >> 24) + 1]
    encoding == 0x80 && return nothing
    return reinterpret(DNA, encoding)
end

function Base.parse(::Type{DNA}, c::Char)
    return @something tryparse(DNA, c) throw(ArgumentError("Cannot parse to DNA"))
end

function Base.convert(::Type{DNA}, c::Char)
    return @something tryparse(DNA, c) throw(InexactError(:convert, DNA, c))
end

DNA(c::Char) = convert(DNA, c)

function Base.tryparse(::Type{RNA}, c::Char)
    u = reinterpret(UInt32, c)
    u > 0xff && return nothing
    encoding = @inbounds BYTE_TO_RNA[(u >> 24) + 1]
    encoding == 0x80 && return nothing
    return reinterpret(RNA, encoding)
end

function Base.parse(::Type{RNA}, c::Char)
    return @something tryparse(RNA, c) throw(ArgumentError("Cannot parse to RNA"))
end

function Base.convert(::Type{RNA}, c::Char)
    return @something tryparse(RNA, c) throw(InexactError(:convert, RNA, c))
end

RNA(c::Char) = convert(RNA, c)

function Base.convert(::Type{Char}, nt::DNA)
    # NB: Not inbounds, because users can make invalid DNA without
    # invoking unsafe functions (such as reinterpret)
    byte = DNA_TO_BYTE[reinterpret(UInt8, nt) + 1]
    return reinterpret(Char, (byte % UInt32) << 24)
end

Base.Char(nt::DNA) = convert(Char, nt)

function Base.convert(::Type{Char}, nt::RNA)
    # NB: Not inbounds, because users can make invalid RNA without
    # invoking unsafe functions (such as reinterpret)
    byte = RNA_TO_BYTE[reinterpret(UInt8, nt) + 1]
    return reinterpret(Char, (byte % UInt32) << 24)
end

Base.Char(nt::RNA) = convert(Char, nt)

gap(::Type{DNA}) = DNA_Gap
gap(::Type{RNA}) = RNA_Gap

"""
    isGC(nt::NucleicAcid)::Bool

Test if `nt` is surely either guanine or cytosine.

# Examples
```jldoctest
julia> isGC(RNA_C)
true

julia> isGC(DNA_S) # C or G
true

julia> isGC(RNA_B) # C, G or U
false

julia> isGC(DNA_Gap) # C, G or U
false
```
"""
function isGC(nt::Union{DNA, RNA})
    bits = reinterpret(UInt8, nt)
    return !iszero(bits) & iszero(bits & 0b1001)
end

"""
    ispurine(nt::NucleicAcid)::Bool

Test if `nt` is surely a purine.

```jldoctest
julia> ispurine(RNA_C)
true

julia> ispurine(DNA_S) # C or G
false

julia> ispurine(RNA_R) # C, or U
true

julia> ispurine(DNA_N) # A, C, G or T
false
```
"""
function ispurine(nt::Union{DNA, RNA})
    bits = reinterpret(UInt8, nt)
    return !iszero(bits) & iszero(bits & 0b1010)
end

"""
    ispyrimidine(nt::NucleicAcid)

Test if `nt` is surely a pyrimidine.
"""
function ispyrimidine(nt::NucleicAcid)
    bits = reinterpret(UInt8, nt)
    return !iszero(bits) & iszero(bits & 0b0101)
end

"""
    isambiguous(nt::NucleicAcid)::Bool

Test if `nt` is an IUPAC ambiguous nucleotide.

# Examples
```jldoctest
julia> isambiguous(RNA_Gap)
false

julia> isambiguous(DNA_G)
false

isambiguous(DNA_W)
true

isambiguous(DNA_N)
true
```
"""
isambiguous(nt::Union{DNA, RNA}) = count_ones(reinterpret(UInt8, nt)) > 1

"""
    iscertain(nt::NucleicAcid)::Bool

Test is `nt` is not a gap, and not an ambiguous nucleotide.
For DNA and RNA, that is A, C, G and T / U.

# Examples
```jldoctest
julia> iscertain(RNA_Gap)
false

julia> iscertain(DNA_T)
true

julia> iscertain(RNA_W)
false
```
"""
iscertain(nt::Union{DNA, RNA}) = count_ones(reinterpret(UInt8, nt)) == 1

"""
    complement(nt::NucleicAcid)

Return the complementary nucleotide of `nt`.

This function returns the union of all possible complementary nucleotides.

# Examples

```jldoctest
julia> complement(DNA_A)
DNA_T

julia> complement(DNA_N)
DNA_N

julia> complement(RNA_D)
RNA_C
```
"""
function complement(nt::Union{DNA, RNA})
    # This is essentially a lookup table of 16 x 4 bits.
    # It's the concatenation of the bitpatterns of the nucleotides,
    # in order, complemented.
    u64 = 0xf7b3d591e6a2c480 >>> ((4 * reinterpret(UInt8, nt)) & 63)
    return reinterpret(typeof(nt), (u64 % UInt8) & 0x0f)
end

compatbits(nt::Union{DNA, RNA}) = reinterpret(UInt8, nt)


# Comparisons
# -----------------------------
function Base.isless(x::Union{DNA, RNA}, y::Union{DNA, RNA})
    return reinterpret(UInt8, x) < reinterpret(UInt8, y)
end

function Base.cmp(x::Union{DNA, RNA}, y::Union{DNA, RNA})
    return cmp(reinterpret(UInt8, x), reinterpret(UInt8, y))
end
