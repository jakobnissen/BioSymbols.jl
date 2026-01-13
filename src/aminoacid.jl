# Amino Acid
# ==========
#
# Amino acid type.
#
# This file is a part of the BioJulia ecosystem.
# License is MIT: https://github.com/BioJulia/NucleicAcids.jl/blob/master/LICENSE.md

"""
    primitive type AminoAcid 8 <: BioSymbol

An 8-bit primitive type representing a proteogenic amino acid.
The 28 possible values are:

| Symbol | Constant  | Meaning                     |
| :----- | :-------- | :-------------------------- |
| `'A'`  | `AA_A`    | Alanine                     |
| `'R'`  | `AA_R`    | Arginine                    |
| `'N'`  | `AA_N`    | Asparagine                  |
| `'D'`  | `AA_D`    | Aspartic acid (Aspartate)   |
| `'C'`  | `AA_C`    | Cysteine                    |
| `'Q'`  | `AA_Q`    | Glutamine                   |
| `'E'`  | `AA_E`    | Glutamic acid (Glutamate)   |
| `'G'`  | `AA_G`    | Glycine                     |
| `'H'`  | `AA_H`    | Histidine                   |
| `'I'`  | `AA_I`    | Isoleucine                  |
| `'L'`  | `AA_L`    | Leucine                     |
| `'K'`  | `AA_K`    | Lysine                      |
| `'M'`  | `AA_M`    | Methionine                  |
| `'F'`  | `AA_F`    | Phenylalanine               |
| `'P'`  | `AA_P`    | Proline                     |
| `'S'`  | `AA_S`    | Serine                      |
| `'T'`  | `AA_T`    | Threonine                   |
| `'W'`  | `AA_W`    | Tryptophan                  |
| `'Y'`  | `AA_Y`    | Tyrosine                    |
| `'V'`  | `AA_V`    | Valine                      |
| `'O'`  | `AA_O`    | Pyrrolysine                 |
| `'U'`  | `AA_U`    | Selenocysteine              |
| `'B'`  | `AA_B`    | Aspartic acid or Asparagine |
| `'J'`  | `AA_J`    | Leucine or Isoleucine       |
| `'Z'`  | `AA_Z`    | Glutamine or Glutamic acid  |
| `'X'`  | `AA_X`    | Any amino acid              |
| `'*'`  | `AA_Term` | Stop in translation         |
| `'-'`  | `AA_Gap`  | Gap (none of the above)     |

"""
primitive type AminoAcid <: BioSymbol 8 end

const (AA_TO_BYTE, BYTE_TO_AA, COMPATBITS_AA) = let
    aa_to_byte = fill(0xff, 28)
    byte_to_aa = fill(0x80, 256)
    compatbits_aa = fill(UInt32(0), 28)

    for (aa, doc, code) in [
            ('A', "Alanine", 0x00),
            ('R', "Arginine", 0x01),
            ('N', "Asparagine", 0x02),
            ('D', "Aspartic Acid", 0x03),
            ('C', "Cysteine", 0x04),
            ('Q', "Glutamine", 0x05),
            ('E', "Glutamic Acid", 0x06),
            ('G', "Glycine", 0x07),
            ('H', "Histidine", 0x08),
            ('I', "Isoleucine", 0x09),
            ('L', "Leucine", 0x0a),
            ('K', "Lysine", 0x0b),
            ('M', "Methionine", 0x0c),
            ('F', "Phenylalanine", 0x0d),
            ('P', "Proline", 0x0e),
            ('S', "Serine", 0x0f),
            ('T', "Threonine", 0x10),
            ('W', "Tryptophan", 0x11),
            ('Y', "Tyrosine", 0x12),
            ('V', "Valine", 0x13),
            ('O', "Pyrrolysine", 0x14),  # non-standard
            ('U', "Selenocysteine", 0x15),  # non-standard
            ('B', "Aspartic Acid or Asparagine", 0x16),  # ambiguous
            ('J', "Leucine or Isoleucine", 0x17),  # ambiguous
            ('Z', "Glutamine or Glutamic Acid", 0x18),  # ambiguous
            ('X', "Unspecified or Unknown Amino Acid", 0x19),
        ]  # ambiguous

        var = Symbol("AA_", aa)

        @eval begin
            @doc $(doc) const $(var) = reinterpret(AminoAcid, $(code))
        end

        byte_to_aa[Int(aa) + 1] = code
        byte_to_aa[Int(lowercase(aa) + 1)] = code
        aa_to_byte[code + 1] = UInt8(aa)

        if code ≤ 0x15
            compatbits_aa[code + 1] = 1 << code
        elseif code == 0x16
            compatbits_aa[code + 1] = 1 << 0x02 | 1 << 0x03
        elseif code == 0x17
            compatbits_aa[code + 1] = 1 << 0x09 | 1 << 0x0a
        elseif code == 0x18
            compatbits_aa[code + 1] = 1 << 0x05 | 1 << 0x06
        elseif code == 0x19
            compatbits_aa[code + 1] = (1 << 0x16) - 1
        end
    end

    @eval begin
        "Terminal (translation stop)"
        const AA_Term = reinterpret(AminoAcid, 0x1a)

        "Amino Acid Gap"
        const AA_Gap = reinterpret(AminoAcid, 0x1b)
    end

    byte_to_aa[Int('*') + 1] = reinterpret(UInt8, AA_Term)
    aa_to_byte[0x1a + 1] = UInt8('*')
    compatbits_aa[0x1a + 1] = 1 << 0x1a

    byte_to_aa[Int('-') + 1] = reinterpret(UInt8, AA_Gap)
    aa_to_byte[0x1b + 1] = UInt8('-')
    compatbits_aa[0x1b + 1] = 0
    (Tuple(aa_to_byte), Tuple(byte_to_aa), Tuple(compatbits_aa))
end

const THREELETTER_TO_AA = Dict(
    "ALA" => AA_A, "ARG" => AA_R, "ASN" => AA_N, "ASP" => AA_D, "CYS" => AA_C,
    "GLN" => AA_Q, "GLU" => AA_E, "GLY" => AA_G, "HIS" => AA_H, "ILE" => AA_I,
    "LEU" => AA_L, "LYS" => AA_K, "MET" => AA_M, "PHE" => AA_F, "PRO" => AA_P,
    "SER" => AA_S, "THR" => AA_T, "TRP" => AA_W, "TYR" => AA_Y, "VAL" => AA_V,
    "ASX" => AA_B, "XLE" => AA_J, "GLX" => AA_Z, "XAA" => AA_X,
    "PYL" => AA_O, "SEC" => AA_U,
)

stringbyte(x::AminoAcid) = AA_TO_BYTE[reinterpret(UInt8, x) + 1]

# Conversion from/to Char
# -----------------------

function Base.tryparse(::Type{AminoAcid}, c::Char)
    u = reinterpret(UInt32, c)
    u > 0xff && return nothing
    encoding = @inbounds BYTE_TO_AA[(u >> 24) + 1]
    encoding == 0x80 && return nothing
    return reinterpret(AminoAcid, encoding)
end

function Base.convert(::Type{AminoAcid}, c::Char)
    return @something tryparse(AminoAcid, c) throw(InexactError(:convert, AminoAcid, c))
end

AminoAcid(c::Char) = convert(AminoAcid, c)

function Base.convert(::Type{Char}, aa::AminoAcid)
    # NB: Not inbounds, because users can make invalid AminoAcids without
    # invoking unsafe functions (such as reinterpret)
    byte = AA_TO_BYTE[reinterpret(UInt8, aa) + 1]
    return reinterpret(Char, (byte % UInt32) << 24)
end

Base.Char(aa::AminoAcid) = convert(Char, aa)

function Base.tryparse(::Type{AminoAcid}, s::AbstractString)
    (char, state) = @something iterate(s) return nothing
    return if isnothing(iterate(s, state))
        tryparse(AminoAcid, Char(char)::Char)
    else
        get(THREELETTER_TO_AA, uppercase(s), nothing)
    end
end

function Base.parse(::Type{AminoAcid}, c::Union{AbstractString, Char})
    return @something tryparse(AminoAcid, c) throw(ArgumentError("Cannot parse to amino acid"))
end

"""
    isambiguous(aa::AminoAcid)::Bool

Test if `aa` is an ambiguous amino acid.

# Examples
```jldoctest
julia> isambiguous(AA_Term)
false

julia> isambiguous(AA_H)
false

julia> isambiguous(AA_Z)
true

julia> isambiguous(AA_X)
true
```
"""
isambiguous(aa::AminoAcid) = AA_B ≤ aa ≤ AA_X

"""
    iscertain(aa::AminoAcid)::Bool

Test if `aa` is a non-ambiguous amino acid.
`AA_Term` is non-ambiguous, and so are the 22 proteogenic amino acids.

# Examples
```jldoctest
julia> iscertain(AA_Term)
true

julia> iscertain(AA_O)
true

julia> iscertain(AA_Gap)
false

julia> iscertain(AA_B)
false
```
"""
iscertain(aa::AminoAcid) = (AA_A ≤ aa ≤ AA_U) | (aa == AA_Term)

gap(::Type{AminoAcid}) = AA_Gap

compatbits(aa::AminoAcid) = @inbounds COMPATBITS_AA[reinterpret(UInt8, aa) + 1]

# Comparisons
# -----------------------------
function Base.isless(x::AminoAcid, y::AminoAcid)
    return reinterpret(UInt8, x) < reinterpret(UInt8, y)
end

function Base.cmp(x::AminoAcid, y::AminoAcid)
    return cmp(reinterpret(UInt8, x), reinterpret(UInt8, y))
end
