# BioSymbols.jl
# =============
#
# Types representing Biological Symbols.
#
# This file is a part of the BioJulia ecosystem.
# License is MIT: https://github.com/BioJulia/BioSymbols.jl/blob/master/LICENSE.md

"""
BioSymbols provide the abstract `BioSymbol` type, and the concrete subtypes
`DNA`, `RNA` and `AminoAcid`.

BioSymbols is usually used through the BioSequence.jl package, but may also
be useful on its own.
"""
module BioSymbols

export
    # Types
    BioSymbol,
    NucleicAcid,
    DNA,
    RNA,
    AminoAcid,

    # Constants
    DNA_A,
    DNA_C,
    DNA_G,
    DNA_T,
    DNA_M,
    DNA_R,
    DNA_W,
    DNA_S,
    DNA_Y,
    DNA_K,
    DNA_V,
    DNA_H,
    DNA_D,
    DNA_B,
    DNA_N,
    DNA_Gap,
    RNA_A,
    RNA_C,
    RNA_G,
    RNA_U,
    RNA_M,
    RNA_R,
    RNA_W,
    RNA_S,
    RNA_Y,
    RNA_K,
    RNA_V,
    RNA_H,
    RNA_D,
    RNA_B,
    RNA_N,
    RNA_Gap,
    AA_A,
    AA_R,
    AA_N,
    AA_D,
    AA_C,
    AA_Q,
    AA_E,
    AA_G,
    AA_H,
    AA_I,
    AA_L,
    AA_K,
    AA_M,
    AA_F,
    AA_P,
    AA_S,
    AA_T,
    AA_W,
    AA_Y,
    AA_V,
    AA_O,
    AA_U,
    AA_B,
    AA_J,
    AA_Z,
    AA_X,
    AA_Term,
    AA_Gap,

    # Bit Operations
    gap,
    isGC,
    ispurine,
    ispyrimidine,
    isambiguous,
    iscertain,
    isgap,
    complement,
    iscompatible,
    compatbits,
    stringbyte


"""
    abstract type BioSymbol

A `BioSymbol` represents a biological molecule such as a nucleotide or
an amino acid.

See also: [`DNA`](@ref), [`RNA`](@ref), [`AminoAcid`](@ref)
"""
abstract type BioSymbol end

# Enable broadcasting
Base.broadcastable(x::BioSymbol) = (x,)

"""
	stringbyte(::BioSymbol)::UInt8

For `BioSymbol` types that can be represented as ASCII characters, `stringbyte(x)`
returns the printable ASCII byte that represents the character in a string.

# Examples
```julia
julia> stringbyte(DNA_A) == UInt8('A')
true

julia> stringbyte(AA_Gap) == UInt8('-')
true
```
"""
function stringbyte end

"""
    isgap(symbol::BioSymbol)::Bool

Test if `symbol` is a gap.

See also: [`gap`](@ref)

# Examples
```jldoctest
julia> isgap(DNA_A)
false

isgap(RNA_Gap)
true
```
"""
function isgap end

"""
    iscompatible(x::S, y::S) where S <: BioSymbol

Test if `x` and `y` are compatible with each other.

Two `BioSymbol`s are compatible if the intersection of the possible
unambiguous symbols they represent is nonempty.

See also: [`compatbits`](@ref)

# Examples

```jldoctest
julia> iscompatible(AA_A, AA_R)
false

julia> iscompatible(AA_A, AA_X) # AA_X can be AA_A
true

julia> iscompatible(DNA_A, DNA_A)
true

julia> iscompatible(DNA_C, DNA_N)  # DNA_N can be DNA_C
true

julia> iscompatible(DNA_C, DNA_R)  # DNA_R (A or G) cannot be DNA_C
false
```
"""
function iscompatible(x::S, y::S) where {S <: BioSymbol}
    return !iszero(compatbits(x) & compatbits(y))
end

"""
    compatbits(x::BioSymbol)::Unsigned

Return a bitmask for `x` that represents the possible unambiguous biosymbols
compatible with `x`.

For `DNA`, `RNA` and `AminoAcid`, the `n`'th bit (zero-based, from LSB)
represents the compatibility with `reinterpret(typeof(x), UInt8(n))`.

See also: [`iscompatible`](@ref)

# Examples
```
julia> u1 = compatbits(AA_I); u2 = compatbits(AA_J);

julia> iszero(u1 & u2)
false

julia> iszero(u1 & compatbits(AA_X))
false

julia> iszero(u1 & compatbits(AA_C))
true
```
"""

"""
    gap(::Type{S})::S where {S <: BioSymbol}

Return the gap representation of `S`.
By default, `gap` is defined for `DNA`, `RNA`, and `AminoAcid`.

# Examples
```julia
julia> gap(RNA)
RNA_Gap

julia> gap(AminoAcid)
AA_Gap
```
"""
function gap end

# This function needs to be generated, because it looks the objectid of
# the type of x up at compile time.
@generated function Base.hash(x::BioSymbol, h::UInt)
    # This actually looks up the hash of the TYPE of x, not of x
    return :(hash(reinterpret(UInt8, x), h ⊻ $(hash(x))))
end

include("nucleicacid.jl")
include("aminoacid.jl")

end
