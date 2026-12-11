# Two creation (or two annihilation) operators on the same orbital: zero for
# fermions, which is reported as an error; allowed for bosons.
_checksameorbital(prefix ::AbstractString, ::Fermionic) =
    throw(ArgumentError(prefix * "not allowed by fermion statistics"))
_checksameorbital(prefix ::AbstractString, ::Bosonic) = nothing


"""
    HoppingDiagonal{R<:Real}

Represents
```math
  t c_{i}^{*} c_{i}
```

  # Members
  * `amplitude ::R`
  * `i ::Int`: index of orbital
  * `Ri ::Vector{Int}`: which unit cell? (indexed by a1, and a2)
"""
struct HoppingDiagonal{R<:Real}
    amplitude ::R
    i ::Int
    Ri ::Vector{Int}
    function HoppingDiagonal{R}(v::R,
                                i::Integer,
                                Ri::AbstractVector{<:Integer}) where {R<:Real}
        return new{R}(v, i, Ri)
    end
end

"""
    HoppingDiagonal(v, i, Ri)

Construct a `HoppingDiagonal{R}` where `R` is the type of the amplitude `v`.
"""
function HoppingDiagonal(v::R,
                         i::Integer,
                         Ri::AbstractVector{<:Integer}) where {R<:Real}
    return HoppingDiagonal{R}(v, i, Ri)
end


"""
    HoppingOffdiagonal{C<:Number}

Represents
```math
  t c_{i}^{*} c_{j} + t^* c_{j}^{*} c_{i}
```

`t`, `i`, `j` and the unitcell-coordinates `Ri` and `Rj` are stored.
Require that `(i, Ri) <= (j, Rj)`


# Members
* `amplitude ::C`
* `i, j ::T`
* `Ri, Rj ::Vector{Int}`
"""
struct HoppingOffdiagonal{C<:Number}
    amplitude ::C
    i ::Int
    j ::Int
    Ri ::Vector{Int}
    Rj ::Vector{Int}
    function HoppingOffdiagonal{C}(v::C,
                                   i::Integer,
                                   j::Integer,
                                   Ri::AbstractVector{<:Integer},
                                   Rj::AbstractVector{<:Integer}) where {C<:Number}
        if length(Ri) != length(Rj)
            throw(ArgumentError("Ri and Rj must be of same length"))
        elseif (i, Ri) == (j, Rj)
            throw(ArgumentError("not an off-diagonal element"))
        end

        if (i, Ri) > (j, Rj)
            (i,j) = (j,i)
            (Ri, Rj) = (Rj, Ri)
            v = conj(v)
        end
        return new{C}(v, i, j, Ri, Rj)
    end
end


function HoppingOffdiagonal(v::C,
                            i::Integer,
                            j::Integer,
                            Ri::AbstractVector{<:Integer},
                            Rj::AbstractVector{<:Integer}) where {C<:Number}
    return HoppingOffdiagonal{C}(v, i, j, Ri, Rj)
end


"""
    InteractionDiagonal{R<:Real}

Represents
```math
    U c_{i}^{*} c_{j}^{*} c_{j} c_{i}
```

For fermions the two orbitals `(i, Ri)` and `(j, Rj)` must be different. With
the keyword argument `statistics=Bosonic()` of the constructor they may be one
and the same orbital, in which case the term is
```math
    U c_{i}^{*} c_{i}^{*} c_{i} c_{i} = U n_{i} (n_{i} - 1)
```
so that the on-site interaction ``\\frac{U}{2} n (n - 1)`` of the Bose-Hubbard
model has the amplitude ``U/2``.

  # Members
  * `amplitude ::R`
  * `i, j ::Int`
  * `Ri, Rj ::Vector{Int}`
"""
struct InteractionDiagonal{R<:Real}
    amplitude ::R
    i ::Int
    j ::Int
    Ri ::Vector{Int}
    Rj ::Vector{Int}
    function InteractionDiagonal{R}(v::R,
                                    i::Integer,
                                    j::Integer,
                                    Ri::AbstractVector{<:Integer},
                                    Rj::AbstractVector{<:Integer};
                                    statistics::ParticleStatistics=Fermionic()) where {R<:Real}
        if length(Ri) != length(Rj)
            throw(ArgumentError("Ri and Rj must be of same length"))
        elseif (i, Ri) == (j, Rj)
            _checksameorbital("", statistics)
        end
        if (i, Ri) > (j, Rj)
            (i,j) = (j,i)
            (Ri, Rj) = (Rj, Ri)
        end
        return new{R}(v, i, j, Ri, Rj)
    end
end


function InteractionDiagonal(v::R,
                             i::Integer,
                             j::Integer,
                             Ri::AbstractVector{<:Integer},
                             Rj::AbstractVector{<:Integer};
                             statistics::ParticleStatistics=Fermionic()) where {R<:Real}
    return InteractionDiagonal{R}(v, i, j, Ri, Rj; statistics=statistics)
end


"""
    InteractionOffdiagonal{C<:Number}

    i < j, k < l, i < k or (i == k and j < l)

Represents
```math
   U     c_{i}^{*} c_{j}^{*} c_{l} c_{k}
 + U^{*} c_{k}^{*} c_{l}^{*} c_{j} c_{i}
```

Only keep the first term (and require i < j, k < l, i <= k)

Ordering of orbitals by `(i, Ri)`

For fermions `(i, Ri)` and `(j, Rj)` must be different orbitals, and so must
`(k, Rk)` and `(l, Rl)`. With the keyword argument `statistics=Bosonic()` of
the constructor they may coincide (`i <= j`, `k <= l`), as in the pair hopping
``U c_{i}^{*} c_{i}^{*} c_{k} c_{k} + U^{*} c_{k}^{*} c_{k}^{*} c_{i} c_{i}``.

When the constructor exchanges `i` and `j`, or `k` and `l`, to bring them into
this order, it flips the sign of the amplitude if the keyword argument
`statistics` is `Fermionic()` (the default), and keeps it if `Bosonic()`.

  # Members
  * `amplitude ::C`
  * `i, j, k, l ::Int`
  * `Ri, Rj, Rk, Rl ::Vector{Int}`
"""
struct InteractionOffdiagonal{C<:Number}
    amplitude ::C
    i ::Int
    j ::Int
    k ::Int
    l ::Int
    Ri ::Vector{Int}
    Rj ::Vector{Int}
    Rk ::Vector{Int}
    Rl ::Vector{Int}
    function InteractionOffdiagonal{C}(v::C,
                                       i::Integer,
                                       j::Integer,
                                       k::Integer,
                                       l::Integer,
                                       Ri::AbstractVector{<:Integer},
                                       Rj::AbstractVector{<:Integer},
                                       Rk::AbstractVector{<:Integer},
                                       Rl::AbstractVector{<:Integer};
                                       statistics::ParticleStatistics=Fermionic()) where {C<:Number}
        if !(length(Ri) == length(Rj) == length(Rk) == length(Rl))
            throw(ArgumentError("R's must be of same length"))
        end
        exchangesign = isa(statistics, Bosonic) ? 1 : -1

        if (i, Ri) == (j, Rj)
            _checksameorbital("i, j ", statistics)
        elseif (i, Ri) > (j, Rj)
            (i, j) = (j, i)
            (Ri, Rj) = (Rj, Ri)
            v = exchangesign * v
        end

        if (k, Rk) == (l, Rl)
            _checksameorbital("k, l ", statistics)
        elseif (k, Rk) > (l, Rl)
            (k, l) = (l, k)
            (Rk, Rl) = (Rl, Rk)
            v = exchangesign * v
        end

        if (i, Ri, j, Rj) == (k, Rk, l, Rl)
            throw(ArgumentError("not an off-diagonal element"))
        elseif (i, Ri, j, Rj) > (k, Rk, l, Rl)
            (i, j, k, l) = (k, l, i, j)
            (Ri, Rj, Rk, Rl) = (Rk, Rl, Ri, Rj)
            v = conj(v)
        end

        return new{C}(v, i, j, k, l, Ri, Rj, Rk, Rl)
    end
end

function InteractionOffdiagonal(v::C,
                                i::Integer,
                                j::Integer,
                                k::Integer,
                                l::Integer,
                                Ri::AbstractVector{<:Integer},
                                Rj::AbstractVector{<:Integer},
                                Rk::AbstractVector{<:Integer},
                                Rl::AbstractVector{<:Integer};
                                statistics::ParticleStatistics=Fermionic()) where {C<:Number}
    return InteractionOffdiagonal{C}(v, i, j, k, l, Ri, Rj, Rk, Rl; statistics=statistics)
end


"""
    Pairing{C<:Number}

An anomalous (pairing) one-body term, as in a proximity-induced or otherwise
externally fixed pair potential. Represents
```math
  \\Delta c_{i}^{*} c_{j}^{*} + \\Delta^{*} c_{j} c_{i}
```

`Δ`, `i`, `j` and the unitcell-coordinates `Ri` and `Rj` are stored.
Require that `(i, Ri) < (j, Rj)`; the constructor exchanges the two orbitals
otherwise, and flips the sign of the amplitude if the keyword argument
`statistics` is `Fermionic()` (the default), or keeps it if `Bosonic()`.
With `statistics=Bosonic()` the two orbitals may also be one and the same, in
which case the term is ``\\Delta c_{i}^{*} c_{i}^{*} + \\Delta^{*} c_{i} c_{i}``.

Unlike the pairing field generated by an interaction, this term is not
determined self-consistently: it enters the Bogoliubov-de Gennes Hamiltonian
as it is, on top of the mean field.

# Members
* `amplitude ::C`
* `i, j ::Int`
* `Ri, Rj ::Vector{Int}`
"""
struct Pairing{C<:Number}
    amplitude ::C
    i ::Int
    j ::Int
    Ri ::Vector{Int}
    Rj ::Vector{Int}
    function Pairing{C}(v::Number,
                        i::Integer,
                        j::Integer,
                        Ri::AbstractVector{<:Integer},
                        Rj::AbstractVector{<:Integer};
                        statistics::ParticleStatistics=Fermionic()) where {C<:Number}
        if length(Ri) != length(Rj)
            throw(ArgumentError("Ri and Rj must be of same length"))
        elseif (i, Ri) == (j, Rj)
            _checksameorbital("", statistics)
        end
        if (i, Ri) > (j, Rj)
            (i,j) = (j,i)
            (Ri, Rj) = (Rj, Ri)
            if !isa(statistics, Bosonic)
                v = -v
            end
        end
        return new{C}(v, i, j, Ri, Rj)
    end
end


function Pairing(v::C,
                 i::Integer,
                 j::Integer,
                 Ri::AbstractVector{<:Integer},
                 Rj::AbstractVector{<:Integer};
                 statistics::ParticleStatistics=Fermionic()) where {C<:Number}
    return Pairing{C}(v, i, j, Ri, Rj; statistics=statistics)
end


"""
    Hopping
"""
const Hopping = Union{HoppingDiagonal, HoppingOffdiagonal}


"""
    Interaction
"""
const Interaction = Union{InteractionDiagonal, InteractionOffdiagonal}

"""
    hoppingbycarte{T}

Make a hopping element with cartesian coordinates.

  # Arguments
  * `uc ::UnitCell{<:Any, T}`
  * `amplitude ::Real`
  * `i ::T`
  * `ri ::CarteCoord`
  * `tol ::Real` : Optional. Defaults to `sqrt(eps(Float64))`
"""
function hoppingbycarte(uc ::UnitCell{<:Any, O},
                        amplitude ::R,
                        i ::O,
                        ri ::CarteCoord;
                        tol::Real=sqrt(eps(Float64))) where {O, R<:Real}
    idx = getorbitalindex(uc, i)
    Ri = whichorbitalunitcell(uc, i, ri; tol=tol)
    return HoppingDiagonal{R}(amplitude, idx, Ri)
end


"""
    hoppingbycarte{T}

Make a hopping element with cartesian coordinates.

  # Arguments
  * `uc ::UnitCell{<:Any, T}`
  * `amplitude ::Number`
  * `i ::T`
  * `j ::T`
  * `ri ::CarteCoord`
  * `rj ::CarteCoord`
  * `tol ::Real` : Optional. Defaults to `sqrt(eps(Float64))`
"""
function hoppingbycarte(uc ::UnitCell{<:Any, O},
                        amplitude ::C,
                        i ::O, j ::O,
                        ri ::CarteCoord, rj ::CarteCoord;
                        tol::Real=sqrt(eps(Float64))) where {O, C<:Number}
    idx = getorbitalindex(uc, i)
    jdx = getorbitalindex(uc, j)
    Ri = whichorbitalunitcell(uc, i, ri; tol=tol)
    Rj = whichorbitalunitcell(uc, j, rj; tol=tol)
    return HoppingOffdiagonal{C}(amplitude, idx, jdx, Ri, Rj)
end


"""
    pairingbycarte

Make a pairing element `Δ c†(i, ri) c†(j, rj) + h.c.` with cartesian coordinates.

  # Arguments
  * `uc ::UnitCell{<:Any, T}`
  * `amplitude ::Number`
  * `i ::T`
  * `j ::T`
  * `ri ::CarteCoord`
  * `rj ::CarteCoord`
  * `tol ::Real` : Optional. Defaults to `sqrt(eps(Float64))`
  * `statistics ::ParticleStatistics` : Optional. Defaults to `Fermionic()`.
    Passed to the constructor of `Pairing`.
"""
function pairingbycarte(uc ::UnitCell{<:Any, O},
                        amplitude ::C,
                        i ::O, j ::O,
                        ri ::CarteCoord, rj ::CarteCoord;
                        tol::Real=sqrt(eps(Float64)),
                        statistics::ParticleStatistics=Fermionic()) where {O, C<:Number}
    idx = getorbitalindex(uc, i)
    jdx = getorbitalindex(uc, j)
    Ri = whichorbitalunitcell(uc, i, ri; tol=tol)
    Rj = whichorbitalunitcell(uc, j, rj; tol=tol)
    return Pairing{C}(amplitude, idx, jdx, Ri, Rj; statistics=statistics)
end


"""
    interactionbycarte{T}

Make an interaction element with cartesian coordinates.

  # Arguments
    * `uc ::UnitCell{<:Any, T}`
    * `amplitude ::Number`
    * `i ::T`
    * `j ::T`
    * `ri ::CarteCoord`
    * `rj ::CarteCoord`
    * `tol ::Real` : Optional. Defaults to `sqrt(eps(Float64))`
    * `statistics ::ParticleStatistics` : Optional. Defaults to `Fermionic()`.
      Passed to the constructor of `InteractionDiagonal`.
"""
function interactionbycarte(uc ::UnitCell{<:Any, O},
                            amplitude ::R,
                            i ::O, j ::O,
                            ri ::CarteCoord, rj ::CarteCoord;
                            tol::Real=sqrt(eps(Float64)),
                            statistics::ParticleStatistics=Fermionic()) where {O, R<:Real}
    idx = getorbitalindex(uc, i)
    jdx = getorbitalindex(uc, j)
    Ri = whichorbitalunitcell(uc, i, ri; tol=tol)
    Rj = whichorbitalunitcell(uc, j, rj; tol=tol)
    return InteractionDiagonal{R}(amplitude, idx, jdx, Ri, Rj; statistics=statistics)
end


"""
    interactionbycarte{T}

Make an interaction element with cartesian coordinates.

  # Arguments
    * `uc ::UnitCell{<:Any, T}`
    * `amplitude ::Number`
    * `i ::T`
    * `j ::T`
    * `k ::T`
    * `l ::T`
    * `ri ::CarteCoord`
    * `rj ::CarteCoord`
    * `rk ::CarteCoord`
    * `rl ::CarteCoord`
    * `tol ::Real` : Optional. Defaults to `sqrt(eps(Float64))`
    * `statistics ::ParticleStatistics` : Optional. Defaults to `Fermionic()`.
      Passed to the constructor of `InteractionOffdiagonal`.
"""
function interactionbycarte(uc ::UnitCell{<:Any, O},
                            amplitude ::C,
                            i ::O, j ::O,
                            k ::O, l ::O,
                            ri ::CarteCoord, rj ::CarteCoord,
                            rk ::CarteCoord, rl ::CarteCoord;
                            tol::Real=sqrt(eps(Float64)),
                            statistics::ParticleStatistics=Fermionic()) where {O, C<:Number}
    idx = getorbitalindex(uc, i)
    jdx = getorbitalindex(uc, j)
    kdx = getorbitalindex(uc, k)
    ldx = getorbitalindex(uc, l)
    Ri = whichorbitalunitcell(uc, i, ri; tol=tol)
    Rj = whichorbitalunitcell(uc, j, rj; tol=tol)
    Rk = whichorbitalunitcell(uc, k, rk; tol=tol)
    Rl = whichorbitalunitcell(uc, l, rl; tol=tol)
    return InteractionOffdiagonal{C}(amplitude, idx, jdx, kdx, ldx, Ri, Rj, Rk, Rl; statistics=statistics)
end


"""
    islocal

Check if the hopping element is local (i.e. Ri is zero)

"""
function islocal(hopping::HoppingDiagonal{R}) where {R <: Real}
    return iszero(hopping.Ri)
end

function islocal(hopping::HoppingOffdiagonal{C}) where {C <: Number}
    return iszero(hopping.Ri)
end

function islocal(pairing::Pairing{C}) where {C <: Number}
    return iszero(pairing.Ri)
end

function islocal(interaction::InteractionDiagonal{R}) where {R <: Real}
    return iszero(interaction.Ri)
end

function islocal(interaction::InteractionOffdiagonal{C}) where {C <: Number}
    return iszero(interaction.Ri)
end


"""
    localized

Return a hopping element that is local (i.e. Ri is zero)
"""
function localized(hopping::HoppingDiagonal{R}) where {R <: Real}
    return HoppingDiagonal{R}(hopping.amplitude, hopping.i, zero(hopping.Ri))
end

function localized(hopping::HoppingOffdiagonal{C}) where {C <: Number}
    return HoppingOffdiagonal{C}(hopping.amplitude,
                                 hopping.i,
                                 hopping.j,
                                 zero(hopping.Ri),
                                 hopping.Rj - hopping.Ri)
end

function localized(pairing::Pairing{C}) where {C <: Number}
    return Pairing{C}(pairing.amplitude,
                      pairing.i,
                      pairing.j,
                      zero(pairing.Ri),
                      pairing.Rj - pairing.Ri)
end

function localized(interaction::InteractionDiagonal{R}) where {R <: Real}
    return InteractionDiagonal{R}(interaction.amplitude,
                                  interaction.i,
                                  interaction.j,
                                  zero(interaction.Ri),
                                  interaction.Rj - interaction.Ri)
end

function localized(interaction::InteractionOffdiagonal{C}) where {C <: Number}
    # Since i,j,k,l already is ordered in the interaction term, not need to worry about which one to localize.
    return InteractionOffdiagonal{C}(interaction.amplitude,
                                     interaction.i,
                                     interaction.j,
                                     interaction.k,
                                     interaction.l,
                                     zero(interaction.Ri),
                                     interaction.Rj - interaction.Ri,
                                     interaction.Rk - interaction.Ri,
                                     interaction.Rl - interaction.Ri)
end

import Base.isapprox

function isapprox(lhs ::HoppingDiagonal{R},
                  rhs ::HoppingDiagonal{R};
                  atol ::Real=sqrt(eps(Float64)),
                  rtol ::Real=sqrt(eps(Float64))) where {R <: Real}
    return (lhs.i == rhs.i && lhs.Ri == rhs.Ri && isapprox(lhs.amplitude, rhs.amplitude; atol=atol, rtol=rtol))
end

function isapprox(lhs ::HoppingOffdiagonal{C},
                  rhs ::HoppingOffdiagonal{C};
                  atol ::Real=sqrt(eps(Float64)),
                  rtol ::Real=sqrt(eps(Float64))) where {C <:Number}
    return (lhs.i == rhs.i &&
            lhs.j == rhs.j &&
            lhs.Ri == rhs.Ri &&
            lhs.Rj == rhs.Rj &&
            isapprox(lhs.amplitude, rhs.amplitude; atol=atol, rtol=rtol))
end

function isapprox(lhs ::Pairing{C1},
                  rhs ::Pairing{C2};
                  atol ::Real=sqrt(eps(Float64)),
                  rtol ::Real=sqrt(eps(Float64))) where {C1 <:Number, C2 <:Number}
    return (lhs.i == rhs.i &&
            lhs.j == rhs.j &&
            lhs.Ri == rhs.Ri &&
            lhs.Rj == rhs.Rj &&
            isapprox(lhs.amplitude, rhs.amplitude; atol=atol, rtol=rtol))
end

function isapprox(lhs ::InteractionDiagonal{R},
                  rhs ::InteractionDiagonal{R};
                  atol ::Real=sqrt(eps(Float64)),
                  rtol ::Real=sqrt(eps(Float64))) where {R <: Real}
    return (lhs.i == rhs.i &&
            lhs.j == rhs.j &&
            lhs.Ri == rhs.Ri &&
            lhs.Rj == rhs.Rj &&
            isapprox(lhs.amplitude, rhs.amplitude; atol=atol, rtol=rtol))
end

function isapprox(lhs ::InteractionOffdiagonal{C},
                  rhs ::InteractionOffdiagonal{C};
                  atol ::Real=sqrt(eps(Float64)),
                  rtol ::Real=sqrt(eps(Float64))) where {C <: Number}
    return (lhs.i == rhs.i &&
            lhs.j == rhs.j &&
            lhs.k == rhs.k &&
            lhs.l == rhs.l &&
            lhs.Ri == rhs.Ri &&
            lhs.Rj == rhs.Rj &&
            lhs.Rk == rhs.Rk &&
            lhs.Rl == rhs.Rl &&
            isapprox(lhs.amplitude, rhs.amplitude; atol=atol, rtol=rtol))
end


import Base.isless

isless(hop1 ::HoppingDiagonal, hop2::HoppingOffdiagonal) = true
isless(hop1 ::HoppingOffdiagonal, hop2::HoppingDiagonal) = false
